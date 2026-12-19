#!/usr/bin/env python3
"""
Extended Data Fig. 6, panels a-e -- the code that made them, as one script.

  a  RTN4: five most-used splice chains (structures, pooled UMIs)
  b  RTN4 isoform usage per cell type
  c  UMAPs: log CP10k of each of the five chains, and per-cell Nogo-C first-exon PSI
  e  Domain-changing isoform switches (heatmap from the isoform-specific functional analysis)
  d  Nogo-C first-exon PSI per library x cell type

Letters follow the 180-mm PDF. The earlier artwork interchanged d and e.
Use the reviewer ed6 command for the compact all19 input.

Two stages:
  1. build_rtn4_inputs(): from the all19 atlas sources, writes the four RTN4 tables that a, b, c and d draw from
     (ED6_outputs/rtn4/). Runs only if they are missing or CONFIG["rebuild_rtn4_inputs"] is True; it then needs the
     per-sample chain matrices (~2.5 GB of .mtx) and the other source paths in CONFIG.
  2. draw(): the ED6 page geometry and drawing code; panels f and g are not drawn here (f: ED6f_cassette_exons).

Native matrix rebuild: python ed6_panels_a_e.py          (Python >= 3.8, numpy, pandas, scipy, matplotlib)
"""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap

HERE = Path(__file__).resolve().parent
DATA = Path(os.environ.get("FLIGHTSEQ_DATA", HERE.parents[1] / "data"))
ATLAS = os.environ.get("ALL19_ATLAS", DATA / "all19_atlas")
POOL = os.environ.get("ALL19_POOL", DATA / "organoid_pooled_all19_063")
INPUTS = Path(os.environ.get("ED6_INPUT", DATA / "figure3/ED6"))
OUTPUTS = Path(os.environ.get("ED6_OUT", Path.cwd() / "ED6_outputs"))

# ----------------------------------------------------------------------------------------------- CONFIG
CONFIG = {
    # stage 1 sources (only read when the RTN4 tables are rebuilt)
    "rebuild_rtn4_inputs": False,
    "matrix_dir": f"{POOL}/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial",   # samples/, matrix/, catalogue/, nmdai/
    "fc_group_chains": f"{POOL}/pooled/flightcollapse_063_dedup_no3p/organoids_pooled.group_chains.tsv",
    "fc_models": f"{POOL}/pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt/organoids_pooled.3endfilt.stagefilt.models.tsv",
    "cell_annotations": f"{ATLAS}/release/final_cell_annotations.tsv.gz",
    "atlas_results": f"{ATLAS}/results",                     # events.tsv.gz, inclusion/exclusion_umi.npz, pseudobulk_groups.tsv
    "ensembl_rtn4": INPUTS / "rtn4_ensembl.json",   # Ensembl exon structures of the RTN4 transcripts
    "gene": "RTN4",
    "nogoC_event": "A5SS|RTN4|ENSG00000115310|chr2|-|54987698|55010086|54987698|55049744",
    "min_chain_cells_all": 20, "min_chain_cells_one_sample": 20,   # atlas chain-retention rule
    # stage 2 inputs
    "rtn4_dir": OUTPUTS / "rtn4",                              # rtn4_cells.csv.gz, rtn4_usage_celltype.csv, rtn4_structures.json,
                                                              # rtn4_nogoC_first_exon_psi_by_library.csv
    "h1_table": INPUTS / "H1_domain_switches_by_celltype.tsv",
    "out_dir": OUTPUTS,
    "png_dpi": 300,
}

RC_STYLE = {  # figure style used for the whole ED6
    "axes.labelsize": 8.0, "axes.linewidth": 0.6, "axes.spines.right": False, "axes.spines.top": False,
    "axes.titlelocation": "left", "axes.titlesize": 8.0, "font.family": ["sans-serif"], "font.size": 8.0,
    "legend.fontsize": 7.0, "legend.frameon": False, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": "standard", "savefig.dpi": 400.0, "xtick.labelsize": 7.0, "xtick.major.size": 3.0,
    "xtick.major.width": 0.6, "ytick.labelsize": 7.0, "ytick.major.size": 3.0, "ytick.major.width": 0.6,
}
NAMES5 = ["RTN4-201", "RTN4-205", "RTN4-218", "RTN4-204", "RTN4-202"]


# ----------------------------------------------------------------------------------------------- stage 1
def retained_chain_counts(cfg, want):
    """Per annotated cell UMIs of the chains in `want` that pass the atlas retention rule (cells x chains)."""
    M = Path(cfg["matrix_dir"])
    obs = pd.read_csv(cfg["cell_annotations"], sep="\t", index_col=0, low_memory=False)
    cpos = pd.Series(np.arange(len(obs)), index=obs.index)
    joint = pd.read_csv(next((M / "matrix").glob("*_joint_isoforms.txt")), header=None)[0].to_numpy()
    jidx = pd.Index(joint); is_w = np.isin(joint, list(want))
    raw = np.zeros(len(joint), np.int64); parts = []
    for d in sorted(p for p in (M / "samples").iterdir() if p.is_dir()):
        s = d.name
        cells = pd.read_csv(d / f"{s}_joint_cells.txt", header=None)[0].to_numpy()
        imap = jidx.get_indexer(pd.read_csv(d / f"{s}_joint_isoforms.txt", header=None)[0]); assert (imap >= 0).all()
        df = pd.read_csv(d / f"{s}_joint_umi_corrected_isoform_matrix.mtx", sep=" ", comment="%", header=None,
                         names=["i", "c", "v"], dtype={"i": np.int64, "c": np.int64, "v": np.int64}).iloc[1:]
        i = imap[df.i.to_numpy() - 1]; raw += np.bincount(i, minlength=len(joint)); k = is_w[i]
        r = cpos.reindex([f"{s}:{b}" for b in cells]).to_numpy()[df.c.to_numpy()[k] - 1]
        q = pd.DataFrame({"row": r, "j": i[k], "v": df.v.to_numpy()[k], "sample": s}).dropna(subset=["row"])
        q["row"] = q.row.astype(np.int64); parts.append(q.groupby(["row", "j", "sample"], as_index=False).v.sum())
        print(s, flush=True)
    Q = pd.concat(parts, ignore_index=True)
    per_sample = Q[Q.v > 0].groupby(["j", "sample"]).size().groupby("j").max()
    keep = sorted(set(np.where(is_w & (raw >= cfg["min_chain_cells_all"]))[0]) &
                  set(per_sample[per_sample >= cfg["min_chain_cells_one_sample"]].index))
    Q = Q[Q.j.isin(keep)]
    X = sparse.csr_matrix((Q.v.to_numpy(np.float64), (Q.row.to_numpy(), pd.Index(keep).get_indexer(Q.j))), shape=(len(obs), len(keep)))
    return obs, X, joint[keep]


def build_rtn4_inputs(cfg):
    M = Path(cfg["matrix_dir"]); R = Path(cfg["atlas_results"]); out = Path(cfg["rtn4_dir"]); gene = cfg["gene"]
    meta = pd.read_csv(next((M / "matrix").glob("*_joint_isoform_metadata.txt")), sep="\t", low_memory=False).set_index("transcript_id")
    ev = pd.read_csv(R / "events.tsv.gz", sep="\t")
    ei = int(np.flatnonzero(ev.event_id.eq(cfg["nogoC_event"]))[0]); e = ev.iloc[ei]
    arm_i, arm_e = e.inclusion_chains.split(","), e.exclusion_chains.split(",")
    want = set(meta.index[meta.associated_gene.eq(gene)]) | set(arm_i) | set(arm_e)
    obs, X, ids = retained_chain_counts(cfg, want)
    tot = obs.total_counts_retained.to_numpy(np.float64)                  # retained UMIs per cell (all chains)
    cells = pd.read_csv(M / "nmdai" / "celltype" / "cells.tsv.gz", sep="\t").set_index("cell_id").reindex(obs.index)
    ct = cells.cell_type.values
    vm = meta.loc[ids]; g = np.where(vm.associated_gene.values == gene)[0]
    XG = X[:, g].toarray()
    A = vm.iloc[g][["structural_category", "source", "associated_transcript"]].copy(); A["umi"] = XG.sum(0)
    A = A.sort_values("umi", ascending=False); TOP = list(A.index[:5])
    # structures: a FlightCollapse member model of each chain if there is one, else the Ensembl transcript
    mem = pd.read_csv(next((M / "catalogue").glob("*_chain_members.tsv")), sep="\t"); mA = mem[mem.chain_id.isin(TOP)]
    GC = pd.read_csv(cfg["fc_group_chains"], sep="\t"); GC = GC[GC.is_model_chain == 1].set_index("model_id")
    MD = pd.read_csv(cfg["fc_models"], sep="\t", usecols=["model_id", "start", "end"]).set_index("model_id")
    ens = json.load(open(cfg["ensembl_rtn4"]))
    def fc_exons(mid):
        mid = mid.replace("flightcollapse:", "")
        s, t = int(MD.loc[mid, "start"]), int(MD.loc[mid, "end"]); ic = GC.loc[mid, "intron_chain"]
        introns = sorted([tuple(map(int, x.split("-"))) for x in ic.split(";")]) if isinstance(ic, str) and ic else []
        ex = []; cur = s
        for a, b in introns: ex.append([cur, a]); cur = b + 1
        ex.append([cur, t]); return ex
    STR, NAMES = {}, {}
    for cid in TOP:
        ms = mA[mA.chain_id == cid]; got = None
        for mid in ms.member_transcript_id:
            m = mid.replace("flightcollapse:", "")
            if m in MD.index and m in GC.index:
                got = fc_exons(mid); break
        at = A.loc[cid, "associated_transcript"] if isinstance(A.loc[cid, "associated_transcript"], str) else ms.member_transcript_id.iloc[0]
        ek = [k for k in ens if k.split(".")[0] == at.split(".")[0]][0]
        STR[cid] = got if got is not None else ens[ek]["exons"]; NAMES[cid] = ens[ek]["name"]
    # usage per cell type (b)
    U = pd.DataFrame(XG, columns=vm.index[g]); U["ct"] = ct
    us = U.groupby("ct").sum(); us["other"] = us.drop(columns=TOP).sum(axis=1); us = us[TOP + ["other"]]
    usage = us.div(us.sum(axis=1), axis=0); usage["umi"] = us.sum(axis=1)
    # per cell (c): chain log CP10k and Nogo-C first-exon PSI (>= 2 informative UMIs)
    vpos = pd.Series(np.arange(len(ids)), index=ids)
    ii = vpos.reindex(arm_i).dropna().astype(int).values; jj = vpos.reindex(arm_e).dropna().astype(int).values
    ci = np.asarray(X[:, ii].sum(1)).ravel(); ce = np.asarray(X[:, jj].sum(1)).ravel()
    psi = np.where(ci + ce >= 2, ci / np.maximum(ci + ce, 1), np.nan)
    cp = lambda x: np.log1p(x / tot * 1e4)
    gpos = {c: i for i, c in enumerate(vm.index[g])}
    RC = pd.DataFrame({"cell_id": obs.index, "sample": obs["sample"].values, "cell_type": ct, "umap1": cells.umap1.values,
                       "umap2": cells.umap2.values, "RTN4_gene": cp(XG.sum(1)), "afe_inc": ci, "afe_exc": ce, "afe_psi": psi})
    for cid in TOP: RC[NAMES[cid]] = cp(XG[:, gpos[cid]])
    # per library x cell type (d): atlas pseudobulk of the same event, >= 20 UMIs and >= 20 cells
    inc = sparse.load_npz(R / "inclusion_umi.npz").tocsc(); exc = sparse.load_npz(R / "exclusion_umi.npz").tocsc()
    pg = pd.read_csv(R / "pseudobulk_groups.tsv", sep="\t").set_index("group_id")
    pg["inc"] = inc[:, ei].toarray().ravel(); pg["exc"] = exc[:, ei].toarray().ravel(); pg["psi"] = pg.inc / (pg.inc + pg.exc)
    lib = pg[(pg.inc + pg.exc >= 20) & (pg.n_cells >= 20)]
    out.mkdir(parents=True, exist_ok=True)
    RC.to_csv(out / "rtn4_cells.csv.gz", index=False); usage.to_csv(out / "rtn4_usage_celltype.csv")
    lib.to_csv(out / "rtn4_nogoC_first_exon_psi_by_library.csv")
    json.dump({NAMES[c]: STR[c] for c in TOP}, open(out / "rtn4_structures.json", "w"))
    print("top chains:", {NAMES[c]: int(A.loc[c, "umi"]) for c in TOP})


# ----------------------------------------------------------------------------------------------- stage 2: drawing
MM = 1 / 25.4; META = "#6b6b6b"
CTD = {"Progenitors": ("Prog.", "#7a0f7a"), "Cycling_cells": ("CC", "#c71585"), "Precursors": ("PP", "#9b7fd4"),
       "Rod_photoreceptors": ("Rods", "#2e8b57"), "Cone_photoreceptors": ("Cones", "#f2694f"), "Bipolar_cells": ("BC", "#f28e1c"),
       "Amacrine_cells": ("AC", "#f2d21c"), "Horizontal_cells": ("HC", "#808000"), "Retinal_ganglion_cells": ("RGC-like", "#111111"),
       "Muller_glia": ("MG", "#4169e1"), "Glia": ("Glia", "#108080"), "RPE_cells": ("RPE", "#8b4513")}
LABC = {"Precursors": "#7a5fc0", "Amacrine_cells": "#a68b00"}
CT_ORDER = [c for c in CTD if c != "Retinal_ganglion_cells"]  # 180-mm plate
H1CT = ["Progenitors", "Cycling_cells", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors", "Bipolar_cells",
        "Amacrine_cells", "Horizontal_cells", "Muller_glia", "Glia", "RPE_cells"]
MECH = {"GENCODE-exact": "exact", "GENCODE-compatible (novel end)": "novel end",
        "FlightCollapse-discovered (novel splicing)": "novel splicing", "Incomplete/other locus structure": "incomplete"}
MECHC = {"exact": "#4d4d4d", "novel end": "#9ecae1", "novel splicing": "#7b2fd1", "incomplete": "#d9d9d9"}
OTHER = "#bdbdbd"


def panel_letter(ax, letter, dx=-0.18, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold", fontsize=plt.rcParams["font.size"] + 1, va="bottom", ha="left")


def load_stage2(cfg):
    D = Path(cfg["rtn4_dir"])
    usage = pd.read_csv(D / "rtn4_usage_celltype.csv", index_col=0)
    TOP = list(usage.columns[:5])                                   # chain ids, ranked by pooled UMIs
    A = pd.DataFrame({"umi": [(usage[c] * usage["umi"]).sum() for c in TOP]}, index=TOP); A["umi"] = A.umi.round()
    sj = json.load(open(D / "rtn4_structures.json")); STR = {c: sj[n] for c, n in zip(TOP, NAMES5)}
    RC = pd.read_csv(D / "rtn4_cells.csv.gz"); lib = pd.read_csv(D / "rtn4_nogoC_first_exon_psi_by_library.csv")
    H1 = pd.read_csv(cfg["h1_table"], sep="\t"); H1s = H1[H1.shown & H1.strict].reset_index(drop=True)
    ISO = [(TOP[0], "RTN4-201", "Nogo-B", "#2c6db5"), (TOP[1], "RTN4-205", "Nogo-C, internal first exon", "#e07b28"),
           (TOP[2], "RTN4-218", "+57-nt exon, short exon 3", "#2ca25f"), (TOP[3], "RTN4-204", "Nogo-B2, +57-nt exon", "#d4a017"),
           (TOP[4], "RTN4-202", "Nogo-A, 2.4-kb exon 3", "#d6589b")]
    return dict(usage=usage, A=A, STR=STR, RC=RC, lib=lib, H1s=H1s, ISO=ISO)


def draw(P):
    usage, A, STR, RC, lib, H1s, ISO = (P[k] for k in ["usage", "A", "STR", "RC", "lib", "H1s", "ISO"])
    # intron-shortened genomic axis for a (minus strand: 5' on the left)
    allex = sorted({tuple(e) for c, *_ in ISO for e in STR[c]}); segs = []
    for a, b in allex:
        if segs and a <= segs[-1][1] + 1: segs[-1][1] = max(segs[-1][1], b)
        else: segs.append([a, b])
    SC = lambda w: max(w ** 0.7, 10); INTR = 45.0
    def disp(x):
        pos = 0.0
        for a, b in segs:
            w = b - a + 1
            if x < a: return -pos
            if x <= b: return -(pos + (x - a) * SC(w) / w)
            pos += SC(w) + INTR
        return -pos

    def umap_ax(ax, v, cmap, title, vmax=None, clip=True, bg=True):
        if bg: ax.scatter(RC.umap1.values, RC.umap2.values, s=0.05, color="#e8e8e8", lw=0, rasterized=True)
        ok = np.isfinite(v) & (v > 0) if clip else np.isfinite(v)
        pos = np.where(ok)[0]; pos = pos[np.argsort(v[pos])]
        vmax = vmax if vmax is not None else np.nanpercentile(v[pos], 99)
        sc = ax.scatter(RC.umap1.values[pos], RC.umap2.values[pos], c=v[pos], s=0.12, lw=0, cmap=cmap, vmin=0, vmax=vmax, rasterized=True)
        ax.set_xticks([]); ax.set_yticks([]); [s_.set_visible(False) for s_ in ax.spines.values()]; ax.set_aspect("equal", "datalim")
        ax.set_title(title, loc="left", x=0.04, fontsize=7)
        cax = ax.inset_axes([0.05, 0.03, 0.33, 0.035]); cb = plt.gcf().colorbar(sc, cax=cax, orientation="horizontal")
        cb.set_ticks([0, vmax]); cb.set_ticklabels(["0", f"{vmax:.1f}" if vmax < 10 else f"{vmax:.0f}"]); cb.ax.tick_params(labelsize=7, length=1.5, pad=1)
        return ax

    def draw_struct(ax):
        f = 1.45; y = 0
        afe = (disp(55010449), disp(55010086)); ax.axvspan(min(afe) - 3, max(afe) + 3, color="#f6d5b8", alpha=0.6, lw=0, zorder=0)
        lx = disp(55050572) - 10; rx = disp(54971931) + 10
        for cid, name, desc, col in ISO:
            ex = STR[cid]; xs = [disp(e[1]) for e in ex] + [disp(e[0]) for e in ex]
            ax.plot([min(xs), max(xs)], [y, y], color=col, lw=0.7, zorder=1)
            for a, b in ex:
                x0, x1 = disp(b), disp(a); ax.add_patch(Rectangle((x0, y - 0.3), x1 - x0, 0.6, color=col, lw=0, zorder=2))
            ax.text(lx, y - 0.22, name, ha="right", va="center", fontsize=7, color=col, fontweight="bold")
            ax.text(lx, y + 0.38, desc, ha="right", va="center", fontsize=7, color=META)
            ax.text(rx, y, f"{int(A.loc[cid, 'umi']):,}", ha="left", va="center", fontsize=7)
            y += f
        ax.text(np.mean(afe), -0.75, "Nogo-C first exon", ha="center", va="bottom", fontsize=7, color="#b05a10")
        ax.text(rx, -0.75, "UMIs", ha="left", va="bottom", fontsize=7, color=META)
        ax.set_ylim(y - f + 0.7, -1.1); ax.autoscale(axis="x"); x0, x1 = ax.get_xlim(); span = x1 - x0; ax.set_xlim(x0 - 0.33 * span, x1 + 0.07 * span); ax.axis("off")
        ax.text(0.0, 1.04, "RTN4: five most-used splice chains (5′→3′, introns shortened)", transform=ax.transAxes, fontsize=8, ha="left", va="bottom")

    fig = plt.figure(figsize=(183 * MM, 247 * MM))
    G = gs.GridSpec(4, 12, figure=fig, height_ratios=[46, 30, 92, 28], hspace=0.42, wspace=1.3, left=0.06, right=0.985, top=0.975, bottom=0.025)
    # a
    ax = fig.add_subplot(G[0, 0:8]); draw_struct(ax); panel_letter(ax, "a", dx=-0.03, dy=1.04)
    # b
    ax = fig.add_subplot(G[0, 9:12])
    us = usage.reindex(CT_ORDER); yy = np.arange(len(CT_ORDER))[::-1]; left = np.zeros(len(yy))
    for cid, name, desc, col in ISO:
        v = us[cid].values * 100; ax.barh(yy, v, left=left, color=col, height=0.72, lw=0); left += v
    ax.barh(yy, us["other"].values * 100, left=left, color=OTHER, height=0.72, lw=0)
    ax.set_yticks(yy); ax.set_yticklabels([CTD[c][0] for c in CT_ORDER]); ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100]); ax.set_xlabel("RTN4 UMIs (%)")
    for t_, c in zip(ax.get_yticklabels(), CT_ORDER): t_.set_color(LABC.get(c, CTD[c][1]))
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    ax.set_title("Isoform usage per cell type", loc="left", x=-0.3)
    panel_letter(ax, "b", dx=-0.45, dy=1.0)
    # c
    sc_ = G[1, :].subgridspec(1, 6, wspace=0.04)
    for k, (cid, name, desc, col) in enumerate(ISO):
        cm = LinearSegmentedColormap.from_list("c", ["#f2f2f2", col, mpl.colors.to_hex(np.array(mpl.colors.to_rgb(col)) * 0.55)])
        ax = fig.add_subplot(sc_[0, k]); umap_ax(ax, RC[name].values, cm, name); ax.set_title(name, loc="left", x=0.12, fontsize=7)
        if k == 0:
            panel_letter(ax, "c", dx=-0.02, dy=1.0)
            t = ax.text(0.42, 0.03, "log CP10k", transform=ax.transAxes, fontsize=7, color=META, va="bottom")
            t.set_bbox(dict(fc="white", ec="none", pad=0.3)); t.set_position((0.41, 0.02))
    ax = fig.add_subplot(sc_[0, 5]); umap_ax(ax, RC.afe_psi.values, "RdBu_r", "Nogo-C exon PSI", vmax=1.0, clip=False)
    ax.set_title("Nogo-C exon PSI", loc="left", x=0.04, fontsize=7)
    # e
    sub = G[2, :].subgridspec(2, 12, height_ratios=[1, 1], hspace=0.55, wspace=1.3)
    ax = fig.add_subplot(G[2, 6:9]); hm = ax
    V = H1s[[f"share_{c}" for c in H1CT]].values.astype(float)
    cmap = mpl.colormaps["RdBu_r"].copy(); cmap.set_bad("#d9d9d9")
    ax.imshow(np.ma.masked_invalid(V), cmap=cmap, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    for i, r in H1s.iterrows():
        for c in str(r.called_in).split(";"):
            if c in H1CT: ax.scatter(H1CT.index(c), i, s=6, c="k", edgecolor="white", lw=0.4, zorder=3)
        if isinstance(r.called_reverse_in, str):
            for c in r.called_reverse_in.split(";"):
                if c in H1CT: ax.scatter(H1CT.index(c), i, s=6, facecolor="white", edgecolor="k", lw=0.5, zorder=3)
    n = len(H1s)
    ax.set_yticks(range(n)); ax.set_yticklabels(H1s.gene, fontstyle="italic"); ax.tick_params(axis="y", length=0)
    ax.set_xticks(range(len(H1CT))); ax.set_xticklabels([CTD[c][0] for c in H1CT], rotation=90); ax.xaxis.tick_top(); ax.tick_params(axis="x", length=0)
    for t_, c in zip(ax.get_xticklabels(), H1CT): t_.set_color(LABC.get(c, CTD[c][1]))
    [s_.set_visible(False) for s_ in ax.spines.values()]; ax.set_ylim(n - 0.5, -0.5)
    for i, r in H1s.iterrows():
        m = MECH.get(r.mech, r.mech)
        ax.add_patch(Rectangle((len(H1CT) - 0.2, i - 0.4), 0.8, 0.8, color=MECHC[m], clip_on=False, lw=0))
        dom = r.dom if len(r.dom) <= 34 else r.dom[:33] + "…"
        ax.text(len(H1CT) + 0.9, i, dom, fontsize=7, va="center")
    ax.text(len(H1CT) + 0.9, -1.0, "Pfam domains (+ gained, − lost\nin the cell-type isoform)", fontsize=7, va="bottom", color=META, linespacing=1.0)
    ax.set_title("Domain-changing isoform switches", loc="left", x=-0.35, y=1.14)
    panel_letter(ax, "e", dx=-0.45, dy=1.14)
    p = ax.get_position(); ax.set_position([p.x0, p.y0 + 0.04, p.width, p.height - 0.052])
    # d keys
    p = hm.get_position()
    kax = fig.add_axes([p.x0 - 0.06, p.y0 - 0.062, 0.6, 0.04]); kax.axis("off"); kax.set_xlim(0, 1); kax.set_ylim(-0.6, 1.2)
    cax = fig.add_axes([p.x0 - 0.06, p.y0 - 0.05, 0.11, 0.006]); cb = fig.colorbar(hm.images[0], cax=cax, orientation="horizontal")
    cb.set_ticks([0, 0.5, 1]); cb.ax.tick_params(labelsize=7, length=1.5, pad=1)
    kax.text(0.0, 0.85, "share of cell-type isoform in its pair", fontsize=7, color=META, va="bottom")
    kax.scatter([0.27], [0.35], s=6, c="k", edgecolor="white", lw=0.4); kax.text(0.29, 0.35, "switch called in this cell type", fontsize=7, va="center")
    kax.scatter([0.27], [-0.25], s=6, facecolor="white", edgecolor="k", lw=0.5); kax.text(0.29, -0.25, "partner called here (reverse)", fontsize=7, va="center")
    kax.text(0.7, 0.85, "structure class", fontsize=7, va="bottom", color=META)
    for j, (m, cc) in enumerate(MECHC.items()):
        xx = 0.7 + (j % 2) * 0.17; yy_ = 0.35 if j < 2 else -0.25
        if xx > 0.8: xx += 0.03
        kax.add_patch(Rectangle((xx, yy_ - 0.15), 0.016, 0.3, color=cc, lw=0)); kax.text(xx + 0.024, yy_, m, fontsize=7, va="center")
    # d
    ax = fig.add_subplot(sub[0, 0:3])
    order = ["Progenitors", "Cycling_cells", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors", "Bipolar_cells",
             "Amacrine_cells", "Horizontal_cells", "Muller_glia"]
    rng = np.random.default_rng(3)
    for i, c in enumerate(order):
        d = lib[lib.analysis_cell_type == c].psi.values
        if len(d) == 0: continue
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(d)), d, s=5, color=CTD[c][1], lw=0, alpha=0.85)
        ax.plot([i - 0.3, i + 0.3], [np.median(d)] * 2, color="k", lw=1.1)
    ax.set_xticks(range(len(order))); ax.set_xticklabels([CTD[c][0] for c in order], rotation=90)
    ax.set_ylim(-0.03, 1.05); ax.set_yticks([0, 0.5, 1]); ax.set_ylabel("Nogo-C exon PSI"); ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_title("Nogo-C exon, per library", loc="left", x=-0.2)
    panel_letter(ax, "d", dx=-0.3, dy=1.0)
    return fig


# ----------------------------------------------------------------------------------------------- main
def main(cfg=CONFIG):
    need = ["rtn4_cells.csv.gz", "rtn4_usage_celltype.csv", "rtn4_structures.json", "rtn4_nogoC_first_exon_psi_by_library.csv"]
    if cfg["rebuild_rtn4_inputs"] or not all((Path(cfg["rtn4_dir"]) / f).exists() for f in need):
        build_rtn4_inputs(cfg)
    out = Path(cfg["out_dir"]); out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(RC_STYLE)
    P = load_stage2(cfg)
    fig = draw(P)
    fig.savefig(out / "EDFig6_a-e.pdf", bbox_inches="tight")
    fig.savefig(out / "EDFig6_a-e.png", bbox_inches="tight", dpi=cfg["png_dpi"]); plt.close(fig)
    P["usage"].to_csv(out / "panel_b_usage_celltype.csv")
    P["lib"].groupby("analysis_cell_type").psi.agg(["median", "min", "max", "count"]).to_csv(out / "panel_d_nogoC_psi_summary.csv")
    print({"top_chain_umis": P["A"].umi.astype(int).tolist(), "d_groups": len(P["lib"]), "e_rows": len(P["H1s"])})


if __name__ == "__main__":
    main()
