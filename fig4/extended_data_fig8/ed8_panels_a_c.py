#!/usr/bin/env python3
"""
Extended Data Fig. 8 (microexons), panels a-c -- the code that made them, as one script.

  a  "Half of 66 microexon pairs edit a few residues in frame": the 66 cell-type isoform-marker pairs whose two
     isoforms differ by a microexon (<= 30 nt), in four classes.
  b  ERGIC3: 15-nt microexon adds 5 aa inside the COPII-coated ERV domain -- proteins (Pfam), chains around the
     microexon, microexon PSI per library x cell type.
  c  SFT2D1: 23-nt microexon shifts the frame (stop at residue 41, NMD) -- same layout.

Inputs: tables of the isoform-specific functional analysis (pairs with flags, Pfam hits, chain exons) and the atlas
count layer and two event definitions. Set ALL19_RESULTS for native event matrices when running directly.

From the reviewer folder run python run.py ed8-examples --out ../results/ed8-examples.
"""
import os
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
DATA = Path(os.environ.get("FLIGHTSEQ_DATA", HERE.parents[1] / "data"))
SRC = DATA / "figure4/ED8/examples"

# ----------------------------------------------------------------------------------------------- CONFIG
CONFIG = {
    "pairs": SRC / "unique_pairs_with_flags.tsv.gz",   # domain_sequence_followup/tables
    "pfam": SRC / "pfam_hits_merged.tsv.gz",           # domain_sequence_followup/tables
    "exons": SRC / "isoform_exons.tsv.gz",             # isoform_function_export
    "atlas_results": os.getenv("ALL19_RESULTS"),  # optional original event matrices
    "atlas": DATA / "atlases/all19/all19_final_atlas.h5ad",
    "groups": SRC / "pseudobulk_groups.tsv.gz",
    "arms": SRC / "event_arms.json",
    "out_dir": Path(os.getenv("ED8_OUT", ".")),
    "psi_min_umis": 20, "psi_min_cells": 20, "psi_exclude_samples": ["BD180c_ribodepleted"],
    "png_dpi": 300,
}

# the two examples: chains of the pair, the microexon, the drawn genomic window and the atlas SE event
EXI = {
    "ERGIC3": dict(strand="+", inc="SC_ERGIC3_a8785fdd377776", skp="SC_ERGIC3_63a735d13ea587", win=(35547412, 35556129),
                   mex=(35554372, 35554386), event="SE|ERGIC3|ENSG00000125991|chr20|+|35548865|35554371|35554386|35555043",
                   short="15-nt microexon adds 5 aa inside the COPII-coated ERV domain"),
    "SFT2D1": dict(strand="-", inc="SC_SFT2D1_da11f1e3102f14", skp="SC_SFT2D1_f0df97acca36ac", win=(166329507, 166342576),
                   mex=(166331385, 166331407), event="SE|SFT2D1|ENSG00000198818|chr6|-|166330247|166331384|166331407|166342418",
                   short="23-nt microexon shifts the frame: stop at residue 41, NMD"),
}
# protein drawings (residues), as read from the Pfam table, the pair table and the CDS (checked by protein_facts())
PROTEIN = {
    "ERGIC3": dict(rows=[(1, 388, [(7, 97, "ERGIC_N"), (145, 368, "COPII ERV")], (229, 234)),   # incl.: 388 aa, +5 aa at 229
                         (0, 383, [(7, 97, "ERGIC_N"), (145, 363, "COPII ERV")], None)]),       # skip: 383 aa
    "SFT2D1": dict(full=159, got1=(34, 144), shift_at=21, stop=41),
}
CDS_START = {"ERGIC3": 35542098, "SFT2D1": 166342481}   # GENCODE v49 start codons of ERGIC3-203 and SFT2D1-201

RC = {  # figure style used for the whole ED8
    "axes.labelsize": 8.0, "axes.linewidth": 0.6, "axes.spines.right": False, "axes.spines.top": False,
    "axes.titlelocation": "left", "axes.titlesize": 8.0, "font.family": ["sans-serif"], "font.size": 8.0,
    "legend.fontsize": 7.0, "legend.frameon": False, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": "tight", "savefig.dpi": 400.0, "xtick.labelsize": 7.0, "xtick.major.size": 3.0,
    "xtick.major.width": 0.6, "ytick.labelsize": 7.0, "ytick.major.size": 3.0, "ytick.major.width": 0.6,
}
MM = 1 / 25.4; META = "#6b6b6b"; MEX = "#d7191c"
CTD = {"Progenitors": ("Prog.", "#7a0f7a"), "Cycling_cells": ("Cycling", "#c71585"), "Precursors": ("PP", "#9b7fd4"),
       "Rod_photoreceptors": ("Rods", "#2e8b57"), "Cone_photoreceptors": ("Cones", "#f2694f"), "Bipolar_cells": ("BC", "#f28e1c"),
       "Amacrine_cells": ("AC", "#a68b00"), "Horizontal_cells": ("HC", "#808000"), "Muller_glia": ("MG", "#4169e1"),
       "Glia": ("Glia", "#108080"), "RPE_cells": ("RPE", "#8b4513")}
CTO = list(CTD)
CLS = [("in frame, inside Pfam domain", "#2c7bb6"), ("in frame, outside domains", "#abd9e9"),
       ("frameshift, NMD isoform", MEX), ("pair also differs elsewhere", "#d9d9d9")]


# ----------------------------------------------------------------------------------------------- data
def classify_pairs(cfg):
    """a: microexon marker pairs and their class."""
    u = pd.read_csv(cfg["pairs"], sep="\t")
    c = u[(u["F_microexon (<=30 nt)"] == 1) & (u.is_cand == 1)].copy()
    c["dir"] = np.where(c.ev_microexon_inc == 1, "inc", "skip")
    fp = c.ev_microexon_frame_preserving
    inframe = (c.protein_change == "internal_inframe_indel") & (c.diff_residues <= 10)
    c["cls2"] = np.select([(fp == 1) & inframe & c.diff_in_pfam_domain.eq(True),
                           (fp >= 1) & inframe,
                           (fp == 0) & (c.nmd_iso | c.nmd_partner)],
                          ["in frame, inside Pfam domain", "in frame, outside domains", "frameshift, NMD isoform"],
                          "pair also differs elsewhere")
    summ = c.groupby("cls2").agg(pairs=("gene", "size"), genes=("gene", "nunique"), strict=("strict", "sum"),
                                 genes_list=("gene", lambda s: ", ".join(sorted(set(s)))))
    return c, summ


def atlas_psi(cfg):
    """Sum every retained chain on each arm, including chains outside the illustrated pair."""
    import h5py
    from anndata.io import read_elem
    arms = json.loads(Path(cfg["arms"]).read_text())
    ids = sorted({t for a in arms.values() for arm in ("inclusion", "exclusion") for t in a[arm]})
    with h5py.File(cfg["atlas"]) as f:
        obs = read_elem(f["obs"])
        ix = read_elem(f["var"]).index.get_indexer(ids)
        if (ix < 0).any():
            raise ValueError("Missing all19 event chains")
        x = read_elem(f["layers/counts"])[:, ix].toarray().astype(np.int64)
    keys = ["sample", "analysis_cell_type"]
    grp = pd.read_csv(cfg["groups"], sep="\t")
    idx = pd.MultiIndex.from_frame(grp[keys])
    grouped = pd.DataFrame(x, columns=ids).groupby([obs[k].astype(str).to_numpy() for k in keys], observed=True)
    np.testing.assert_array_equal(grouped.size().reindex(idx), grp.n_cells)
    totals = grouped.sum().reindex(idx)
    result = {}
    for g, event in EXI.items():
        spec = arms[g]
        if spec["event_id"] != event["event"] or set(spec["inclusion"]) & set(spec["exclusion"]):
            raise ValueError(f"Check event arms for {g}")
        d = grp.copy()
        for col, arm in (("inc", "inclusion"), ("exc", "exclusion")):
            d[col] = totals[spec[arm]].sum(axis=1).to_numpy()
        d["n"] = d.inc + d.exc
        d["psi"] = d.inc / d.n.clip(lower=1)
        result[g] = d[grp.columns.tolist() + ["inc","exc","psi","n"]]
    return result


def microexon_psi(cfg):
    """b, c: microexon PSI per library x cell type from the atlas pseudobulk of each SE event."""
    if not cfg["atlas_results"]:
        return atlas_psi(cfg)
    R = Path(cfg["atlas_results"])
    ev = pd.read_csv(R / "events.tsv.gz", sep="\t")
    inc = sparse.load_npz(R / "inclusion_umi.npz").tocsc(); exc = sparse.load_npz(R / "exclusion_umi.npz").tocsc()
    grp = pd.read_csv(R / "pseudobulk_groups.tsv", sep="\t")
    PSI = {}
    for g, I in EXI.items():
        i = int(np.flatnonzero(ev.event_id.eq(I["event"]))[0])
        a = inc[:, i].toarray().ravel(); b = exc[:, i].toarray().ravel()
        d = grp.copy(); d["inc"] = a; d["exc"] = b; d["psi"] = a / (a + b).clip(1); d["n"] = a + b; PSI[g] = d
    return PSI


def cds_pos(exons, cds_start, strand, upto):
    """CDS nucleotides before genomic position `upto` (transcript direction)."""
    exs = sorted(exons) if strand == "+" else sorted(exons, reverse=True); n = 0
    for s, e in exs:
        a, b = (max(s, cds_start), min(e, upto - 1)) if strand == "+" else (max(s, upto + 1), min(e, cds_start))
        if b >= a: n += b - a + 1
    return n


def protein_facts(cfg, c, ex):
    """Where the drawn residue numbers come from, recomputed from the tables."""
    pf = pd.read_csv(cfg["pfam"], sep="\t"); out = {}
    for g, I in EXI.items():
        ids = [I["inc"], I["skp"]]
        out[g] = {"pfam": pf[pf.protein_id.isin(ids)][["protein_id", "pfam_name", "env_from", "env_to"]].dropna().to_dict("records")}
        row = c[(c.gene == g)].iloc[0]
        out[g]["protein_lengths"] = {row.transcript_id: int(row.prot_len_iso), row.partner_id: int(row.prot_len_partner)}
    erg = ex[ex.transcript_id == EXI["ERGIC3"]["inc"]][["start", "end"]].values.tolist()
    n = cds_pos(erg, CDS_START["ERGIC3"], "+", EXI["ERGIC3"]["mex"][0])
    out["ERGIC3"]["microexon_after_cds_nt"] = n; out["ERGIC3"]["insertion_at_residue"] = n // 3 + 1  # 1-based codon containing the insertion boundary
    sft = ex[ex.transcript_id == EXI["SFT2D1"]["skp"]][["start", "end"]].values.tolist()
    n2 = cds_pos(sft, CDS_START["SFT2D1"], "-", EXI["SFT2D1"]["mex"][1])
    out["SFT2D1"]["microexon_after_cds_nt"] = n2; out["SFT2D1"]["frameshift_after_residue"] = n2 / 3
    return out


# ----------------------------------------------------------------------------------------------- drawing
def draw(c, summ, ex, PSI, cfg):
    def exons_of(t): return sorted(map(tuple, ex[ex.transcript_id == t][["start", "end"]].values.tolist()))

    def model_disp(allex, strand, win):
        segs = []
        for a, b in sorted({e for e in allex if e[1] >= win[0] and e[0] <= win[1]}):
            if segs and a <= segs[-1][1] + 1: segs[-1][1] = max(segs[-1][1], b)
            else: segs.append([a, b])
        if strand == "-": segs = segs[::-1]
        SC = lambda w: max(w ** 0.6, 6); INTR = 22.0
        def disp(x):
            pos = 0.0
            for a, b in segs:
                w = b - a + 1
                if a <= x <= b: return pos + ((x - a) if strand == "+" else (b - x)) * SC(w) / w
                pos += SC(w) + INTR
            return None
        return disp, sum(SC(b - a + 1) for a, b in segs) + INTR * (len(segs) - 1)

    def draw_model(ax, g):   # chains around the microexon (red), introns at fixed length, 5' on the left
        I = EXI[g]; ei = exons_of(I["inc"]); es = exons_of(I["skp"])
        disp, tot = model_disp(ei + es, I["strand"], I["win"])
        for y, exs, col in [(1, ei, "#3a3a3a"), (0, es, "#9a9a9a")]:
            ax.plot([0, tot], [y, y], color=col, lw=0.6)
            for a, b in exs:
                if b < I["win"][0] or a > I["win"][1]: continue
                x0, x1 = sorted([disp(a), disp(b)]); cc = MEX if (a, b) == I["mex"] else col
                ax.add_patch(Rectangle((x0, y - 0.22), x1 - x0, 0.44, color=cc, lw=0, zorder=3))
        ax.set_xlim(-tot * 0.02, tot * 1.02); ax.set_ylim(-0.6, 1.6); ax.axis("off")
        ax.text(-tot * 0.04, 1, "incl.", ha="right", va="center", fontsize=7, color="#3a3a3a")
        ax.text(-tot * 0.04, 0, "skip", ha="right", va="center", fontsize=7, color="#9a9a9a")

    def draw_protein(ax, g):
        if g == "ERGIC3":
            for y, L, doms, ins in PROTEIN["ERGIC3"]["rows"]:
                ax.add_patch(Rectangle((0, y - 0.08), L, 0.16, color="#bdbdbd", lw=0))
                for a, b, n in doms:
                    ax.add_patch(Rectangle((a, y - 0.22), b - a, 0.44, color="#2c7bb6", lw=0, alpha=0.85))
                    if y == 1: ax.text((a + b) / 2, y + 0.32, n, ha="center", va="bottom", fontsize=7, color="#2c7bb6")
                if ins: ax.add_patch(Rectangle((ins[0], y - 0.3), ins[1] - ins[0] + 2, 0.6, color=MEX, lw=0, zorder=4))
                ax.text(L + 8, y, f"{L} aa", va="center", fontsize=7)
            ax.set_xlim(0, 440)
        else:
            P = PROTEIN["SFT2D1"]; L = P["full"]; a, b = P["got1"]
            y = 0; ax.add_patch(Rectangle((0, y - 0.08), L, 0.16, color="#bdbdbd", lw=0)); ax.add_patch(Rectangle((a, y - 0.22), b - a, 0.44, color="#2c7bb6", lw=0, alpha=0.85))
            ax.text((a + b) / 2, y - 0.3, "Got1", ha="center", va="top", fontsize=7, color="#2c7bb6"); ax.text(L + 8, y, f"{L} aa", va="center", fontsize=7)
            y = 1; ax.add_patch(Rectangle((0, y - 0.08), P["shift_at"], 0.16, color="#bdbdbd", lw=0))
            ax.add_patch(Rectangle((P["shift_at"], y - 0.08), P["stop"] - P["shift_at"], 0.16, color=MEX, lw=0))
            ax.plot([P["stop"], P["stop"]], [y - 0.25, y + 0.25], color="k", lw=1.0)
            ax.text(P["stop"] + 8, y, f"{P['stop']} aa, PTC → NMD", va="center", fontsize=7, color=MEX)
            ax.set_xlim(0, 200)
        ax.set_ylim(-0.75, 1.75); ax.axis("off")

    def draw_psi(ax, g, show_x):
        d = PSI[g]; d = d[(d.n >= cfg["psi_min_umis"]) & (d.n_cells >= cfg["psi_min_cells"]) &
                          ~d["sample"].isin(cfg["psi_exclude_samples"]) & d.analysis_cell_type.isin(CTO)]
        rng = np.random.default_rng(1)
        for i, ct in enumerate(CTO):
            v = d[d.analysis_cell_type == ct].psi.values
            if len(v) == 0: continue
            ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=4, color=CTD[ct][1], lw=0, alpha=0.85)
            ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color="k", lw=1)
        ax.set_xlim(-0.6, len(CTO) - 0.4); ax.set_ylim(-0.04, 1.04); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "", "1"])
        ax.set_xticks(range(len(CTO)))
        if show_x:
            ax.set_xticklabels([CTD[c_][0] for c_ in CTO], rotation=90)
            for t, c_ in zip(ax.get_xticklabels(), CTO): t.set_color(CTD[c_][1])
        else: ax.set_xticklabels([])
        ax.set_ylabel("Microexon PSI")
        return d

    fig = plt.figure(figsize=(183 * MM, 150 * MM))   # the ED8 page; d and e sat below
    # a
    axa = fig.add_axes([0.17, 0.60, 0.17, 0.27])
    cnts = summ.reindex([k for k, _ in CLS]); ys = np.arange(len(CLS))[::-1]
    axa.barh(ys, cnts.pairs.values, color=[cl for _, cl in CLS], height=0.65)
    for y, (k, _) in zip(ys, CLS):
        axa.text(cnts.loc[k, "pairs"] + 0.8, y, f"{cnts.loc[k, 'pairs']} ({cnts.loc[k, 'genes']} genes)", va="center", fontsize=7)
    axa.set_yticks(ys); axa.set_yticklabels(["in frame,\ninside Pfam domain", "in frame,\noutside domains", "frameshift,\nNMD isoform", "pair also differs\nelsewhere"])
    axa.set_xlim(0, 40); axa.set_xlabel("Microexon marker pairs")
    axa.set_title(f"Half of {int(summ.pairs.sum())} microexon pairs edit\na few residues in frame", loc="left", x=-0.92)
    # b, c
    shown = {}
    for k, (g, y0) in enumerate([("ERGIC3", 0.735), ("SFT2D1", 0.515)]):
        axm = fig.add_axes([0.42, y0 + 0.02, 0.20, 0.11]); draw_model(axm, g)
        axp = fig.add_axes([0.42, y0 + 0.125, 0.20, 0.075]); draw_protein(axp, g)
        axs = fig.add_axes([0.70, y0 + 0.03, 0.27, 0.15]); shown[g] = draw_psi(axs, g, show_x=(k == 1))
        tg = fig.text(0.42, y0 + 0.222, g, fontsize=8, fontstyle="italic", fontweight="bold", ha="left", va="bottom")
        fig.texts[-1].axes = None
        axm.annotate(EXI[g]["short"], xy=(1, 0), xycoords=tg, xytext=(4, 0), textcoords="offset points", fontsize=8,
                     ha="left", va="bottom", annotation_clip=False)
    for x, y, l in [(0.005, 0.965, "a"), (0.37, 0.965, "b"), (0.37, 0.735, "c")]:
        fig.text(x, y, l, fontweight="bold", fontsize=9, va="bottom")
    return fig, shown


# ----------------------------------------------------------------------------------------------- main
def main(cfg=CONFIG):
    out = Path(cfg["out_dir"]); out.mkdir(parents=True, exist_ok=True)
    c, summ = classify_pairs(cfg)
    ex = pd.read_csv(cfg["exons"], sep="\t")
    PSI = microexon_psi(cfg)
    plt.rcParams.update(RC)
    fig, shown = draw(c, summ, ex, PSI, cfg)
    fig.savefig(out / "EDFig8_a-c.pdf"); fig.savefig(out / "EDFig8_a-c.png", dpi=cfg["png_dpi"]); plt.close(fig)
    cols = ["gene", "celltypes", "transcript_id", "partner_id", "dir", "cls2", "protein_change", "diff_residues", "diff_pfam_domains",
            "nmd_iso", "nmd_partner", "prot_len_iso", "prot_len_partner", "delta_usage", "strict", "mechanism_class"]
    c[cols].sort_values(["cls2", "delta_usage"], ascending=[True, False]).to_csv(out / "panel_a_microexon_pairs_classified.csv", index=False)
    summ.to_csv(out / "panel_a_class_counts.csv")
    pd.concat([d.assign(gene=g) for g, d in shown.items()]).to_csv(out / "panel_bc_microexon_psi_by_library.csv", index=False)
    facts = protein_facts(cfg, c, ex)
    # Check the labels used for the schematic against the supplied protein tables.
    for gene, (long_len, short_len, domains) in {
        "ERGIC3": (388,383, [("COPIIcoated_ERV",145,363), ("COPIIcoated_ERV",145,368),
                             ("ERGIC_N",7,97), ("ERGIC_N",7,97)]),
        "SFT2D1": (159,41, [("Got1",34,144)])}.items():
        f = facts[gene]
        found = sorted((x["pfam_name"], x["env_from"], x["env_to"]) for x in f["pfam"])
        if sorted(f["protein_lengths"].values()) != [short_len, long_len] or found != domains:
            raise ValueError(f"Protein annotations disagree with the schematic for {gene}")
    if facts["ERGIC3"]["insertion_at_residue"] != 229 or facts["SFT2D1"]["frameshift_after_residue"] != 21:
        raise ValueError("Check positions used by the protein drawings")
    json.dump({"panel_a": summ[["pairs", "genes"]].to_dict("index"), "protein_facts": facts}, open(out / "summary_panels_a_c.json", "w"), indent=1, default=str)
    print(json.dumps({"panel_a": summ[["pairs", "genes"]].to_dict("index"), "protein_facts": facts}, indent=1, default=str))


if __name__ == "__main__":
    main()
