#!/usr/bin/env python3
"""
Extended Data Fig. 8 (microexons), panels d and e -- the code that drew them, as one script.

  d  "SRRM3/4 rise and PTBP1 falls with microexon inclusion": dot plot of nine splicing regulators per cell type
     (size = % cells with >= 1 UMI, colour = pooled log1p CP10k scaled 0-1 per gene) beside the microexon index.
  e  "Index tracks SRRM3/4 and PTBP1 across 161 library x cell-type groups": microexon inclusion index per
     library x cell type against pooled log1p CP10k of SRRM3 + SRRM4 and of PTBP1, Spearman rho.

Two stages:
  1. build_regulator_counts(): one pass over the per-sample hybrid splice-chain matrices of the all19 atlas, keeping
     only chains of the regulator genes, with the same chain-retention rule as the atlas (>= 20 cells with the chain
     over all barcodes, and >= 20 annotated cells in at least one sample). Writes one small table of regulator UMIs
     per annotated cell. That table is included in figure4/ED8, so stage 1 runs only if it is missing or
     CONFIG["rebuild_regulator_counts"] is True (it then needs CONFIG["matrix_dir"], ~2.5 GB of .mtx).
  2. panels: regulator expression per cell type (d) and per library x cell type (e), the microexon indices from the
     isoform-specific functional analysis tables, and the drawing.

Run:  python ed8_panels_d_e.py          (Python >= 3.8, numpy, pandas, scipy, matplotlib)
"""
import os
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent

# ----------------------------------------------------------------------------------------------- CONFIG
DATA = Path(os.environ.get("FLIGHTSEQ_DATA", HERE.parents[1] / "data"))
INPUT = DATA / "figure4/ED8"
CONFIG = {
    # stage 1 (only if the per-cell regulator table is missing or rebuild is requested)
    "matrix_dir": Path(os.environ.get("ED8_MATRIX_DIR", DATA / "flightcollapse_dev/organoid_pooled_all19_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial")),
    "rebuild_regulator_counts": False,
    "min_chain_cells_all": 20,         # chain kept if >= 20 matrix entries (cells) over all barcodes of all samples ...
    "min_chain_cells_one_sample": 20,  # ... and >= 20 annotated cells with UMIs in at least one sample
    # inputs
    "cell_annotations": DATA / "atlases/all19/final_cell_annotations.tsv.gz",       # all19 atlas release
    "regulator_counts": INPUT / "regulator_umis_per_cell.tsv.gz",      # stage-1 output
    "index_by_sample": DATA / "figure4/panel_data/D_microexon_index_by_sample.tsv",        # panel e index (library x cell type)
    "index_by_celltype": INPUT / "microexon_inclusion_index_by_celltype.tsv",  # panel d index column
    "out_dir": Path(os.environ.get("ED8_OUT", "results/ED8")),
    # analysis
    "regulators_counted": ["SRRM4", "SRRM3", "PTBP1", "PTBP2", "RBFOX1", "RBFOX2", "RBFOX3", "NOVA1", "NOVA2",
                           "ELAVL4", "ELAVL3", "MSI1", "CELF4"],
    "regulators_shown": ["SRRM4", "SRRM3", "PTBP1", "PTBP2", "RBFOX1", "NOVA1", "ELAVL4", "MSI1", "CELF4"],
    "exclude_samples_e": ["BD180c_ribodepleted"],
    "panel_letters": {"d": "d", "e": "e"},   # None -> no letters
    "png_dpi": 300,
}

RC = {  # figure style used for the whole ED8 (matplotlib 3.11; base 8 pt, annotations/ticks 7 pt)
    "axes.labelsize": 8.0, "axes.linewidth": 0.6, "axes.spines.right": False, "axes.spines.top": False,
    "axes.titlelocation": "left", "axes.titlesize": 8.0, "font.family": ["sans-serif"], "font.size": 8.0,
    "legend.fontsize": 7.0, "legend.frameon": False, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": "standard", "savefig.dpi": 400.0, "xtick.labelsize": 7.0, "xtick.major.size": 3.0,
    "xtick.major.width": 0.6, "ytick.labelsize": 7.0, "ytick.major.size": 3.0, "ytick.major.width": 0.6,
}
MM = 1 / 25.4
# cell types shown (order = colour key of the figure); Unresolved, RGC-like and Vascular are not shown
CTD = {"Progenitors": ("Prog.", "#7a0f7a"), "Cycling_cells": ("Cycling", "#c71585"), "Precursors": ("PP", "#9b7fd4"),
       "Rod_photoreceptors": ("Rods", "#2e8b57"), "Cone_photoreceptors": ("Cones", "#f2694f"), "Bipolar_cells": ("BC", "#f28e1c"),
       "Amacrine_cells": ("AC", "#a68b00"), "Horizontal_cells": ("HC", "#808000"), "Muller_glia": ("MG", "#4169e1"),
       "Glia": ("Glia", "#108080"), "RPE_cells": ("RPE", "#8b4513")}
CTO = list(CTD)


# ----------------------------------------------------------------------------------------------- stage 1
def chain_gene(name):  # SC_<GENE>_<hash> -> GENE
    return name[3:].rsplit("_", 1)[0]


def build_regulator_counts(cfg):
    """Regulator UMIs per annotated cell, from the raw per-sample chain matrices (only regulator chains are kept)."""
    M = Path(cfg["matrix_dir"]); REG = cfg["regulators_counted"]
    obs = pd.read_csv(cfg["cell_annotations"], sep="\t", index_col=0, low_memory=False)
    cpos = pd.Series(np.arange(len(obs)), index=obs.index)
    joint = pd.read_csv(next((M / "matrix").glob("*_joint_isoforms.txt")), header=None)[0].to_numpy()
    jidx = pd.Index(joint)
    is_reg = np.isin([chain_gene(j) for j in joint], REG)
    reg_j = np.where(is_reg)[0]
    raw_cells = np.zeros(len(joint), np.int64)
    parts = []
    for d in sorted(p for p in (M / "samples").iterdir() if p.is_dir()):
        s = d.name
        cells = pd.read_csv(d / f"{s}_joint_cells.txt", header=None)[0].to_numpy()
        isos = pd.read_csv(d / f"{s}_joint_isoforms.txt", header=None)[0]
        imap = jidx.get_indexer(isos); assert (imap >= 0).all()
        df = pd.read_csv(d / f"{s}_joint_umi_corrected_isoform_matrix.mtx", sep=" ", comment="%", header=None,
                         names=["i", "c", "v"], dtype={"i": np.int64, "c": np.int64, "v": np.int64}).iloc[1:]
        i = imap[df.i.to_numpy() - 1]
        raw_cells += np.bincount(i, minlength=len(joint))          # every barcode counts here, as in the atlas
        k = is_reg[i]
        r = cpos.reindex([f"{s}:{b}" for b in cells]).to_numpy()[df.c.to_numpy()[k] - 1]
        q = pd.DataFrame({"row": r, "j": i[k], "v": df.v.to_numpy()[k], "sample": s}).dropna(subset=["row"])
        q["row"] = q.row.astype(np.int64)
        parts.append(q.groupby(["row", "j", "sample"], as_index=False).v.sum())   # duplicates summed, as in a sparse matrix
        print(s, flush=True)
    Q = pd.concat(parts, ignore_index=True)
    per_sample = Q[Q.v > 0].groupby(["j", "sample"]).size().groupby("j").max()
    keep = set(reg_j[raw_cells[reg_j] >= cfg["min_chain_cells_all"]]) & \
           set(per_sample[per_sample >= cfg["min_chain_cells_one_sample"]].index)
    Q = Q[Q.j.isin(keep)]
    Q["gene"] = [chain_gene(joint[j]) for j in Q.j]
    R = Q.pivot_table(index="row", columns="gene", values="v", aggfunc="sum", fill_value=0).reindex(
        index=np.arange(len(obs)), columns=REG, fill_value=0)
    out = pd.DataFrame({"cell_id": obs.index, "sample": obs["sample"].values, "cell_type": obs.cell_type.values,
                        "total_umis_retained": obs.total_counts_retained.values})
    out = pd.concat([out, R.reset_index(drop=True).astype(int)], axis=1)
    kept = pd.Series([chain_gene(joint[j]) for j in sorted(keep)]).value_counts().reindex(REG, fill_value=0)
    print("retained regulator chains per gene:", kept.to_dict())
    out.to_csv(cfg["regulator_counts"], sep="\t", index=False)
    return out


# ----------------------------------------------------------------------------------------------- stage 2: data
def panel_data(cfg):
    REG, REGS = cfg["regulators_counted"], cfg["regulators_shown"]
    cnt = pd.read_csv(cfg["regulator_counts"], sep="\t").rename(columns={"total_umis_retained": "tot"})
    # d: % cells with >= 1 UMI; pooled log1p CP10k per cell type (all libraries), scaled 0-1 per gene over shown types
    expr = np.log1p(cnt[REG].div(cnt.tot, axis=0) * 1e4); expr["cell_type"] = cnt.cell_type
    ex2 = expr[expr.cell_type.isin(CTO)]
    pct = ex2.groupby("cell_type")[REGS].apply(lambda d: (d > 0).mean()).reindex(CTO)
    pc = cnt.groupby("cell_type")[REG + ["tot"]].sum(); pce = np.log1p(pc[REG].div(pc.tot, axis=0) * 1e4)
    pcm = pce.reindex(CTO)[REGS]; pcs = (pcm - pcm.min()) / (pcm.max() - pcm.min())
    ci = pd.read_csv(cfg["index_by_celltype"], sep="\t")
    idx = ci.set_index("cell_type").inclusion_index.reindex(CTO)
    rowo = idx.sort_values(ascending=False).index.tolist()
    # e: pooled log1p CP10k per library x cell type, merged with the index of that group
    pb = cnt.groupby(["sample", "cell_type"])[REG + ["tot"]].sum()
    pbe = np.log1p(pb[REG].div(pb.tot, axis=0) * 1e4).reset_index()
    mi = pd.read_csv(cfg["index_by_sample"], sep="\t")
    m = mi.merge(pbe, on=["sample", "cell_type"])
    m["SRRM34"] = np.log1p(np.expm1(m.SRRM3) + np.expm1(m.SRRM4))
    md = m[m.cell_type.isin(CTO) & ~m["sample"].isin(cfg["exclude_samples_e"])].copy()
    rs = stats.spearmanr(md.SRRM34, md["index"]); rp = stats.spearmanr(md.PTBP1, md["index"])
    return dict(pct=pct, pcm=pcm, pcs=pcs, idx=idx, rowo=rowo, md=md, rs=rs, rp=rp)


# ----------------------------------------------------------------------------------------------- drawing
def canvas():
    """The ED8 page (183 x 150 mm); panels are placed in figure coordinates as in the figure."""
    return plt.figure(figsize=(183 * MM, 150 * MM))


def draw_panel_d(fig, P, cfg, letter):
    REGS = cfg["regulators_shown"]; pct, pcs, idx, ROWO = P["pct"], P["pcs"], P["idx"], P["rowo"]
    axd = fig.add_axes([0.09, 0.135, 0.43, 0.265])
    cm_ = plt.get_cmap("Reds"); cmi = plt.get_cmap("coolwarm")
    for i, ct in enumerate(ROWO):
        y = len(ROWO) - 1 - i
        for j, gname in enumerate(REGS):
            axd.scatter(j, y, s=4 + 60 * pct.loc[ct, gname], color=cm_(0.1 + 0.9 * pcs.loc[ct, gname]), edgecolor="#999999", lw=0.3)
        axd.add_patch(Rectangle((len(REGS) + 0.1 - 0.35, y - 0.35), 0.7, 0.7, color=cmi(idx[ct]), lw=0))
    axd.set_xticks(list(range(len(REGS))) + [len(REGS) + 0.1])
    axd.set_xticklabels(REGS + ["microexon\nindex"], rotation=90, fontstyle="normal")
    for t in axd.get_xticklabels()[:-1]:
        t.set_fontstyle("italic")
    axd.set_yticks(range(len(ROWO))); axd.set_yticklabels([CTD[c][0] for c in ROWO][::-1])
    for t, c_ in zip(axd.get_yticklabels(), ROWO[::-1]):
        t.set_color(CTD[c_][1])
    axd.set_xlim(-0.6, len(REGS) + 0.7); axd.set_ylim(-0.6, len(ROWO) - 0.4)
    axd.spines["left"].set_visible(False); axd.spines["bottom"].set_visible(False); axd.tick_params(length=0)
    axd.set_title("SRRM3/4 rise and PTBP1 falls with microexon inclusion", loc="left", x=-0.12)
    # keys
    kx = 0.535; arts = []
    arts.append(fig.text(kx, 0.405, "% cells\nexpressing", fontsize=7, va="top"))
    for i, p in enumerate([0.1, 0.4, 0.8]):
        arts.append(fig.add_artist(Line2D([kx + 0.012], [0.345 - i * 0.028], marker="o", ls="", ms=np.sqrt(4 + 60 * p), mfc="#bbbbbb",
                                          mec="#999999", mew=0.3, transform=fig.transFigure)))
        arts.append(fig.text(kx + 0.03, 0.345 - i * 0.028, f"{int(p * 100)}", fontsize=7, va="center"))
    cax = fig.add_axes([kx, 0.20, 0.06, 0.012])
    cb = mpl.colorbar.ColorbarBase(cax, cmap=cm_, orientation="horizontal", norm=mpl.colors.Normalize(0, 1)); cb.set_ticks([0, 1]); cb.outline.set_visible(False)
    arts.append(fig.text(kx, 0.218, "pooled, scaled\nper gene", fontsize=7, va="bottom"))
    cax2 = fig.add_axes([kx, 0.115, 0.06, 0.012])
    cb2 = mpl.colorbar.ColorbarBase(cax2, cmap=cmi, orientation="horizontal", norm=mpl.colors.Normalize(0, 1)); cb2.set_ticks([0, 1]); cb2.outline.set_visible(False)
    arts.append(fig.text(kx, 0.132, "index", fontsize=7, va="bottom"))
    if letter:
        arts.append(fig.text(0.005, 0.425, letter, fontweight="bold", fontsize=9, va="bottom"))
    return [axd, cax, cax2], arts


def draw_panel_e(fig, P, cfg, letter):
    md, rs, rp = P["md"], P["rs"], P["rp"]; axes = []; arts = []
    for k, (col, lab, r) in enumerate([("SRRM34", "SRRM3 + SRRM4", rs), ("PTBP1", "PTBP1", rp)]):
        ax = fig.add_axes([0.70 + k * 0.155, 0.15, 0.125, 0.25])
        for ct in CTO:
            q = md[md.cell_type == ct]; ax.scatter(q[col], q["index"], s=5, color=CTD[ct][1], lw=0, alpha=0.9)
        ax.set_xlabel(f"{lab}\n(log1p CP10k)"); ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1])
        if k == 0:
            ax.set_ylabel("Microexon inclusion index")
        else:
            ax.set_yticklabels([])
        ax.text(0.97, 0.04 if k == 0 else 0.96, f"ρ = {r.correlation:.2f}", transform=ax.transAxes, ha="right",
                va="bottom" if k == 0 else "top", fontsize=7)
        ax.margins(x=0.05); axes.append(ax)
    arts.append(fig.text(0.665, 0.415, f"Index tracks SRRM3/4 and PTBP1\nacross {len(md)} library × cell-type groups", fontsize=8, va="bottom"))
    if letter:
        arts.append(fig.text(0.645, 0.425, letter, fontweight="bold", fontsize=9, va="bottom"))
    return axes, arts


def save_panel(fig, axes, arts, stem, out, dpi):
    """Save only the given panel by cropping the page to its tight box."""
    from matplotlib.transforms import Bbox
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    bb = Bbox.union([a.get_tightbbox(r) for a in axes] + [a.get_window_extent(r) for a in arts])
    bb = bb.transformed(fig.dpi_scale_trans.inverted()).padded(0.04)
    fig.savefig(out / f"{stem}.pdf", bbox_inches=bb)
    fig.savefig(out / f"{stem}.png", bbox_inches=bb, dpi=dpi)


# ----------------------------------------------------------------------------------------------- main
def main(cfg=CONFIG):
    out = Path(cfg["out_dir"]); out.mkdir(parents=True, exist_ok=True)
    if cfg["rebuild_regulator_counts"] or not Path(cfg["regulator_counts"]).exists():
        cfg = dict(cfg, regulator_counts=out / "regulator_umis_per_cell.tsv.gz")
        build_regulator_counts(cfg)
    P = panel_data(cfg)
    plt.rcParams.update(RC)
    L = cfg["panel_letters"] or {}
    fig = canvas(); axes, arts = draw_panel_d(fig, P, cfg, L.get("d"))
    save_panel(fig, axes, arts, "EDFig8d_regulators_by_celltype", out, cfg["png_dpi"]); plt.close(fig)
    fig = canvas(); axes, arts = draw_panel_e(fig, P, cfg, L.get("e"))
    save_panel(fig, axes, arts, "EDFig8e_index_vs_regulators", out, cfg["png_dpi"]); plt.close(fig)

    pd.concat({"pct_expressing": P["pct"], "pooled_log1p_cp10k": P["pcm"], "scaled_0_1": P["pcs"]}, axis=1) \
        .assign(microexon_index=P["idx"]).to_csv(out / "panel_d_regulators_by_celltype.csv")
    P["md"].to_csv(out / "panel_e_index_vs_regulators.csv", index=False)
    summ = {"e_groups": len(P["md"]),
            "e_spearman_SRRM3+4": {"rho": round(float(P["rs"].correlation), 4), "p": float(P["rs"].pvalue)},
            "e_spearman_PTBP1": {"rho": round(float(P["rp"].correlation), 4), "p": float(P["rp"].pvalue)},
            "d_row_order_by_index": P["rowo"], "d_index": P["idx"].round(4).to_dict()}
    json.dump(summ, open(out / "summary_panels_d_e.json", "w"), indent=1)
    print(json.dumps(summ, indent=1))
    return P


if __name__ == "__main__":
    main()
