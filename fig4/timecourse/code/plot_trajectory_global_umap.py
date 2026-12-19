"""Trajectories drawn on the grouping's full UMAP: every cell in grey, only the chosen branch coloured.

    LR_ROOT=data/BD_SR_analysis/LR_isoform_timecourse_pooled python plot_trajectory_global_umap.py

Per grouping, writes <ROOT>/<group>/trajectory_umaps/
    <group>_dpt_global_umap.png                       DPT, one panel per lineage group x embedding
    <group>_monocle3_<unit>_<run>_global_umap.png     Monocle3, one panel per branch
The UMAP is the grouping's own (Harmony by sample over all QC cells, from lr_isoform_timecourse.py,
results/cells.csv.gz). Each trajectory was fitted on its lineage group's own embedding (uncorrected or
Harmony) and is only projected here: cells coloured by pseudotime rank on the branch, the line joins
the medoid (most central cell) of PATH_BINS equal-count pseudotime bins (start = open circle, end = arrow).
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

# =============================================================================
# CONFIG
# =============================================================================
ROOT = os.environ.get("LR_ROOT", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled")
GROUPS = ["std11", "std13", "std19"]
UNITS = ["Photoreceptor_lineage", "Progenitor_glia", "Interneurons"]
RUNS = {"uncorrected": ("r_export_lr", {"monocle3": ["results_fromscratch", "results"]}),
        "harmony": ("r_export_lr_harmony", {"monocle3": ["results"]})}
RUN_LABEL = {"uncorrected": "uncorrected", "harmony": "Harmony by sample"}
WEIGHT_CUTOFF = 0.5            # as lr_trajectories.py
MIN_BRANCH_CELLS = 200         # as lr_trajectories.py (smaller branches have no heatmap either)
PATH_BINS = 12
NCOL = 6
PANEL = 3.0                    # inches per panel
CMAP = "viridis"
BG, UNIT_BG = "#e4e4e4", "#b9b9b9"
CT_COLORS = ["#2a78d6", "#e87ba4", "#1baf7a", "#eda100", "#4a3aa7", "#eb6834", "#008300", "#e34948",
             "#5f7f8c", "#a0785a", "#86b6ef", "#b9a3e3", "#7fc9b0"]
GREY_TYPES = {"Doublet_like", "Low_confidence"}
DPI = 150
# =============================================================================


def load_group(g):
    cells = pd.read_csv(os.path.join(ROOT, g, "results", "cells.csv.gz"), index_col=0)
    return cells[["sample", "week", "cell_type", "umap1", "umap2"]]


def branches(g, run, u, tool):
    """[(label, cells, pseudotime)] for every branch with enough cells."""
    exp, prefer = RUNS[run]
    d = os.path.join(ROOT, g, exp, u)
    obs = pd.read_csv(os.path.join(d, "obs.csv"))
    if tool == "dpt":
        return [("L1", obs.cell.to_numpy(), obs.dpt.to_numpy(float))], obs.cell.to_numpy()
    out = []
    for sub in prefer[tool]:
        p = os.path.join(d, sub, f"{tool}_pseudotime.csv")
        if not os.path.exists(p):
            continue
        pt = pd.read_csv(p).set_index("cell").reindex(obs.cell)
        for c in [c for c in pt.columns if c.startswith("pt_")]:
            L = c[3:]
            on = np.isfinite(pt[c].to_numpy(float)) & (pt[f"w_{L}"].to_numpy(float) >= WEIGHT_CUTOFF)
            if on.sum() >= MIN_BRANCH_CELLS:
                out.append((L, pt.index[on].to_numpy(), pt[c].to_numpy(float)[on]))
        break
    return out, obs.cell.to_numpy()


def draw_reference(ax, C):
    types = [t for t in C.cell_type.value_counts().index if t not in GREY_TYPES] + \
            [t for t in GREY_TYPES if t in set(C.cell_type)]
    order = np.random.default_rng(0).permutation(len(C))
    col = {t: ("#cfcfcf" if t in GREY_TYPES else CT_COLORS[i % len(CT_COLORS)]) for i, t in enumerate(types)}
    ax.scatter(C.umap1.values[order], C.umap2.values[order], s=0.6, c=C.cell_type.map(col).values[order],
               linewidths=0, rasterized=True)
    for t in types:
        if t in GREY_TYPES:
            continue
        m = C.cell_type == t
        if m.sum() > 150:
            ax.text(np.median(C.umap1[m]), np.median(C.umap2[m]), t.replace("_", " "), fontsize=5.5,
                    ha="center", va="center", color="#1a1a1a",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.7))
    ax.set_title("cell types (all cells)", fontsize=8, loc="left")


def medoid(P, n=400):
    """the bin's most central cell (sum of distances), so the path stays on populated regions"""
    if len(P) > n:
        P = P[np.random.default_rng(0).choice(len(P), n, replace=False)]
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    return P[D.sum(1).argmin()]


def draw_branch(ax, C, unit_cells, cells, pt, week, title):
    ax.scatter(C.umap1, C.umap2, s=0.4, c=BG, linewidths=0, rasterized=True)
    U = C.reindex(unit_cells).dropna(subset=["umap1"])
    ax.scatter(U.umap1, U.umap2, s=0.5, c=UNIT_BG, linewidths=0, rasterized=True)
    B = C.reindex(cells)
    ok = B.umap1.notna().to_numpy()
    B, p = B[ok], pt[ok]
    r = stats.rankdata(p) / len(p)
    o = np.argsort(r)
    ax.scatter(B.umap1.values[o], B.umap2.values[o], s=1.6, c=r[o], cmap=CMAP, vmin=0, vmax=1,
               linewidths=0, rasterized=True)
    # path through the median position of equal-count pseudotime bins
    edges = np.linspace(0, len(o), PATH_BINS + 1).astype(int)
    xy = np.c_[B.umap1.values, B.umap2.values]
    pts = np.array([medoid(xy[o[a:b]]) for a, b in zip(edges[:-1], edges[1:])])
    xs, ys = pts[:, 0], pts[:, 1]
    ax.plot(xs, ys, color="white", lw=3.2, solid_capstyle="round", zorder=4)
    ax.plot(xs, ys, color="#111111", lw=1.3, solid_capstyle="round", zorder=5)
    ax.annotate("", xy=(xs[-1], ys[-1]), xytext=(xs[-2], ys[-2]), zorder=6,
                arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.3, mutation_scale=11))
    ax.scatter([xs[0]], [ys[0]], s=26, facecolor="white", edgecolor="#111111", lw=1.3, zorder=6)
    rho = stats.spearmanr(p, week.reindex(B.index).values).statistic
    ax.set_title(f"{title}\n{len(B):,} cells · ρ week {rho:.2f}", fontsize=8, loc="left")
    return rho


def frame(ax, C):
    ax.set_xticks([]), ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    pad = 0.03 * (C.umap1.max() - C.umap1.min())
    ax.set_xlim(C.umap1.min() - pad, C.umap1.max() + pad)
    ax.set_ylim(C.umap2.min() - pad, C.umap2.max() + pad)
    ax.set_aspect("equal", adjustable="box")


def colorbar(fig):
    cax = fig.add_axes([0.80, 0.012, 0.14, 0.008])
    sm = plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(0, 1))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_ticks([0, 1]), cb.set_ticklabels(["early", "late"]), cb.ax.tick_params(labelsize=7)
    cb.set_label("pseudotime rank on the branch", fontsize=7)


def save(fig, path, title, sub):
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, fontweight="bold", y=0.995)
    fig.text(0.01, 0.012, sub, fontsize=7, color="#555555", va="bottom")
    colorbar(fig)
    fig.savefig(path, dpi=DPI, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("->", path)


NOTE = ("Grey: all QC cells of the grouping; darker grey: the lineage group's cells; colour: cells on the branch.\n"
        "UMAP = grouping-wide Harmony embedding; the trajectory was fitted on the lineage group's own embedding.\n"
        "Line: most central cell of 12 equal-count pseudotime bins (open circle = start, arrow = end).")


def main():
    for g in GROUPS:
        if not os.path.exists(os.path.join(ROOT, g, "results", "cells.csv.gz")):
            continue
        C = load_group(g)
        week = C.week
        od = os.path.join(ROOT, g, "trajectory_umaps")
        os.makedirs(od, exist_ok=True)
        # DPT: rows = embedding, columns = lineage group, plus a reference panel
        runs = [r for r in RUNS if os.path.isdir(os.path.join(ROOT, g, RUNS[r][0]))]
        fig, axs = plt.subplots(len(runs), len(UNITS) + 1, figsize=(PANEL * (len(UNITS) + 1), PANEL * len(runs) + 0.5),
                                squeeze=False)
        for i, run in enumerate(runs):
            draw_reference(axs[i, 0], C) if i == 0 else axs[i, 0].set_visible(False)
            frame(axs[i, 0], C)
            for j, u in enumerate(UNITS):
                ax = axs[i, j + 1]
                if not os.path.exists(os.path.join(ROOT, g, RUNS[run][0], u, "obs.csv")):
                    ax.set_visible(False)
                    continue
                (b,), unit_cells = branches(g, run, u, "dpt")
                draw_branch(ax, C, unit_cells, b[1], b[2], week, f"{u.replace('_', ' ')} · {RUN_LABEL[run]}")
                frame(ax, C)
        fig.tight_layout(rect=(0, 0.03, 1, 0.97))
        save(fig, os.path.join(od, f"{g}_dpt_global_umap.png"), f"{g} · DPT on the full UMAP", NOTE)
        # Monocle3: one figure per lineage group and embedding, one panel per branch
        for run in runs:
            for u in UNITS:
                if not os.path.exists(os.path.join(ROOT, g, RUNS[run][0], u, "obs.csv")):
                    continue
                bs, unit_cells = branches(g, run, u, "monocle3")
                if not bs:
                    continue
                rho = {}
                for L, cells, pt in bs:
                    c = C.reindex(cells).dropna(subset=["umap1"]).index
                    rho[L] = stats.spearmanr(pd.Series(pt, index=cells).reindex(c), week.reindex(c)).statistic
                bs = sorted(bs, key=lambda b: -abs(rho[b[0]]))
                n = len(bs) + 1
                ncol = min(NCOL, n)
                nrow = int(np.ceil(n / ncol))
                fig, axs = plt.subplots(nrow, ncol, figsize=(PANEL * ncol, PANEL * nrow + 0.5), squeeze=False)
                axs = axs.ravel()
                draw_reference(axs[0], C)
                frame(axs[0], C)
                for ax, (L, cells, pt) in zip(axs[1:], bs):
                    draw_branch(ax, C, unit_cells, cells, pt, week, f"Monocle3 {L}")
                    frame(ax, C)
                for ax in axs[n:]:
                    ax.set_visible(False)
                fig.tight_layout(rect=(0, 0.03, 1, 0.97))
                src = "from-scratch embedding" if run == "uncorrected" else "Harmony export"
                save(fig, os.path.join(od, f"{g}_monocle3_{u}_{run}_global_umap.png"),
                     f"{g} · {u.replace('_', ' ')} · Monocle3 ({RUN_LABEL[run]}, {src}) · branches by |ρ week|",
                     NOTE)


if __name__ == "__main__":
    main()
