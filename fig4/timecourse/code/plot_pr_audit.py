"""Figures for the photoreceptor trajectory audit (pr_trajectory_audit.py + pr_monocle3.R).

    LR_GROUP=std13 PR_VARIANT=all python plot_pr_audit.py

Writes <GROUP_DIR>/pr_audit/<variant>/figures/:
    overview_<emb>.png        cell type, week, PAGA (Leiden 0.6) and baseline DPT, plus DPT n_branchings=2 groups
    monocle_paths_<emb>.png   every baseline Monocle 3 path (one root, nn15, minimal_branch_len 10, partitions on),
                              cells coloured by pseudotime, the criteria it passes in the title
    audit_summary.png         criteria grid for every baseline path of both methods
    candidates.png            first / last decile make-up and fate markers for paths with a pure endpoint
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# =============================================================================
# CONFIG
# =============================================================================
GROUP = os.environ.get("LR_GROUP", "std13")
VARIANT = os.environ.get("PR_VARIANT", "all")
ROOT = os.environ.get("LR_ROOT", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled")
D = os.path.join(ROOT, GROUP, "pr_audit", VARIANT)
FIG = os.path.join(D, "figures")
EMBEDDINGS = ["harmony", "uncorrected"]
BASE_K = 15
TYPE_COL = {"Photoreceptor_precursors": "#e87ba4", "Cone_photoreceptors": "#4a3aa7", "Rod_photoreceptors": "#1baf7a"}
CMAP = "viridis"
CRIT = ["pass_start", "pass_purity", "pass_batches", "pass_library", "pass_markers", "pass_stability", "fate_stable"]
CRIT_LABEL = ["precursor start", "endpoint ≥80% fate", "≥2 late batches", "no library >50%",
              "fate markers rise", "endpoint cells stable", "fate stable"]
DPI = 150
# =============================================================================


def frame(ax, U):
    ax.set_xticks([]), ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_aspect("equal", adjustable="datalim")


def medoid_path(xy, n=12):
    e = np.linspace(0, len(xy), n + 1).astype(int)
    out = []
    for a, b in zip(e[:-1], e[1:]):
        P = xy[a:b]
        if len(P) > 400:
            P = P[np.random.default_rng(0).choice(len(P), 400, replace=False)]
        Dm = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
        out.append(P[Dm.sum(1).argmin()])
    return np.array(out)


def draw_path(ax, U, cells, pt, title):
    ax.scatter(U.UMAP1, U.UMAP2, s=0.5, c="#dddddd", linewidths=0, rasterized=True)
    S = U.reindex(cells)
    r = pd.Series(pt, index=cells).rank(pct=True).values
    o = np.argsort(r)
    ax.scatter(S.UMAP1.values[o], S.UMAP2.values[o], s=1.5, c=r[o], cmap=CMAP, vmin=0, vmax=1,
               linewidths=0, rasterized=True)
    xy = np.c_[S.UMAP1.values[o], S.UMAP2.values[o]]
    p = medoid_path(xy)
    ax.plot(p[:, 0], p[:, 1], color="white", lw=3, zorder=4)
    ax.plot(p[:, 0], p[:, 1], color="#111", lw=1.2, zorder=5)
    ax.annotate("", xy=p[-1], xytext=p[-2], arrowprops=dict(arrowstyle="-|>", color="#111", lw=1.2), zorder=6)
    ax.scatter([p[0, 0]], [p[0, 1]], s=24, facecolor="white", edgecolor="#111", zorder=6)
    ax.set_title(title, fontsize=7.5, loc="left")
    frame(ax, U)


def overview(emb, obs, P):
    gd = os.path.join(D, "graphs", f"{emb}_nn{BASE_K}")
    U = pd.read_csv(os.path.join(gd, "umap.csv"), index_col=0)
    o = obs.reindex(U.index)
    fig, axs = plt.subplots(1, 5, figsize=(20, 4.4))
    ax = axs[0]
    ax.scatter(U.UMAP1, U.UMAP2, s=0.6, c=o.cell_type.map(TYPE_COL), linewidths=0, rasterized=True)
    for t, c in TYPE_COL.items():
        ax.scatter([], [], c=c, s=20, label=t.replace("_", " "))
    ax.legend(fontsize=6.5, frameon=False, loc="lower left", markerscale=1)
    ax.set_title("cell type", fontsize=9, loc="left"); frame(ax, U)
    ax = axs[1]
    sc_ = ax.scatter(U.UMAP1, U.UMAP2, s=0.6, c=o.week, cmap="plasma", linewidths=0, rasterized=True)
    el = obs.index[obs.root_eligible]
    ax.scatter(U.reindex(el).UMAP1, U.reindex(el).UMAP2, s=3, facecolor="none", edgecolor="#111", lw=0.4)
    plt.colorbar(sc_, ax=ax, fraction=0.04, pad=0.01).set_label("week", fontsize=7)
    ax.set_title("week · circles = eligible root cells", fontsize=9, loc="left"); frame(ax, U)
    # PAGA on Leiden 0.6, drawn at cluster centroids
    ax = axs[2]
    lab = pd.read_csv(os.path.join(gd, "leiden_0.6.csv"), index_col=0).iloc[:, 0].astype(str).reindex(U.index)
    C = pd.read_csv(os.path.join(gd, "paga_0.6.csv"), index_col=0)
    C.index = C.index.astype(str); C.columns = C.columns.astype(str)
    cl = pd.read_csv(os.path.join(gd, "clusters_0.6.csv"), index_col=0)
    cl.index = cl.index.astype(str)
    cen = U.groupby(lab.values).median()
    ax.scatter(U.UMAP1, U.UMAP2, s=0.5, c="#e6e6e6", linewidths=0, rasterized=True)
    for i in C.index:
        for j in C.columns:
            if i < j and C.loc[i, j] >= 0.1:
                ax.plot(*zip(cen.loc[i], cen.loc[j]), color="#333", lw=0.4 + 4 * C.loc[i, j], alpha=0.7, zorder=2)
    fr = cl[[c for c in cl.columns if c.startswith("frac_")]]
    for i in cen.index:
        dom = fr.loc[i].idxmax()[5:]
        ax.scatter(*cen.loc[i], s=20 + cl.loc[i, "n_cells"] / 15, color=TYPE_COL[dom], edgecolor="#111", lw=0.5, zorder=3)
        ax.text(*cen.loc[i], f"{i}\nw{cl.loc[i, 'week_median']:.0f}", fontsize=5.5, ha="center", va="center", zorder=4)
    ax.set_title("PAGA, Leiden 0.6 (edges ≥ 0.1; colour = main type)", fontsize=9, loc="left"); frame(ax, U)
    for ax, nb in zip(axs[3:], [0, 2]):
        run = f"{emb}_nn{BASE_K}_dcs15_br{nb}_rootboth"
        d = pd.read_csv(os.path.join(D, "dpt", f"{run}.csv"), index_col=0, dtype={"dpt_groups": str}).reindex(U.index)
        if nb == 0:
            sc_ = ax.scatter(U.UMAP1, U.UMAP2, s=0.6, c=d["rank"], cmap=CMAP, linewidths=0, rasterized=True)
            pr = P[(P.run == run)].iloc[0] if (P.run == run).any() else None
            ax.set_title(f"DPT, n_dcs 15 · ρ library-median vs week {pr.rho_library_median_vs_week:.2f}"
                         if pr is not None else "DPT", fontsize=9, loc="left")
        else:
            g = d.dpt_groups.astype(str)
            pal = plt.get_cmap("tab10")
            cats = g.value_counts().index.tolist()
            ax.scatter(U.UMAP1, U.UMAP2, s=0.6, c=[pal(cats.index(x) % 10) for x in g], linewidths=0, rasterized=True)
            ax.set_title("DPT n_branchings=2 groups: " + ", ".join(f"{c}:{(g == c).sum()}" for c in cats),
                         fontsize=7.5, loc="left")
        frame(ax, U)
    fig.suptitle(f"{GROUP} · {VARIANT} · photoreceptors, {len(U):,} high-confidence cells · {emb} PCA, {BASE_K} neighbours",
                 x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(FIG, f"overview_{emb}.png"), dpi=DPI, facecolor="white")
    plt.close(fig)


def monocle_paths(emb, P):
    gd = os.path.join(D, "graphs", f"{emb}_nn{BASE_K}")
    U = pd.read_csv(os.path.join(gd, "umap.csv"), index_col=0)
    run = f"{emb}_nn{BASE_K}_partT_len10_rootboth"
    pc_p = os.path.join(D, "monocle3", run, "path_cells.csv")
    if not os.path.exists(pc_p):
        return
    pc = pd.read_csv(pc_p)
    info = json.load(open(os.path.join(D, "monocle3", run, "run.json")))
    rows = P[(P.source == "monocle3") & (P.run == run)].set_index("path")
    paths = [p for p in rows.sort_values(["fate", "end_purity"], ascending=[True, False]).index]
    n = len(paths)
    ncol = min(6, n); nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(3.1 * ncol, 3.3 * nrow + 0.6), squeeze=False)
    for ax, p in zip(axs.ravel(), paths):
        s = pc[pc.path == p]
        r = rows.loc[p]
        flags = "".join("✓" if r[c] is True or r[c] == 1 else "·" for c in CRIT[:6])
        draw_path(ax, U, s.cell.values, s.pseudotime.values,
                  f"{p} · {r.fate} {r.end_purity:.2f} · {int(r.n_cells):,} cells\n"
                  f"batches {int(r.n_late_batches)} · top lib {r.top_end_library_share:.2f} · markers ρ {r.marker_rho:.2f}\n"
                  f"criteria {flags}")
    for ax in axs.ravel()[n:]:
        ax.set_visible(False)
    fig.suptitle(f"{GROUP} · {VARIANT} · Monocle 3 on the {emb} UMAP (supplied: {info['umap_supplied_used']}), "
                 f"partitions on, minimal branch 10 · root node {info['root_nodes']} · {info['n_unrooted']} cells unrooted",
                 x=0.01, ha="left", fontsize=10, fontweight="bold")
    fig.text(0.01, 0.005, "criteria, in order: " + " · ".join(CRIT_LABEL[:6]) + "   (✓ pass, · fail)",
             fontsize=7, color="#555")
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    fig.savefig(os.path.join(FIG, f"monocle_paths_{emb}.png"), dpi=DPI, facecolor="white")
    plt.close(fig)


def audit_summary(P):
    B = P[P.baseline].copy()
    B["label"] = B.source + " · " + B.run.str.replace("_partT_len10_rootboth", "").str.replace("_dcs15", "") \
        .str.replace("_rootboth", "") + " · " + B.path + " · " + B.fate + f" " + B.end_purity.round(2).astype(str)
    B = B.sort_values(["source", "embedding", "fate", "end_purity"], ascending=[True, True, True, False])
    M = B[CRIT].astype(float).to_numpy()
    fig, ax = plt.subplots(figsize=(8.5, 0.22 * len(B) + 1.6))
    ax.imshow(np.nan_to_num(M, nan=0.5), cmap=matplotlib.colors.ListedColormap(["#f3c9c7", "#e8e8e8", "#bfe3cf"]),
              vmin=0, vmax=1, aspect="auto")
    ax.set_yticks(range(len(B))); ax.set_yticklabels(B.label, fontsize=6)
    ax.set_xticks(range(len(CRIT))); ax.set_xticklabels(CRIT_LABEL, fontsize=7, rotation=30, ha="right")
    for i in range(len(B)):
        for j in range(len(CRIT)):
            v = M[i, j]
            ax.text(j, i, "–" if np.isnan(v) else ("✓" if v else "✗"), ha="center", va="center", fontsize=6.5)
    ax.set_title(f"{GROUP} · {VARIANT} · baseline paths against the inclusion criteria "
                 f"({int(B.include.sum())} pass all six pre-registered)", fontsize=9, loc="left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "audit_summary.png"), dpi=DPI, facecolor="white")
    plt.close(fig)


def candidates(P):
    dec = pd.read_csv(os.path.join(D, "audit", "deciles.csv"))
    mk = pd.read_csv(os.path.join(D, "audit", "markers.csv"))
    C = P[P.baseline & P.pass_purity & P.pass_start].sort_values(["source", "embedding", "fate"])
    if not len(C):
        return
    fig, axs = plt.subplots(len(C), 3, figsize=(13, 2.2 * len(C) + 0.6), squeeze=False)
    for (_, r), row in zip(C.iterrows(), axs):
        for ax, var in zip(row[:2], ["cell_type", "week"]):
            d = dec[(dec.run == r.run) & (dec.path == r.path) & (dec.variable == var)]
            tab = d.pivot_table(index="decile", columns="value", values="share", fill_value=0).reindex(["first", "last"])
            cols = sorted(tab.columns, key=lambda x: float(x) if var == "week" else str(x))
            left = np.zeros(2)
            cm = plt.get_cmap("plasma")
            for i, c in enumerate(cols):
                col = TYPE_COL.get(c, cm(i / max(len(cols) - 1, 1)))
                ax.barh([1, 0], tab[c].values, left=left, color=col, edgecolor="white", lw=0.5,
                        label=str(c).replace("_photoreceptors", "").replace("Photoreceptor_", "") if var == "cell_type" else f"w{float(c):.0f}")
                left += tab[c].values
            ax.set_yticks([1, 0]); ax.set_yticklabels(["first 10%", "last 10%"], fontsize=7)
            ax.set_xlim(0, 1); ax.tick_params(labelsize=6)
            ax.legend(fontsize=5.5, ncol=4 if var == "week" else 3, frameon=False, loc="upper center",
                      bbox_to_anchor=(0.5, -0.18))
        row[0].set_title(f"{r.source} · {r.run} · {r.path} · {r.fate} {r.end_purity:.2f}", fontsize=7.5, loc="left")
        ax = row[2]
        m = mk[(mk.run == r.run) & (mk.path == r.path)]
        for g, gr in m.groupby("gene"):
            ax.plot([0, 1], [gr["first"].iloc[0], gr["last"].iloc[0]], marker="o", ms=3,
                    color="#1baf7a" if g in ("NRL", "NR2E3", "GNAT1", "RHO", "PDE6A", "CNGB1") else "#4a3aa7",
                    lw=1.6 if g in ("NRL", "NR2E3", "GNAT1", "RHO", "ARR3", "GNAT2", "PDE6H") else 0.6)
            ax.text(1.03, gr["last"].iloc[0], g, fontsize=5.5, va="center")
        ax.set_xticks([0, 1]); ax.set_xticklabels(["first 10%", "last 10%"], fontsize=7)
        ax.set_xlim(-0.1, 1.35); ax.tick_params(labelsize=6)
        ax.set_title("fate markers (mean log-norm.; green rod, purple cone; thick = core)", fontsize=7, loc="left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "candidates.png"), dpi=DPI, facecolor="white")
    plt.close(fig)


def main():
    os.makedirs(FIG, exist_ok=True)
    obs = pd.read_csv(os.path.join(D, "cells.csv"), index_col=0)
    P = pd.read_csv(os.path.join(D, "audit", "paths.csv"))
    for emb in EMBEDDINGS:
        overview(emb, obs, P)
        monocle_paths(emb, P)
    audit_summary(P)
    candidates(P)
    print("->", FIG)


if __name__ == "__main__":
    main()
