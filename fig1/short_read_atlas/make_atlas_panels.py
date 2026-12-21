#!/usr/bin/env python3
"""Atlas figure panels for the short-read FLIGHT-seq paper, as editable PDFs.

Panels, each written as its own PDF and also collected into one multi-page file:

    umap_week_<integrated|uncorrected>.pdf
    umap_celltype_<integrated|uncorrected>.pdf
    umap_batch_<integrated|uncorrected>.pdf
    composition_by_week.pdf
    composition_by_stage.pdf
    atlas_panels.pdf                        all of the above, one page each

"Integrated" is the Harmony embedding, "uncorrected" the plain one.

ILLUSTRATOR
    Text is written as real text, not outlines (pdf.fonttype = 42), so every
    label, tick and legend entry stays editable, and the axes, bars, legend
    swatches and frames are vector objects you can select individually.

    The scatter points are the exception: 246,309 of them as vector paths makes
    a file Illustrator opens in minutes and edits in seconds-per-click, so each
    UMAP's point cloud is a single embedded image at RASTER_DPI, with
    everything around it vector. This is the usual arrangement for a figure of
    this size. Set RASTERISE_POINTS = False for all-vector if you need to
    recolour individual cells - expect a very large, very slow file.

LABELS
    Recomputed from the joint tables with the same two functions the explorer
    uses, so the figure cannot drift from the page: the per-cell photoreceptor
    precursor rescue, then the RGC marker review. Switch either off in CONFIG
    to show the raw panel-score labels instead.

    cd data/BD_SR_analysis && python make_atlas_panels.py
    python make_atlas_panels.py --dataset ds3000   # the downsampled run
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import sys
import argparse

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages              # noqa: E402
from matplotlib.lines import Line2D                               # noqa: E402
from matplotlib.patches import Patch                              # noqa: E402

import refine_explorer_labels as R                                # noqa: E402

# ---------------------------------------------------------------- CONFIG ----
CONFIG = {
    "joint_dirs": {
        "raw":    f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/raw/comparison/joint",
        "ds3000": f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/ds3000/comparison/joint",
    },
    "dataset": "raw",
    "out_dir": f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/figures/atlas_panels",

    # recompute the final labels rather than trust a copy
    "apply_photoreceptor_percell": True,
    "apply_rgc_review": True,

    # ---- embeddings: (key, x column, y column, title suffix)
    "embeddings": [
        ("integrated",  "umap_harmony_1", "umap_harmony_2", "Harmony integrated"),
        ("uncorrected", "umap_1",         "umap_2",         "not integrated"),
    ],

    # ---- developmental stages, in order
    "stages": [
        ("Early",        "w20-21", lambda w: w <= 21),
        ("Intermediate", "w26-32", lambda w: 26 <= w <= 32),
        ("Adult",        "w38",    lambda w: w >= 38),
    ],

    # ---- week colours. turbo runs dark blue -> cyan -> green -> yellow ->
    # orange -> red, which is the look of the draft panel but stays saturated
    # the whole way: Spectral and RdYlBu go through a near-white yellow in the
    # middle, and those weeks disappear against the page. "viridis" is the
    # colour-vision-safe swap and changes nothing else.
    "week_cmap": "turbo",
    # batch colours: a qualitative set, assigned in first-appearance order
    "batch_cmap": "tab20",

    # ---- figure geometry, in inches. Single-column panels at this size drop
    # straight into a multi-panel figure without rescaling the text.
    "umap_size": (5.2, 4.4),
    "bar_size_week": (7.4, 4.2),
    "bar_size_stage": (3.6, 4.2),
    "point_size": 0.9,
    "point_alpha": 0.85,
    "rasterise_points": True,
    "raster_dpi": 600,
    "font_size": 7.0,
    "legend_font_size": 6.2,
    "legend_marker": 4.0,

    # bars
    "bar_normalise": True,          # proportion; False for raw counts
    "bar_show_n": True,             # cell count above each bar
    # types to leave out of the bars entirely (they stay on the UMAPs)
    "bar_drop_types": [],
    # horizontal stage bars, for a main figure that reads left to right
    "bar_size_stage_h": (5.6, 2.6),

    # ---- marker dot plot
    # Colour is the mean expression within the type, scaled per gene so one
    # abundant type cannot flatten the rest of the column.
    "dotplot_top_n": 3,             # genes kept per cell type
    "dotplot_size": (7.8, 3.2),
    "dotplot_max_dot": 78.0,
    "dotplot_cmap": "Reds",
    # Unresolved and Unknown have no marker identity of their own. Keeping them
    # shows honestly that they are flat; dropping them makes a cleaner main
    # figure. They are also excluded from the gene selection when dropped,
    # which is right - they are not competing cell types.
    "dotplot_tail_types": [],
    "dotplot_drop_types": ["Unresolved", "Unknown"],

    # Dot area, and how hard the contrast is pushed:
    #   "pct"        share of the type's cells expressing the gene (plain)
    #   "pct_scaled" that share against the gene's highest share in any type
    #   "enrichment" log2 of the share over the whole-dataset share, capped
    # gamma is applied to the normalised value, so 2.0 squares it: 97% stays
    # near full size while 50% drops to a quarter and 25% to a sixteenth. That
    # is what makes the on-diagonal blocks read at a glance.
    #
    # "pct" with a gamma is the default on purpose. The other two rescale per
    # gene or against the dataset mean, which hands the largest dots to the
    # rarest types: Microglia is 23 cells here, so AIF1 at 26% of them is 745x
    # the dataset rate off six cells, and raw enrichment would make that the
    # most prominent dot in the figure. Gamma on the plain fraction exaggerates
    # the contrast without inventing a signal.
    "dot_metric": "pct",
    "dot_gamma": 2.0,
    "enrichment_cap": 20.0,         # "enrichment" only

    # Which per-cell marker layer to read. marker_expression.npz holds the 80
    # genes the panels score on - the same genes that defined the labels, so
    # that plot is confirmatory rather than independent. holdout_expression.npz,
    # written by extract_holdout_markers.py, holds canonical markers that no
    # panel uses, and is the independent check.
    "marker_npz": "marker_expression.npz",
    "dotplot_name": "marker_dotplot",
}
# -----------------------------------------------------------------------------


def style(cfg):
    plt.rcParams.update({
        "pdf.fonttype": 42,          # TrueType: editable text in Illustrator
        "ps.fonttype": 42,
        "pdf.compression": 6,
        "svg.fonttype": "none",
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": cfg["font_size"],
        "axes.linewidth": 0.6,
        "axes.labelsize": cfg["font_size"],
        "axes.titlesize": cfg["font_size"] + 0.5,
        "xtick.labelsize": cfg["font_size"] - 0.5,
        "ytick.labelsize": cfg["font_size"] - 0.5,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "legend.frameon": False,
    })


def load(cfg):
    """Cells with their final labels, week and batch, from the joint tables."""
    from bd_retorg.config import EXCLUDE_SAMPLES, RELEASE_SAMPLES
    jd = cfg["joint_dirs"][cfg["dataset"]]
    emb = pd.read_csv(os.path.join(jd, "joint_embedding.csv.gz"), index_col=0,
                      low_memory=False)
    emb = emb.loc[emb["sample"].isin(RELEASE_SAMPLES.difference(EXCLUDE_SAMPLES))]
    sc = pd.read_csv(os.path.join(jd, "cell_type_scores.csv.gz"), index_col=0,
                     low_memory=False).reindex(emb.index)

    keep = ["sample", "predicted_cell_type", "age_week_nominal", "organoid_batch"]
    keep += [c for _, x, y, _ in cfg["embeddings"] for c in (x, y)]
    cells = emb[[c for c in keep if c in emb.columns]].copy()
    cells["predicted_cell_type"] = cells["predicted_cell_type"].astype(str)
    if "max_score" in emb.columns:
        cells["max_score"] = emb["max_score"].astype(float)
    else:
        cells["max_score"] = sc[[c for c in sc.columns
                                 if c.startswith("score_")]].max(axis=1)
    for c in sc.columns:
        if c.startswith("score_") or c.startswith("det_"):
            cells[c] = sc[c]

    rcfg = dict(R.CONFIG)
    before = cells["predicted_cell_type"].value_counts()
    if cfg["apply_photoreceptor_percell"]:
        new, ms, summ, _ = R.refine_photoreceptors_percell(cells, rcfg)
        cells["predicted_cell_type"] = new.values
        cells["max_score"] = ms.values
        print("  photoreceptor step:",
              ", ".join(f"{k.split(' ')[0]} {int(v):,}"
                        for k, v in summ["n_cells"].items()))
    if cfg["apply_rgc_review"]:
        new, summ, _, missing = R.review_rgc_calls(cells, rcfg)
        cells["predicted_cell_type"] = new.values
        print(f"  RGC review: {int(summ['n_cells'].loc['reviewed']):,} reviewed, "
              f"{int(summ['n_cells'].iloc[1]):,} kept"
              + (f"; panel genes absent: {missing}" if missing else ""))
    after = cells["predicted_cell_type"].value_counts()
    print(f"  {len(cells):,} cells, {cells['sample'].nunique()} samples, "
          f"{after.size} types (was {before.size})")
    return cells


def week_colours(cells, cfg):
    wk = sorted(pd.to_numeric(cells["age_week_nominal"], errors="coerce")
                .dropna().unique())
    cm = plt.get_cmap(cfg["week_cmap"])
    pos = np.linspace(0, 1, len(wk)) if len(wk) > 1 else np.array([0.5])
    return {w: matplotlib.colors.to_hex(cm(p)) for w, p in zip(wk, pos)}, wk


def batch_colours(cells, cfg):
    bs = [b for b in cells["organoid_batch"].astype(str).unique()]
    bs = sorted(bs, key=lambda b: (not b.startswith("LU-"), b))
    cm = plt.get_cmap(cfg["batch_cmap"])
    return {b: matplotlib.colors.to_hex(cm(i % cm.N)) for i, b in enumerate(bs)}, bs


def celltype_colours(cells):
    present = [t for t in R.CONFIG["ct_order"]
               if t in set(cells["predicted_cell_type"])]
    extra = sorted(set(cells["predicted_cell_type"]) - set(present))
    present += extra
    cmap = {t: (R.CONFIG["ct_light"][R.CONFIG["ct_order"].index(t)]
                if t in R.CONFIG["ct_order"] else R.CONFIG["fallback_light"])
            for t in present}
    return cmap, present


def pretty(t):
    return str(t).replace("_", " ")


def axis_indicator(ax, cfg, frac=0.16):
    """A small UMAP1/UMAP2 corner marker instead of a full set of axes.

    Empty axis spines around a UMAP carry no information - the units are
    arbitrary - and they eat panel space. Two short arrows in the corner say
    the same thing and leave the cloud the full frame.
    """
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    dx, dy = (x1 - x0) * frac, (y1 - y0) * frac
    pad_x, pad_y = (x1 - x0) * 0.02, (y1 - y0) * 0.02
    bx, by = x0 + pad_x, y0 + pad_y
    kw = dict(arrowprops=dict(arrowstyle="-|>", linewidth=0.7,
                              color="#444444", mutation_scale=5),
              annotation_clip=False)
    ax.annotate("", xy=(bx + dx, by), xytext=(bx, by), **kw)
    ax.annotate("", xy=(bx, by + dy), xytext=(bx, by), **kw)
    fs = cfg["font_size"] - 1.2
    ax.text(bx + dx / 2, by - pad_y * 1.6, "UMAP 1", ha="center", va="top",
            fontsize=fs, color="#444444")
    ax.text(bx - pad_x * 1.4, by + dy / 2, "UMAP 2", ha="right", va="center",
            rotation=90, fontsize=fs, color="#444444")
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)


def umap_panel(cells, xcol, ycol, key, colours, levels, title, cfg,
               legend_title=None, ncol=1):
    """One UMAP, points rasterised, everything else vector."""
    fig, ax = plt.subplots(figsize=cfg["umap_size"])
    vals = cells[key].astype(str) if key != "age_week_nominal" else \
        pd.to_numeric(cells[key], errors="coerce")
    # draw in a shuffled order so no group sits on top of the others
    o = np.random.default_rng(0).permutation(len(cells))
    cols = np.array([colours.get(v, "#cccccc") for v in vals.to_numpy()[o]])
    ax.scatter(cells[xcol].to_numpy()[o], cells[ycol].to_numpy()[o],
               s=cfg["point_size"], c=cols, linewidths=0,
               alpha=cfg["point_alpha"],
               rasterized=cfg["rasterise_points"])
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title(title, loc="left")
    axis_indicator(ax, cfg)

    handles = [Line2D([], [], marker="o", linestyle="none",
                      markersize=cfg["legend_marker"],
                      markerfacecolor=colours[v], markeredgecolor="none",
                      label=(f"w{v:g}" if key == "age_week_nominal" else pretty(v)))
               for v in levels]
    leg = ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5),
                    fontsize=cfg["legend_font_size"], ncol=ncol,
                    handletextpad=0.4, borderaxespad=0.0, labelspacing=0.35,
                    title=legend_title)
    if leg.get_title().get_text():
        leg.get_title().set_fontsize(cfg["legend_font_size"])
    fig.tight_layout()
    return fig


def stacked_bars(frame, groups, types, cmap, cfg, size, xlabel, title):
    """Stacked composition bars; every rectangle is its own vector object."""
    fig, ax = plt.subplots(figsize=size)
    counts = np.array([[int(((frame["group"] == g) &
                             (frame["predicted_cell_type"] == t)).sum())
                        for t in types] for g in groups], dtype=float)
    n = counts.sum(axis=1)
    vals = np.divide(counts, np.maximum(n, 1)[:, None]) if cfg["bar_normalise"] \
        else counts
    x = np.arange(len(groups))
    bottom = np.zeros(len(groups))
    for j, t in enumerate(types):
        ax.bar(x, vals[:, j], bottom=bottom, width=0.76, color=cmap[t],
               edgecolor="none", label=pretty(t), linewidth=0)
        bottom += vals[:, j]
    ax.set_xticks(x)
    ax.set_xticklabels(groups, rotation=0)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("fraction of cells" if cfg["bar_normalise"] else "cells")
    if cfg["bar_normalise"]:
        ax.set_ylim(0, 1); ax.set_yticks([0, .25, .5, .75, 1])
    ax.set_xlim(-0.6, len(groups) - 0.4)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if cfg["bar_show_n"]:
        top = 1.0 if cfg["bar_normalise"] else n.max()
        for xi, ni in zip(x, n):
            ax.text(xi, top * 1.015, f"{int(ni):,}", ha="center", va="bottom",
                    fontsize=cfg["font_size"] - 1.6, color="#444444")
    ax.set_title(title, loc="left", pad=12 if cfg["bar_show_n"] else 6)
    handles = [Patch(facecolor=cmap[t], edgecolor="none", label=pretty(t))
               for t in types]
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5),
              fontsize=cfg["legend_font_size"], handlelength=1.1,
              handletextpad=0.4, borderaxespad=0.0, labelspacing=0.35)
    fig.tight_layout()
    return fig


def stacked_bars_h(frame, groups, types, cmap, cfg, size, ylabel, title):
    """The same composition, bars running left to right.

    Written separately rather than as a flag on stacked_bars because the two
    differ in more than the axis: the group labels want two lines and no
    rotation here, the n sits at the end of the bar rather than above it, and
    the legend goes underneath so the panel stays short.
    """
    fig, ax = plt.subplots(figsize=size)
    counts = np.array([[int(((frame["group"] == g) &
                             (frame["predicted_cell_type"] == t)).sum())
                        for t in types] for g in groups], dtype=float)
    n = counts.sum(axis=1)
    vals = np.divide(counts, np.maximum(n, 1)[:, None]) if cfg["bar_normalise"] \
        else counts
    # first group at the top, which is how the stages read in the text
    y = np.arange(len(groups))[::-1]
    left = np.zeros(len(groups))
    for j, t in enumerate(types):
        ax.barh(y, vals[:, j], left=left, height=0.68, color=cmap[t],
                edgecolor="none", label=pretty(t), linewidth=0)
        left += vals[:, j]
    ax.set_yticks(y)
    ax.set_yticklabels([g.replace("\n", " ") for g in groups])
    ax.set_ylabel(ylabel)
    ax.set_xlabel("fraction of cells" if cfg["bar_normalise"] else "cells")
    if cfg["bar_normalise"]:
        ax.set_xlim(0, 1); ax.set_xticks([0, .25, .5, .75, 1])
    ax.set_ylim(-0.6, len(groups) - 0.4)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if cfg["bar_show_n"]:
        right = 1.0 if cfg["bar_normalise"] else n.max()
        for yi, ni in zip(y, n):
            ax.text(right * 1.012, yi, f"{int(ni):,}", ha="left", va="center",
                    fontsize=cfg["font_size"] - 1.6, color="#444444")
    ax.set_title(title, loc="left")
    handles = [Patch(facecolor=cmap[t], edgecolor="none", label=pretty(t))
               for t in types]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.46),
              ncol=4, fontsize=cfg["legend_font_size"], handlelength=1.1,
              handletextpad=0.4, borderaxespad=0.0, columnspacing=1.1,
              labelspacing=0.35)
    fig.tight_layout()
    return fig


def dot_sizes(pct, pct_overall, cfg):
    """Dot areas in [0, 1], the legend's reference values, and its title.

    Separated from the plotting so the three metrics can be compared without
    touching the figure code, and so the legend always describes the metric
    that was actually drawn rather than a hard-coded "cells expressing".
    """
    metric, g = cfg["dot_metric"], float(cfg["dot_gamma"])
    if metric == "pct":
        norm = pct / 100.0
        refs = [0.25, 0.5, 0.75, 1.0]
        labels = [f"{int(r * 100)}%" for r in refs]
        title = "cells expressing"
    elif metric == "pct_scaled":
        norm = pct / np.maximum(pct.max(0, keepdims=True), 1e-9)
        refs = [0.25, 0.5, 0.75, 1.0]
        labels = [f"{int(r * 100)}%" for r in refs]
        title = "detection,\nshare of the\ngene's maximum"
    elif metric == "enrichment":
        cap = float(cfg["enrichment_cap"])
        enr = pct / np.maximum(pct_overall[None, :], 0.01)
        norm = np.log2(1.0 + np.minimum(enr, cap)) / np.log2(1.0 + cap)
        refs_x = [1.0, 2.0, 5.0, cap]
        refs = [np.log2(1 + r) / np.log2(1 + cap) for r in refs_x]
        labels = [f"{r:g}x" + ("+" if r == cap else "") for r in refs_x]
        title = "detection vs\nthe dataset rate"
    else:
        raise ValueError(f"unknown dot_metric {metric!r}")

    norm = np.clip(norm, 0.0, 1.0) ** g
    return norm, list(zip([r ** g for r in refs], labels)), title


def marker_dotplot(cells, joint_dir, types, cfg):
    """Canonical markers by cell type: dot area = % expressing, colour = mean.

    Reads marker_expression.npz, the per-cell log-normalised layer the joint
    step already stores for the explorer's marker views, so this needs no pass
    over the count matrices.

    Genes are chosen by specificity, not by hand. The score is

        (scaled mean in its own type - highest scaled mean in any other type)
        x (share of its own type expressing it)

    where "scaled" is per gene against its own maximum across types. Scaling
    first is what makes this work: on raw means the score rewards whichever
    gene is simply abundant, which picks VIM and CLU for Muller glia over
    RLBP1 and GLUL. The second factor then rules out a gene that is exclusive
    only because it is barely detected anywhere. The top `dotplot_top_n` per
    type survive. A gene two panels share (PAX6, OTX2, VSX2) is credited to
    whichever type it separates best and appears once.
    """
    path = os.path.join(joint_dir, cfg["marker_npz"])
    if not os.path.exists(path):
        print(f"  ! {path} not found; skipping the dot plot"
              + ("  (run extract_holdout_markers.py first)"
                 if "holdout" in cfg["marker_npz"] else ""))
        return None, None
    z = np.load(path, allow_pickle=False)
    genes = [str(g) for g in z["genes"]]
    src_cells = [str(c) for c in z["cells"]]
    if src_cells != list(cells.index.astype(str)):
        pos = pd.Index(src_cells).get_indexer(cells.index.astype(str))
        if (pos < 0).any():
            print("  ! marker matrix does not cover these cells; skipping")
            return None, None
        expr = np.asarray(z["expr"], dtype=np.float32)[pos]
    else:
        expr = np.asarray(z["expr"], dtype=np.float32)
    panels = {str(n): [g for g in str(gs).split(";") if g]
              for n, gs in zip(z["panel_names"], z["panel_genes"])}

    shown = [t for t in types if t not in cfg["dotplot_drop_types"]]
    tail = [t for t in cfg["dotplot_tail_types"] if t in shown]
    shown = [t for t in shown if t not in tail] + tail

    lab = cells["predicted_cell_type"].to_numpy()
    pct_overall = (expr > 0).mean(0) * 100       # for the enrichment metric
    mean = np.zeros((len(shown), len(genes)))
    pct = np.zeros((len(shown), len(genes)))
    for i, t in enumerate(shown):
        m = lab == t
        if not m.any():
            continue
        sub = expr[m]
        mean[i] = sub.mean(0)
        pct[i] = (sub > 0).mean(0) * 100

    # a type with no panel of its own borrows the type it came from, so its
    # genes are still eligible; RGC-like is the one that matters here
    owner = {}
    for t, gs in panels.items():
        for g in gs:
            owner.setdefault(g, []).append(t)
    alias = {"RGC_like_provisional": "Retinal_ganglion_cells"}
    row = {t: i for i, t in enumerate(shown)}

    scaled_all = mean / np.maximum(mean.max(0, keepdims=True), 1e-9)
    chosen, used = [], set()
    for t in shown:
        src = alias.get(t, t)
        if src not in panels or t not in row:
            continue
        cand = []
        for g in panels[src]:
            if g in used or g not in genes:
                continue
            j = genes.index(g)
            own = scaled_all[row[t], j]
            other = max((scaled_all[row[o], j] for o in shown
                         if o != t and o in row), default=0.0)
            cand.append(((own - other) * (pct[row[t], j] / 100.0), own, g))
        cand.sort(reverse=True)
        for _, own, g in cand[:cfg["dotplot_top_n"]]:
            chosen.append((t, g)); used.add(g)

    gorder = [g for _, g in chosen]
    gi = [genes.index(g) for g in gorder]
    M, P = mean[:, gi], pct[:, gi]
    # scale each gene to its own maximum across types, so the colour says
    # "where is this gene highest", not "which gene is abundant"
    S = M / np.maximum(M.max(0, keepdims=True), 1e-9)

    fig, ax = plt.subplots(figsize=cfg["dotplot_size"])
    X, Y = np.meshgrid(np.arange(len(gorder)), np.arange(len(shown)))
    norm, legend_vals, legend_label = dot_sizes(P, pct_overall[gi], cfg)
    sizes = norm * cfg["dotplot_max_dot"]
    sc = ax.scatter(X.ravel(), Y.ravel(), s=sizes.ravel(), c=S.ravel(),
                    cmap=cfg["dotplot_cmap"], vmin=0, vmax=1,
                    linewidths=0.25, edgecolors="#555555")
    ax.set_xticks(np.arange(len(gorder)))
    ax.set_xticklabels(gorder, rotation=90, style="italic")
    ax.set_yticks(np.arange(len(shown)))
    ax.set_yticklabels([pretty(t) for t in shown])
    ax.set_xlim(-0.7, len(gorder) - 0.3); ax.set_ylim(-0.7, len(shown) - 0.3)
    ax.invert_yaxis()
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.grid(True, linewidth=0.25, color="#dddddd", zorder=0)
    ax.set_axisbelow(True)
    # a thin rule under each type's own genes, so the block structure is read
    # as an assignment rather than inferred from the diagonal
    start = 0
    for t in shown:
        k = sum(1 for tt, _ in chosen if tt == t)
        if k:
            ax.plot([start - 0.35, start + k - 0.65],
                    [len(shown) - 0.45] * 2, linewidth=1.4,
                    color="#888888", clip_on=False, solid_capstyle="butt")
            start += k
    cb = fig.colorbar(sc, ax=ax, pad=0.015, fraction=0.022)
    cb.set_label("mean expression\n(scaled per gene)", fontsize=cfg["legend_font_size"])
    cb.ax.tick_params(labelsize=cfg["legend_font_size"] - 0.5, length=2)
    cb.outline.set_linewidth(0.4)
    handles = [Line2D([], [], marker="o", linestyle="none", markeredgewidth=0.25,
                      markeredgecolor="#555555", markerfacecolor="#cccccc",
                      markersize=np.sqrt(v * cfg["dotplot_max_dot"]),
                      label=lab_) for v, lab_ in legend_vals]
    ax.legend(handles=handles, title=legend_label, loc="upper left",
              bbox_to_anchor=(1.16, 1.0), fontsize=cfg["legend_font_size"],
              title_fontsize=cfg["legend_font_size"], labelspacing=0.75,
              handletextpad=0.6, borderaxespad=0.0)
    fig.tight_layout()

    table = pd.DataFrame(M, index=shown, columns=gorder)
    table_pct = pd.DataFrame(P, index=shown, columns=gorder)
    return fig, (table, table_pct, chosen)


def stage_of(week, cfg):
    if pd.isna(week):
        return None
    for name, lab, test in cfg["stages"]:
        if test(float(week)):
            return f"{name}\n{lab}"
    return None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dataset", default=None, choices=["raw", "ds3000"])
    p.add_argument("--out-dir", default=None)
    p.add_argument("--joint-dir", default=None,
                   help="read the joint tables from here instead of the "
                        "configured directory for --dataset")
    p.add_argument("--vector-points", action="store_true",
                   help="no rasterisation - all-vector, very large and slow")
    p.add_argument("--markers", default=None, choices=["panel", "holdout"],
                   help="panel: the 80 scoring genes (default). holdout: the "
                        "canonical markers no panel uses, from "
                        "extract_holdout_markers.py")
    p.add_argument("--dot-metric", default=None,
                   choices=["pct", "pct_scaled", "enrichment"])
    p.add_argument("--dot-gamma", type=float, default=None)
    p.add_argument("--only-dotplot", action="store_true",
                   help="skip the UMAPs and bars")
    p.add_argument("--counts", action="store_true",
                   help="bars as cell counts rather than proportions")
    a = p.parse_args()
    cfg = dict(CONFIG)
    if a.dataset:
        cfg["dataset"] = a.dataset
    if a.out_dir:
        cfg["out_dir"] = a.out_dir
    if a.joint_dir:
        cfg["joint_dirs"] = dict(cfg["joint_dirs"], **{cfg["dataset"]: a.joint_dir})
    if a.vector_points:
        cfg["rasterise_points"] = False
    if a.counts:
        cfg["bar_normalise"] = False
    if a.dot_metric:
        cfg["dot_metric"] = a.dot_metric
    if a.dot_gamma is not None:
        cfg["dot_gamma"] = a.dot_gamma
    if a.markers == "holdout":
        cfg["marker_npz"] = "holdout_expression.npz"
        cfg["dotplot_name"] = "marker_dotplot_holdout"
        # the held-out panel is the independent check, so it shows every type
        cfg["dotplot_drop_types"] = []

    style(cfg)
    os.makedirs(cfg["out_dir"], exist_ok=True)
    print(f"dataset: {cfg['dataset']}")
    cells = load(cfg)

    wcol, weeks = week_colours(cells, cfg)
    bcol, batches = batch_colours(cells, cfg)
    ccol, types = celltype_colours(cells)
    print(f"  {len(weeks)} weeks, {len(batches)} batches, {len(types)} cell types")

    figs = []
    for key, xcol, ycol, suffix in ([] if a.only_dotplot
                                      else cfg["embeddings"]):
        figs.append((f"umap_week_{key}",
                     umap_panel(cells, xcol, ycol, "age_week_nominal", wcol,
                                weeks, f"Week of development — {suffix}", cfg,
                                legend_title="week")))
        figs.append((f"umap_celltype_{key}",
                     umap_panel(cells, xcol, ycol, "predicted_cell_type", ccol,
                                types, f"Cell type — {suffix}", cfg)))
        figs.append((f"umap_batch_{key}",
                     umap_panel(cells, xcol, ycol, "organoid_batch", bcol,
                                batches, f"Organoid batch — {suffix}", cfg,
                                legend_title="batch")))

    bar_types = [t for t in types if t not in cfg["bar_drop_types"]]
    wk = pd.to_numeric(cells["age_week_nominal"], errors="coerce")

    fw = cells.assign(group=wk.map(lambda w: f"w{w:g}" if pd.notna(w) else None))
    fw = fw[fw["group"].notna()]
    fs = cells.assign(group=wk.map(lambda w: stage_of(w, cfg)))
    fs = fs[fs["group"].notna()]
    stage_order = [f"{n}\n{l}" for n, l, _ in cfg["stages"]
                   if f"{n}\n{l}" in set(fs["group"])]
    if not a.only_dotplot:
        figs.append(("composition_by_week",
                     stacked_bars(fw, [f"w{w:g}" for w in weeks], bar_types, ccol,
                                  cfg, cfg["bar_size_week"], "week of development",
                                  "Cell type composition per week")))
        figs.append(("composition_by_stage",
                     stacked_bars(fs, stage_order, bar_types, ccol, cfg,
                                  cfg["bar_size_stage"], "stage",
                                  "Cell type composition per stage")))
        figs.append(("composition_by_stage_horizontal",
                     stacked_bars_h(fs, stage_order, bar_types, ccol, cfg,
                                    cfg["bar_size_stage_h"], "",
                                    "Cell type composition per stage")))

    jd = cfg["joint_dirs"][cfg["dataset"]]
    dot, dot_tables = marker_dotplot(cells, jd, types, cfg)
    if dot is not None:
        figs.append((cfg["dotplot_name"], dot))

    for name, fig in figs:
        dst = os.path.join(cfg["out_dir"], f"{name}.pdf")
        fig.savefig(dst, dpi=cfg["raster_dpi"], bbox_inches="tight",
                    transparent=False)
        print(f"  wrote {dst}")
    combined = os.path.join(cfg["out_dir"], "atlas_panels.pdf")
    with PdfPages(combined) as pdf:
        for _, fig in figs:
            pdf.savefig(fig, dpi=cfg["raster_dpi"], bbox_inches="tight")
    print(f"  wrote {combined}  ({len(figs)} pages)")

    # the numbers behind the bars, for the legend and the methods
    for tag, frame, order in (("week", fw, [f"w{w:g}" for w in weeks]),
                              ("stage", fs, stage_order)):
        tab = (frame.groupby("group")["predicted_cell_type"].value_counts()
               .unstack(fill_value=0).reindex(order)[bar_types])
        tab.to_csv(os.path.join(cfg["out_dir"], f"composition_by_{tag}.csv"))
        pct = tab.div(tab.sum(axis=1), axis=0) * 100
        pct.round(2).to_csv(os.path.join(cfg["out_dir"],
                                         f"composition_by_{tag}_percent.csv"))
    if dot_tables is not None:
        tab, tab_pct, chosen = dot_tables
        base = cfg["dotplot_name"]
        tab.round(4).to_csv(os.path.join(cfg["out_dir"], f"{base}_mean.csv"))
        tab_pct.round(2).to_csv(os.path.join(cfg["out_dir"], f"{base}_pct.csv"))
        pd.DataFrame(chosen, columns=["cell_type", "gene"]).to_csv(
            os.path.join(cfg["out_dir"], f"{base}_genes.csv"), index=False)
    print(f"  wrote the composition tables beside them")
    for _, fig in figs:
        plt.close(fig)


if __name__ == "__main__":
    main()
