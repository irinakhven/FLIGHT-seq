"""Gene and selected-chain UMAPs, structure tracks, and filtered usage bars."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .build import CATALOGUE
from .markers import cohort_mask, display_name, resolve_isoforms
from .palettes import CELL_COLORS, CELL_NAMES, ISOFORM_CLUSTER_COLORS, category_swatches
from .structures import draw_tracks, read_exons


def _plot_expression(ax, xy, value, title, cmap):
    keep = value > 0
    ax.scatter(*xy[~keep].T, s=2, color="#dedede", linewidths=0)
    finite = value[keep]
    dots = ax.scatter(*xy[keep].T, s=3, c=finite, cmap=cmap, vmin=0,
                      vmax=np.quantile(finite, .99) if len(finite) else 1,
                      linewidths=0)
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    pad = (hi - lo) * .025
    ax.set(xticks=[], yticks=[], title=title, aspect="equal",
           xlim=(lo[0] - pad[0], hi[0] + pad[0]), ylim=(lo[1] - pad[1], hi[1] + pad[1]))
    ax.spines[:].set_visible(False)
    plt.colorbar(dots, ax=ax, shrink=.7, label="log1p(CP10k)")


def _usage(ax, raw, expression, labels, colors, title, threshold, group_palette):
    groups = labels.groupby(labels, observed=True).groups
    rows = []
    displayed = []
    for label, indexes in groups.items():
        idx = np.asarray(indexes, dtype=int)
        abundance = raw[idx].sum(axis=0)
        mean = expression[idx].mean()
        show = mean >= threshold and abundance.sum() > 0
        rows.append({"group": label, "mean_gene_log1p_cp10k": mean,
                     "n_cells": len(idx), "gene_umi": abundance.sum(), "displayed": show})
        if show:
            heights = abundance / abundance.sum()
            ax.bar(len(displayed), heights, bottom=np.r_[0, np.cumsum(heights)[:-1]], color=colors, width=.78)
            displayed.append(str(label))
    ax.set_xticks(np.arange(len(displayed)), [CELL_NAMES.get(label, label) for label in displayed],
                  rotation=55, ha="right", fontsize=7.5)
    category_swatches(ax, displayed, group_palette)
    ax.set_title(title, pad=15)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Fraction of gene UMIs")
    return pd.DataFrame(rows)


def plot_gene_explorer(atlas, gene, *, selected_isoforms=(), top_n=3, cohort="all19",
                       min_celltype_expression=.25, min_cluster_expression=.25,
                       gtf=CATALOGUE):
    """Adapt the previous gene view to the frozen annotation and structure layers."""
    chosen = cohort_mask(atlas, cohort)
    features = atlas.var_names[atlas.var.associated_gene.eq(gene)]
    if not len(features):
        raise KeyError(f"No retained chains for {gene}")
    keep = resolve_isoforms(atlas, selected_isoforms)
    if any(model not in features for model in keep):
        raise ValueError("Selected chains must be assigned to the requested gene")
    reduced = atlas.layers["counts"][chosen][:, atlas.var_names.get_indexer(features)].tocsr()
    totals = pd.Series(np.asarray(reduced.sum(axis=0)).ravel(), index=features)
    ranked = totals.loc[totals.gt(0)].sort_values(ascending=False, kind="stable").index
    picks = list(dict.fromkeys([*keep, *ranked[:top_n]]))[:max(top_n, len(keep))]
    if not picks:
        raise ValueError(f"No molecules for {gene} in {cohort}")
    y = reduced[:, features.get_indexer(picks)].toarray()
    total = np.asarray(reduced.sum(axis=1)).ravel()
    display = [display_name(atlas, chain) for chain in picks]
    display = [f"{name} · {chain[-6:]}" if display.count(name) > 1 else name
               for name, chain in zip(display, picks)]
    palette = [plt.get_cmap("tab10")(i % 10) for i in range(len(picks))]
    colors = [*palette, "#d4d4d4"]
    norm = 1e4 / np.maximum(atlas.obs.loc[chosen, "total_counts_retained"].to_numpy(), 1)
    gene_exp = np.log1p(total * norm)
    xy = atlas.obsm["X_umap_release"][chosen]

    fig = plt.figure(figsize=(14, 9.7 + .25 * len(picks)), layout="constrained")
    grid = fig.add_gridspec(3, 1, height_ratios=[1.1, .65 + .13 * len(picks), .95])
    maps = grid[0].subgridspec(1, len(picks) + 1)
    _plot_expression(fig.add_subplot(maps[0]), xy, gene_exp, f"{gene} · all chains", "Greys")
    for i, name in enumerate(display):
        _plot_expression(fig.add_subplot(maps[i + 1]), xy, np.log1p(y[:, i] * norm), name, "viridis")

    records = [dict(chain=chain, color=color, label=f"{name} · {totals[chain]:,.0f} UMIs")
               for chain, name, color in zip(picks, display, palette)]
    tracks = read_exons(str(gtf), tuple(picks))
    structure = fig.add_subplot(grid[1])
    draw_tracks(structure, records, tracks, xlabel="GRCh38 genomic coordinates (bp)")
    structure.set_title("Hybrid catalogue models")
    for tick, color in zip(structure.get_yticklabels(), palette):
        tick.set_color(color)

    expression = atlas.obs.loc[chosen].reset_index(drop=True)
    raw = np.column_stack([y, np.maximum(total - y.sum(axis=1), 0)])
    bottom = grid[2].subgridspec(1, 3, width_ratios=[1.2, 1.65, 1])
    audits = []
    for slot, key, title, threshold in (
        (0, "cell_type", "Usage by revised cell type", min_celltype_expression),
        (1, "isoform_cluster", "Usage by named isoform cluster", min_cluster_expression),
    ):
        audit = _usage(fig.add_subplot(bottom[slot]), raw, gene_exp, expression[key],
                       colors, title, threshold, CELL_COLORS if key == "cell_type" else ISOFORM_CLUSTER_COLORS)
        audits.append(audit.assign(panel=key, expression_threshold=threshold))
    stage = fig.add_subplot(bottom[2])
    for values, color, name in zip(y.T, palette, display):
        frame = expression.assign(abundance=values * norm)
        sample = frame.groupby(["sample", "week"], observed=True).abundance.mean().reset_index()
        weeks = sample.groupby("week").abundance.median()
        stage.scatter(sample.week, sample.abundance, color=color, s=11, alpha=.45)
        stage.plot(weeks.index, weeks, color=color, marker="o", lw=1.2, label=name)
    stage.set(title="Developmental expression", xlabel="Week in culture", ylabel="Mean CP10k per library")
    stage.legend(frameon=False, fontsize=7)
    if (raw[:, -1] > 0).any():
        from matplotlib.patches import Patch
        fig.axes[-3].legend(handles=[Patch(fc=colors[-1], label="Other retained chains")],
                            frameon=False, fontsize=7, loc="upper right")
    fig.suptitle(f"{gene} · {cohort}")
    return fig, pd.concat(audits, ignore_index=True)


def plot_selected_isoform_markers(atlas, identifiers, **kwargs):
    """Create expression, usage and structure figures for selected stable chain IDs."""
    resolved = resolve_isoforms(atlas, identifiers)
    chosen = atlas.var.loc[resolved]
    figures = {}
    for gene, group in chosen.groupby("associated_gene", observed=True, sort=False):
        figures[gene] = plot_gene_explorer(atlas, gene, selected_isoforms=group.index.tolist(), **kwargs)
    return figures
