"""
sclr.plotting
=============

Reusable visualisations. The notebooks defined several of these two or three
times (``plot_top_isoforms_umap``, ``visualize_gene_isoform_comparison``); here
each exists once and is dataset-agnostic.

Every function returns the matplotlib ``Figure`` so you can ``savefig`` or tweak
it in the notebook.

* :func:`plot_top_isoforms_umap` — top-N isoforms of a gene side by side on UMAP.
* :func:`plot_genes_on_umap` — gene-level expression panels (e.g. top variable genes).
* :func:`plot_gene_isoform_comparison` — gene clusters vs isoform expression.
* :func:`plot_biotype_breakdown` — stacked bars of biotype % isoforms / % counts.
* :func:`plot_source_distribution_by_cluster` — pigeon vs GENCODE per cluster (hybrid).
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt

from .io import gene_col, is_hybrid
from .config import CATEGORY_ORDER, CATEGORY_COLORS


def _expr(adata, mask_or_idx):
    """Dense 1-D expression vector for a boolean mask or integer index."""
    sub = adata[:, mask_or_idx].X
    if sub.ndim == 2 and sub.shape[1] > 1:
        sub = sub.sum(axis=1)
    return np.asarray(sub.todense() if hasattr(sub, "todense") else sub).flatten()


def _scatter_umap(ax, adata, color, title, cmap="Reds", s=2, alpha=0.6):
    xy = adata.obsm["X_umap"]
    sca = ax.scatter(xy[:, 0], xy[:, 1], c=color, cmap=cmap, s=s, alpha=alpha)
    ax.set_title(title, fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])
    return sca


def plot_top_isoforms_umap(adata, gene_name, n_isoforms=5, figsize=(20, 4)):
    """Plot the top ``n_isoforms`` of ``gene_name`` side by side on the UMAP."""
    gc = gene_col(adata)
    gene_mask = (adata.var[gc] == gene_name).values
    if gene_mask.sum() == 0:
        print(f"Gene '{gene_name}' not found")
        return None
    if "total_counts" not in adata.var:
        adata.var["total_counts"] = np.asarray(adata.X.sum(axis=0)).flatten()

    gene_iso = adata.var[gene_mask].sort_values("total_counts", ascending=False)
    top = gene_iso.head(n_isoforms)
    n = len(top)

    fig, axes = plt.subplots(1, n, figsize=figsize)
    axes = np.atleast_1d(axes)
    show_source = is_hybrid(adata)
    for ax, (iso_id, row) in zip(axes, top.iterrows()):
        j = np.where(adata.var_names == iso_id)[0][0]
        expr = _expr(adata, j)
        sca = _scatter_umap(ax, adata, expr,
                            f"{iso_id}\n{row['total_counts']:.0f} counts")
        if show_source and adata.uns["sclr"]["source_col"] in row:
            ax.set_xlabel(str(row[adata.uns["sclr"]["source_col"]]), fontsize=8)
        plt.colorbar(sca, ax=ax, fraction=0.046, pad=0.04)
    fig.suptitle(f"{gene_name}: top {n} isoforms", fontweight="bold")
    plt.tight_layout()
    return fig


def plot_genes_on_umap(adata, genes, n_cols=3, figsize_per=(5, 4), cmap="Reds"):
    """Plot gene-level (summed-isoform) expression for several genes on the UMAP."""
    gc = gene_col(adata)
    genes = list(genes)
    n = len(genes)
    n_rows = (n + n_cols - 1) // n_cols
    fig, axes = plt.subplots(n_rows, n_cols,
                             figsize=(figsize_per[0] * n_cols, figsize_per[1] * n_rows))
    axes = np.atleast_1d(axes).flatten()
    for idx, gene in enumerate(genes):
        mask = (adata.var[gc] == gene).values
        expr = _expr(adata, mask)
        sca = _scatter_umap(axes[idx], adata, expr, gene, cmap=cmap)
        plt.colorbar(sca, ax=axes[idx], fraction=0.046, pad=0.04)
    for idx in range(n, len(axes)):
        axes[idx].axis("off")
    plt.tight_layout()
    return fig


def plot_gene_isoform_comparison(adata_gene_matched, adata_iso_matched, gene_name,
                                 n_isoforms=5, leiden_key="leiden", figsize=(24, 10)):
    """Gene clusters / gene expression on top, top isoforms on the bottom row."""
    gc = gene_col(adata_iso_matched)
    gene_mask = (adata_iso_matched.var[gc] == gene_name).values
    if gene_mask.sum() == 0:
        print(f"Gene '{gene_name}' not found in isoform data")
        return None
    if "total_counts" not in adata_iso_matched.var:
        adata_iso_matched.var["total_counts"] = np.asarray(
            adata_iso_matched.X.sum(axis=0)).flatten()
    top = (adata_iso_matched.var[gene_mask]
           .sort_values("total_counts", ascending=False).head(n_isoforms))
    n = len(top)

    ncols = max(n, 3)
    fig, axes = plt.subplots(2, ncols, figsize=figsize)

    # top row: gene clusters, gene expression, gene total counts
    gxy = adata_gene_matched.obsm["X_umap"]
    if leiden_key in adata_gene_matched.obs:
        cl = adata_gene_matched.obs[leiden_key].astype("category").cat.codes
        axes[0, 0].scatter(gxy[:, 0], gxy[:, 1], c=cl, cmap="tab20", s=2)
        axes[0, 0].set_title("Gene clusters")
    gene_expr = _expr(adata_iso_matched, gene_mask)
    _scatter_umap(axes[0, 1], adata_iso_matched, gene_expr, f"{gene_name} (gene total)")
    if "total_counts" in adata_gene_matched.obs:
        _scatter_umap(axes[0, 2], adata_gene_matched,
                      adata_gene_matched.obs["total_counts"], "Total counts",
                      cmap="viridis")
    for k in range(3, ncols):
        axes[0, k].axis("off")
    for ax in axes[0]:
        ax.set_xticks([]); ax.set_yticks([])

    # bottom row: each isoform
    for i, (iso_id, row) in enumerate(top.iterrows()):
        j = np.where(adata_iso_matched.var_names == iso_id)[0][0]
        expr = _expr(adata_iso_matched, j)
        sca = _scatter_umap(axes[1, i], adata_iso_matched, expr,
                            f"{iso_id}\n{row['total_counts']:.0f}")
        plt.colorbar(sca, ax=axes[1, i], fraction=0.046, pad=0.04)
    for k in range(n, ncols):
        axes[1, k].axis("off")

    fig.suptitle(f"{gene_name}: gene vs isoform", fontsize=14, fontweight="bold")
    plt.tight_layout()
    return fig


def plot_biotype_breakdown(adata, figsize=(15, 5)):
    """Stacked bars: % of isoforms, % of UMI counts, and mean counts/isoform."""
    from .biotype import biotype_summary
    df = biotype_summary(adata, verbose=False).set_index("category")
    cats = [c for c in CATEGORY_ORDER if c in df.index]
    df = df.loc[cats]

    fig, axes = plt.subplots(1, 3, figsize=figsize,
                             gridspec_kw={"width_ratios": [1, 1, 1.4]})
    for col, ax, title in [("pct_of_all_isoforms", axes[0], "% of isoforms in matrix"),
                           ("pct_of_all_counts", axes[1], "% of UMI counts")]:
        bottom = 0
        for cat in cats:
            v = df.loc[cat, col]
            ax.bar(0, v, bottom=bottom, color=CATEGORY_COLORS[cat],
                   edgecolor="white", label=cat if col == "pct_of_all_isoforms" else None)
            if v > 2:
                ax.text(0, bottom + v / 2, f"{v:.1f}%", ha="center", va="center", fontsize=9)
            bottom += v
        ax.set_title(title); ax.set_ylim(0, 100); ax.set_xticks([])
    axes[0].set_ylabel("Percent")
    axes[2].barh(cats[::-1], df["mean_counts_per_iso"][::-1],
                 color=[CATEGORY_COLORS[c] for c in cats[::-1]], edgecolor="black")
    axes[2].set_xlabel("Mean counts per isoform"); axes[2].set_xscale("log")
    axes[2].set_title("Mean expression per isoform")
    fig.suptitle("Isoform biotype breakdown", fontsize=13, fontweight="bold")
    plt.tight_layout()
    return fig


def plot_source_distribution_by_cluster(adata, cluster_key="leiden", figsize=(14, 6)):
    """Per-cluster pigeon vs GENCODE composition (counts and isoform numbers)."""
    if not is_hybrid(adata):
        print("Not a hybrid matrix — no source distribution to plot.")
        return None
    src_col = adata.uns["sclr"]["source_col"]
    sources = list(adata.var[src_col].dropna().unique())
    clusters = sorted(adata.obs[cluster_key].unique(), key=lambda x: int(x))

    frac = np.zeros((len(clusters), len(sources)))
    for ci, cl in enumerate(clusters):
        cell_mask = (adata.obs[cluster_key] == cl).values
        sub = adata[cell_mask]
        total = sub.X.sum()
        for si, src in enumerate(sources):
            vm = (adata.var[src_col] == src).values
            frac[ci, si] = (sub[:, vm].X.sum() / total) if total else 0.0

    fig, ax = plt.subplots(figsize=figsize)
    bottom = np.zeros(len(clusters))
    palette = {"pigeon": "#ff7f0e", "gencode": "#1f77b4"}
    for si, src in enumerate(sources):
        ax.bar(range(len(clusters)), frac[:, si] * 100, bottom=bottom * 100,
               label=src, color=palette.get(src))
        bottom += frac[:, si]
    ax.set_xticks(range(len(clusters)))
    ax.set_xticklabels(clusters)
    ax.set_xlabel("Cluster"); ax.set_ylabel("% of UMI counts")
    ax.set_title("Source composition per cluster"); ax.legend()
    plt.tight_layout()
    return fig
