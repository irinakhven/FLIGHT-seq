"""Original sample-consistent discovery and heatmap styling for the all19 release."""

from contextlib import contextmanager
from unittest.mock import patch

import anndata as ad
import matplotlib as mpl
from matplotlib.axes import Axes
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse

from .build import LABEL_REFERENCE, NON_MARKER_LABELS, RELEASE, CLUSTER_NAMES
from .comparison_data import original_plot_paths
from .palettes import CELL_COLORS, ISOFORM_CLUSTER_COLORS
from .markers import resolve_isoforms


original_plot_paths()
import atlas_compare as cmp
import atlas_heatmaps as hm


MARKER_TABLES = RELEASE / "comparison_marker_tables"
MARKER_CELLTYPE_ORDER = [
    "Precursors", "Progenitors", "Rod_photoreceptors", "Cone_photoreceptors",
    "Bipolar_cells", "Amacrine_cells", "Horizontal_cells", "RGC-like", "Muller_glia",
    "Glia", "Immune_cells", "RPE_cells", "Vascular", "Cycling_cells",
]
MARKER_CORE_CELLTYPES = [
    "Precursors", "Rod_photoreceptors", "Cone_photoreceptors",
    "Bipolar_cells", "Amacrine_cells", "Muller_glia",
]
MARKER_CFG = {
    **cmp.CONFIG, "MK_MIN_LOG2FC": 1.0, "MK_MIN_PCT_IN": 0.15,
    "MK_MIN_PCT_DIFF": 0.05, "MK_MIN_SAMPLE_CONSISTENCY": 0.70, "MK_MIN_SAMPLES": 3,
    "MK_MIN_CELLS_SAMPLE": 10, "GENE_STABLE_LOG2FC": 0.5,
}
MARKER_HEATMAP_CFG = {
    **hm.CONFIG, "CELLTYPE_ORDER": MARKER_CELLTYPE_ORDER, "MIN_GENE_UMIS": 30,
    "STYLES": [("minmax", "Reds"), ("zscore", "coolwarm")], "ONE_ISOFORM_PER_GENE": True,
    "ROW_LABELS": True, "MAX_ROW_LABELS": 140,
}
PANEL_TO_FINAL_LABEL = {
    "Photoreceptor_precursors": "Precursors", "Retinal_progenitors": "Progenitors",
    "Vascular_endothelium": "Vascular", "Astrocytes": "Glia", "Microglia": "Immune_cells",
    "Retinal_ganglion_cells": "RGC-like",
}


def _vector_imshow(axis, matrix, cmap=None, norm=None, aspect=None, interpolation=None, **kwargs):
    values = np.ma.asarray(matrix)
    n_rows, n_columns = values.shape
    mesh = axis.pcolormesh(
        np.arange(n_columns + 1) - .5, np.arange(n_rows + 1) - .5, values,
        cmap=cmap, norm=norm, shading="flat", rasterized=False,
        antialiased=False, edgecolors="face", linewidth=.05,
    )
    axis.set(xlim=(-.5, n_columns - .5), ylim=(n_rows - .5, -.5))
    if aspect is not None:
        axis.set_aspect(aspect)
    return mesh


@contextmanager
def vector_heatmaps():
    """Keep the original atlas_heatmaps layout, using editable mesh cells in PDF."""
    with mpl.rc_context(), patch.object(Axes, "imshow", _vector_imshow):
        yield


def marker_groups(iso, group_key="cell_type"):
    labels = iso.obs[group_key].astype(str)
    order = MARKER_CELLTYPE_ORDER if group_key == "cell_type" else list(CLUSTER_NAMES.values())
    if group_key == "cell_type":
        labels = labels.mask(labels.isin(NON_MARKER_LABELS), "__exclude__")
    return labels.to_numpy(), [key for key in order if labels.eq(key).sum() >= 50]


def discover_markers(gene, iso, *, group_key="cell_type", save=True):
    labels, order = marker_groups(iso, group_key)
    x = cmp.lognorm(iso)
    iso_stats = cmp.cluster_stats(x, labels, iso.obs["sample"], MARKER_CFG, cats=order)
    iso_rows, _ = cmp.marker_table(
        iso, labels, MARKER_CFG, wilcoxon=False, st=iso_stats,
        extra_var=["category", "structural_diff", "associated_transcript"],
    )
    gstats = cmp.cluster_stats(cmp.lognorm(gene), labels, gene.obs["sample"], MARKER_CFG, cats=order)
    k, f = np.nonzero(cmp.marker_mask(gstats, MARKER_CFG))
    gene_rows = pd.DataFrame({
        "cell_type": np.asarray(order)[k], "gene": gene.var_names.to_numpy()[f],
        "log2fc": gstats["log2fc"][k, f], "pct_in": gstats["pct_in"][k, f],
        "pct_out": gstats["pct_out"][k, f], "sample_consistency": gstats["consistency"][k, f],
        "n_samples": gstats["n_samples"][k].astype(int),
    })
    gene_rows["score"] = gene_rows.log2fc * (gene_rows.pct_in - gene_rows.pct_out)
    gene_rows = gene_rows.sort_values(["cell_type", "score"], ascending=[True, False], kind="stable")
    if save:
        MARKER_TABLES.mkdir(parents=True, exist_ok=True)
        gene_rows.to_csv(MARKER_TABLES / f"all19_{group_key}_gene_markers.tsv", sep="\t", index=False)
        iso_rows.to_csv(MARKER_TABLES / f"all19_{group_key}_isoform_markers.tsv.gz", sep="\t", index=False)
    return gene_rows, iso_rows


def load_marker_tables(gene, iso):
    """Load the tables made by notebook 01, or derive them if opened standalone."""
    gp = MARKER_TABLES / "all19_cell_type_gene_markers.tsv"
    ip = MARKER_TABLES / "all19_cell_type_isoform_markers.tsv.gz"
    if not gp.is_file() or not ip.is_file():
        return discover_markers(gene, iso)
    return pd.read_csv(gp, sep="\t"), pd.read_csv(ip, sep="\t")


def curated_gene_heatmaps(gene, iso):
    """The original adjacent coolwarm expression and viridis detection panels."""
    labels, order = marker_groups(iso)
    with_label = pd.Index(order).get_indexer(labels)
    selected = with_label >= 0
    membership = sparse.csr_matrix(
        (np.ones(selected.sum(), dtype=np.float32), (with_label[selected], np.flatnonzero(selected))),
        shape=(len(order), iso.n_obs),
    )
    sizes = np.asarray(membership.sum(axis=1)).ravel()
    with _reference_panels() as panels:
        records = [{"panel": panel, "target": PANEL_TO_FINAL_LABEL.get(panel, panel), "gene": str(feature)}
                   for panel, genes in panels.items() for feature in genes]
    available = pd.DataFrame(records)
    available["present"] = available.gene.isin(gene.var_names)
    present = available.loc[available.present & available.target.isin(order)].copy().reset_index(drop=True)
    positions = gene.var_names.get_indexer(present.gene)
    counts = gene.layers["counts"][:, positions].tocsr()
    binary = counts.copy()
    binary.data.fill(1)
    mean = (membership @ gene.X[:, positions]).toarray().T / sizes
    detected = (membership @ binary).toarray().T / sizes
    z = (mean - mean.mean(axis=1, keepdims=True)) / np.maximum(mean.std(axis=1, keepdims=True), 1e-6)
    present["target_z"] = z[np.arange(len(present)), pd.Index(order).get_indexer(present.target)]
    present["order"] = pd.Categorical(present.target, categories=order, ordered=True)
    present = present.sort_values(["order", "panel", "target_z", "gene"], ascending=[True, True, False, True],
                                  kind="stable")
    row_labels = present.target + " · " + present.panel + " · " + present.gene
    fig, axes = plt.subplots(1, 2, figsize=(20, max(10, .25 * len(present))), layout="constrained")
    sns.heatmap(z[present.index], ax=axes[0], cmap="coolwarm", center=0, vmin=-2.5, vmax=2.5,
                xticklabels=order, yticklabels=row_labels,
                cbar_kws={"label": "row z-score of mean log1p CP10k"})
    sns.heatmap(detected[present.index], ax=axes[1], cmap="viridis", vmin=0, vmax=1,
                xticklabels=order, yticklabels=False, cbar_kws={"label": "fraction of cells detected"})
    ends = present.groupby(["target", "panel"], sort=False, observed=True).size().cumsum().to_numpy()[:-1]
    for ax in axes:
        for y in ends:
            ax.axhline(y, color="white", linewidth=1.2)
        ax.tick_params(axis="x", rotation=45)
        ax.set_xlabel("Revised cell type")
    axes[0].set_ylabel("Target cell type · annotation panel · marker gene")
    axes[0].set_title("Curated retinal marker panels · target-ordered relative expression")
    axes[1].set_title("Curated retinal marker panels · detection")
    return fig, available


@contextmanager
def _reference_panels():
    reference = ad.read_h5ad(LABEL_REFERENCE, backed="r")
    try:
        yield reference.uns["gene_annotation"]["marker_panels"]
    finally:
        reference.file.close()


def discovered_heatmaps(gene, iso, gene_rows, iso_rows, *, group_key="cell_type", save_tables=True):
    """The original min-max Reds and coolwarm row-z styles for discovered markers."""
    labels, order = marker_groups(iso, group_key)
    palette = CELL_COLORS if group_key == "cell_type" else ISOFORM_CLUSTER_COLORS
    groups = {label: label for label in order}
    gene.var["associated_gene"] = gene.var_names.to_numpy()
    gene.var["transcript_name"] = gene.var_names.to_numpy()
    pools = (
        ("gene_expression_markers", gene, gene_rows.assign(transcript_id=gene_rows.gene,
                                                          cluster=gene_rows.cell_type)),
        ("isoform_expression_markers", iso, iso_rows.loc[iso_rows.is_marker]),
        ("isoform_specific_markers", iso, iso_rows.loc[iso_rows.is_marker & iso_rows.isoform_specific]),
    )
    figures = {}
    with vector_heatmaps():
        for name, layer, rows in pools:
            panel = cmp.heatmap_panel(
                layer, labels, rows, order, groups, palette, name, MARKER_HEATMAP_CFG,
                metric="expression", title=f"all19 · {name.replace('_', ' ')}",
                n_per_col=4, min_margin=.15, pool_per_col=25,
            )
            if panel is None:
                continue
            panel["legend_title"] = "Cell type" if group_key == "cell_type" else "Isoform cluster"
            figures.update({f"{name}_{style}": figure
                            for style, figure in hm.draw(panel, MARKER_HEATMAP_CFG).items()})
            if save_tables:
                MARKER_TABLES.mkdir(parents=True, exist_ok=True)
                panel["values"].to_csv(MARKER_TABLES / f"{group_key}_{name}_heatmap_values.tsv", sep="\t")
    return figures


def selected_isoform_heatmap(iso, identifiers, *, group_key="cell_type"):
    labels, order = marker_groups(iso, group_key)
    choices = resolve_isoforms(iso, identifiers)
    values, _ = hm.group_scores(iso, choices, pd.Series(labels, index=iso.obs_names),
                                metric="expression", order=order)
    colors = CELL_COLORS if group_key == "cell_type" else ISOFORM_CLUSTER_COLORS
    with vector_heatmaps():
        scaled = hm.scale_rows(values, "minmax")
        return hm.plot_heatmap(
            scaled, "minmax", "Reds", row_labels=iso.var.loc[values.index, "transcript_name"].tolist(),
            col_labels=list(values.columns), col_annot=list(values.columns), annot_colors=colors,
            cbar_label="Expression · scaled per isoform", title="all19 · selected isoform markers",
            cfg=MARKER_HEATMAP_CFG, legend_title="Cell type" if group_key == "cell_type" else "Isoform cluster",
        )


def marker_figure_candidates(gene_rows, iso_rows, n_per_type=1):
    g = gene_rows.loc[gene_rows.cell_type.isin(MARKER_CORE_CELLTYPES) &
                      ~gene_rows.gene.str.startswith("novel_locus:")]
    g = (g.groupby("cell_type", sort=False).head(n_per_type)
         .assign(candidate_kind="gene_marker", transcript_id="")
         .rename(columns={"cell_type": "target_cell_type"}))
    i = iso_rows.loc[iso_rows.is_marker & iso_rows.isoform_specific &
                     iso_rows.cluster.isin(MARKER_CORE_CELLTYPES) &
                     ~iso_rows.gene.str.startswith("novel_locus:")]
    i = (i.drop_duplicates(["cluster", "gene"]).groupby("cluster", sort=False).head(n_per_type)
         .assign(candidate_kind="isoform_specific_marker").rename(columns={"cluster": "target_cell_type"}))
    cols = ["target_cell_type", "candidate_kind", "gene", "transcript_id",
            "log2fc", "pct_in", "sample_consistency", "score"]
    return pd.concat([g[cols], i[cols]], ignore_index=True)
