"""Restore the original overview and gene figures with the released palettes."""

from contextlib import contextmanager
from functools import partial
from unittest.mock import patch

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .build import CATALOGUE, CLUSTER_NAMES
from .comparison_tracks import (
    NATIVE_FIGURE_SETTINGS, apl, plot_native_track_with_v49_novelty,
    plot_celltype_cluster_stage_panels, _gene_log_expression_from_isoforms,
)
from .markers import resolve_isoforms
from .palettes import CELL_COLORS, ISOFORM_CLUSTER_COLORS


_original_palettes = apl.palettes
_original_clusters = apl.cluster_palette


def _fixed_palettes(atlas):
    p = _original_palettes(atlas)
    p["cell_type"] = p["cell_type"] | CELL_COLORS
    p["ct_order"] = [c for c in CELL_COLORS if c in set(atlas.obs.cell_type.astype(str))]
    return p


def _fixed_cluster_palette(labels):
    names = set(labels.astype(str))
    if names.issubset(ISOFORM_CLUSTER_COLORS):
        return ISOFORM_CLUSTER_COLORS, [c for c in CLUSTER_NAMES.values() if c in names]
    return _original_clusters(labels)


@contextmanager
def _published_style():
    with patch.object(apl, "palettes", _fixed_palettes), patch.object(apl, "cluster_palette", _fixed_cluster_palette):
        yield


def comparison_overview(gene, iso, *, embedding="integrated"):
    """Keep the original group/sample/type/Leiden overview and both fitted embeddings."""
    if embedding == "integrated":
        overview = ad.AnnData(obs=iso.obs.copy(), obsm={"X_umap_integrated": iso.obsm["X_umap_release"]})
        overview.obs["leiden_integrated"] = iso.obs["isoform_cluster"].astype(str)
    elif embedding == "unintegrated":
        overview = iso
    else:
        raise ValueError("embedding must be integrated or unintegrated")
    with _published_style():
        figure = apl.plot_overview(gene, overview, embedding=embedding, settings=NATIVE_FIGURE_SETTINGS)
    title = figure.suptitle(f"all19 · gene and isoform UMAPs · {embedding} · Leiden 0.8", fontsize=13)
    # Keep legend symbols and labels vector. Rasterize the scatter panels and titles on export.
    title.set_rasterized(True)
    for ax in figure.axes:
        ax.title.set_rasterized(True)
    return figure


def gene_figure(gene_atlas, iso, gene, *, include=(), notes=None, title_extra="",
                celltype_threshold=None, cluster_threshold=None):
    """The original gene figure, including the early/intermediate/adult expression row."""
    include = resolve_isoforms(iso, include)
    for chain in include:
        if iso.var.at[chain, "associated_gene"] != gene:
            raise ValueError(f"{chain} is not a chain of {gene}")
    usage_panel = partial(plot_celltype_cluster_stage_panels,
                          celltype_min_mean_expression=celltype_threshold,
                          cluster_min_mean_expression=cluster_threshold)
    settings = {**NATIVE_FIGURE_SETTINGS, "GTF_LABEL": "all19 hybrid models · novelty vs GENCODE v49"}
    with (_published_style(), patch.object(apl, "_usage_panel", usage_panel),
          patch.object(apl.gp, "plot_isoform_track", plot_native_track_with_v49_novelty)):
        return apl.plot_gene_atlas(
            gene_atlas, iso, gene, gtf=CATALOGUE, embedding="integrated", settings=settings,
            include=include, notes=notes, title_extra=title_extra or " · all19 catalogue",
        )


def filtered_usage_audit(iso, gene, *, celltype_threshold=.25, cluster_threshold=.25):
    values = _gene_log_expression_from_isoforms(iso, gene)
    panels = []
    for key, threshold in (("cell_type", celltype_threshold), ("isoform_cluster", cluster_threshold)):
        frame = pd.DataFrame({"annotation": iso.obs[key].astype(str), "gene_expression": values})
        stats = frame.groupby("annotation", observed=True).gene_expression.agg(
            mean_gene_expression="mean", median_gene_expression="median",
            n_cells="size", fraction_expressing=lambda x: np.mean(x > 0),
        ).reset_index()
        panels.append(stats.assign(
            panel=key, gene=gene, threshold=threshold, displayed=stats.mean_gene_expression.ge(threshold),
        ).sort_values(["displayed", "mean_gene_expression"], ascending=False))
    return pd.concat(panels, ignore_index=True)


def candidate_figure(gene_atlas, iso, candidate, *, sample_facet=False):
    include = [candidate.transcript_id] if candidate.transcript_id else []
    note = (f"{candidate.candidate_kind.replace('_', ' ')} of {candidate.target_cell_type} · "
            f"log2FC {candidate.log2fc:.1f} · consistency {candidate.sample_consistency:.0%}")
    fig, table = gene_figure(
        gene_atlas, iso, candidate.gene, include=include,
        notes={include[0]: note} if include else {},
        title_extra=f" · {candidate.target_cell_type} · {candidate.candidate_kind.replace('_', ' ')}",
    )
    facet = None
    if sample_facet and include:
        with _published_style():
            facet = apl.plot_isoform_facets(iso, include[0], by="sample", embedding="integrated",
                                          settings=NATIVE_FIGURE_SETTINGS)
    return fig, table, facet
