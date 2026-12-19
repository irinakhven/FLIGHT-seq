"""
sclr.clustering
===============

The dimensionality-reduction / clustering / annotation pipeline, factored out
of the long "integrated analysis" block.

* :func:`standard_pipeline` — normalise -> log1p -> HVG -> scale -> PCA ->
  neighbours -> UMAP -> Leiden. Works on either modality.
* :func:`annotate_cell_types` — marker-score based automatic annotation
  (retinal markers by default) with majority voting per cluster.
* :func:`match_modalities` — intersect cells between a gene and an isoform
  AnnData and transfer the gene-level annotation onto the isoform object.
"""

from __future__ import annotations

import numpy as np
import scanpy as sc

from .config import RETINAL_MARKERS, SIMPLIFIED_MAPPING


def standard_pipeline(adata: sc.AnnData, *, n_pcs: int = 30, n_comps: int = 50,
                      n_neighbors: int = 15, resolution: float = 0.8,
                      target_sum: float = 1e4, leiden_key: str = "leiden",
                      keep_raw: bool = True, counts_layer: str = "counts",
                      verbose: bool = True) -> sc.AnnData:
    """Run the standard scanpy pipeline and return the object (in place).

    HVGs are selected with the same ``min_mean=0.0125, max_mean=3, min_disp=0.5``
    used throughout the notebooks. PCA/UMAP are computed on the HVG subset but
    the UMAP coordinates are written back to ``adata.obsm['X_umap']`` so the full
    object keeps all its features for plotting individual isoforms.

    Safe to re-run on the same object: the original counts are stashed in
    ``adata.layers[counts_layer]`` on the first call and restored at the start of
    every subsequent call, so the data is never normalised / log-transformed
    twice.
    """
    # --- make re-running idempotent: always start from the raw counts ---
    # Without this, a second call would normalise + log1p already-logged data
    # (hence scanpy's "already log-transformed" warning), silently corrupting
    # the result and changing the cluster count. A changed cluster count then
    # leaves a stale ``<leiden_key>_colors`` palette in ``.uns`` and makes
    # ``sc.pl.umap`` raise "zip() argument 2 is longer than argument 1".
    if counts_layer in adata.layers:
        adata.X = adata.layers[counts_layer].copy()
        adata.uns.pop("log1p", None)          # let log1p run again on fresh counts
    else:
        adata.layers[counts_layer] = adata.X.copy()
    adata.uns.pop(f"{leiden_key}_colors", None)  # drop any stale palette

    if keep_raw:
        adata.raw = adata
    sc.pp.normalize_total(adata, target_sum=target_sum)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
    n_hvg = int(adata.var.highly_variable.sum())
    if verbose:
        print(f"    {n_hvg:,} highly variable features")

    # fall back to all features if HVG selection is too sparse to be useful
    if n_hvg < 10:
        if verbose:
            print("    too few HVGs — using all features for PCA")
        sub = adata.copy()
    else:
        sub = adata[:, adata.var.highly_variable].copy()
    sc.pp.scale(sub, max_value=10)
    # ``sub`` already contains exactly the features we want to use for PCA
    # (the HVG subset, or all features in the fallback). Pass ``mask_var=None``
    # so scanpy does not silently re-mask to ``highly_variable`` — which would
    # select 0 features whenever HVG detection came up empty.
    n_comps_eff = max(1, min(n_comps, sub.n_vars - 1, sub.n_obs - 1))
    sc.tl.pca(sub, svd_solver="arpack", n_comps=n_comps_eff, mask_var=None)
    sc.pp.neighbors(sub, n_neighbors=n_neighbors, n_pcs=min(n_pcs, n_comps_eff))
    sc.tl.umap(sub, min_dist=0.3, spread=1.0)
    sc.tl.leiden(sub, resolution=resolution, key_added=leiden_key)

    # write results back onto the full object
    adata.obsm["X_umap"] = sub.obsm["X_umap"]
    adata.obs[leiden_key] = sub.obs[leiden_key].values
    adata.obsm["X_pca"] = sub.obsm["X_pca"]
    n_clusters = adata.obs[leiden_key].nunique()
    if verbose:
        print(f"    {n_clusters} Leiden clusters (resolution={resolution})")
    return adata


def annotate_cell_types(adata_gene: sc.AnnData, *, markers: dict = None,
                        simplified_mapping: dict = None, leiden_key: str = "leiden",
                        score_threshold: float = 0.1, min_markers: int = 2,
                        verbose: bool = True) -> sc.AnnData:
    """Marker-score-based cell type annotation with per-cluster majority voting.

    Adds ``predicted_cell_type``, ``cell_type_manual`` and
    ``cell_type_simplified`` to ``adata_gene.obs``. Requires a Leiden clustering
    and a ``.raw`` (set by :func:`standard_pipeline`).
    """
    markers = markers or RETINAL_MARKERS
    simplified_mapping = simplified_mapping or SIMPLIFIED_MAPPING

    # re-running can change the number of categories, so drop any stale colour
    # palettes that would otherwise mismatch at plot time (same failure mode as
    # leiden colours in standard_pipeline)
    for _key in ("predicted_cell_type_colors", "cell_type_manual_colors",
                 "cell_type_simplified_colors"):
        adata_gene.uns.pop(_key, None)

    present_genes = set(adata_gene.raw.var_names if adata_gene.raw is not None
                        else adata_gene.var_names)
    scored = []
    for cell_type, genes in markers.items():
        present = [g for g in genes if g in present_genes]
        if len(present) >= min_markers:
            try:
                sc.tl.score_genes(adata_gene, present,
                                  score_name=f"score_{cell_type}", use_raw=True)
                scored.append(cell_type)
            except Exception as e:  # noqa: BLE001
                if verbose:
                    print(f"    could not score {cell_type}: {e}")

    score_cols = [f"score_{ct}" for ct in scored]
    score_df = adata_gene.obs[score_cols]
    adata_gene.obs["predicted_cell_type"] = (
        score_df.idxmax(axis=1).str.replace("score_", "", regex=False))
    adata_gene.obs["max_score"] = score_df.max(axis=1)
    low = adata_gene.obs["max_score"] < score_threshold
    adata_gene.obs.loc[low, "predicted_cell_type"] = "Unknown"

    # per-cluster majority vote
    manual, simplified = {}, {}
    for cluster in sorted(adata_gene.obs[leiden_key].unique(), key=lambda x: int(x)):
        cells = adata_gene.obs[adata_gene.obs[leiden_key] == cluster]
        majority = cells["predicted_cell_type"].value_counts().index[0]
        same = sum(1 for n in manual.values() if n.startswith(majority))
        name = f"{majority}_{same + 1}" if same > 0 else majority
        manual[cluster] = name
        base = name.rsplit("_", 1)[0] if name[-1].isdigit() else name
        simplified[cluster] = simplified_mapping.get(base, base)

    adata_gene.obs["cell_type_manual"] = adata_gene.obs[leiden_key].map(manual)
    adata_gene.obs["cell_type_simplified"] = adata_gene.obs[leiden_key].map(simplified)

    if verbose:
        print(f"    annotated {len(manual)} clusters; "
              f"cell types: {adata_gene.obs['cell_type_manual'].nunique()}")
    return adata_gene


def match_modalities(adata_gene: sc.AnnData, adata_iso: sc.AnnData, *,
                     leiden_key: str = "leiden",
                     remove_types=("Mixed_low_quality", "RPE_cells_small",
                                   "Unknown_small_cluster", "Stressed_cycling_cells"),
                     verbose: bool = True):
    """Intersect cells between the two modalities and transfer gene annotations.

    Returns ``(adata_gene_matched, adata_iso_matched)``. The isoform object gains
    ``gene_cluster``, ``gene_cell_type``, ``cell_type_simplified`` in ``.obs`` and
    the gene UMAP under ``obsm['X_umap_gene']``.
    """
    common = sorted(set(adata_gene.obs_names) & set(adata_iso.obs_names))
    if verbose:
        print(f"    common cells: {len(common):,} "
              f"(gene {adata_gene.n_obs:,}, iso {adata_iso.n_obs:,})")

    g = adata_gene[common].copy()
    i = adata_iso[common].copy()

    if "cell_type_manual" in g.obs and remove_types:
        keep = ~g.obs["cell_type_manual"].isin(list(remove_types))
        g, i = g[keep].copy(), i[keep].copy()

    if "cell_type_manual" in g.obs:
        i.obs["gene_cluster"] = g.obs[leiden_key].values
        i.obs["gene_cell_type"] = g.obs["cell_type_manual"].values
        i.obs["cell_type_simplified"] = g.obs["cell_type_simplified"].values
    if "X_umap" in g.obsm:
        i.obsm["X_umap_gene"] = g.obsm["X_umap"]

    if verbose:
        print(f"    matched & filtered: {g.n_obs:,} cells")
    return g, i
