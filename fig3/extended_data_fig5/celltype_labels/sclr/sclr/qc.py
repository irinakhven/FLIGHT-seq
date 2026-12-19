"""
sclr.qc
=======

QC metrics and filtering. This collapses the four near-identical
"filter the matrix" blocks from the notebooks into two functions that take a
:class:`~sclr.config.QCConfig`.

* :func:`compute_qc_metrics` — adds ``total_counts``, ``n_features`` and (for
  gene matrices) MT / ribo / Hb percentages.
* :func:`filter_adata` — applies the cell and feature thresholds, printing the
  cell count after each step so you keep the running log you had before.
"""

from __future__ import annotations

import numpy as np
import scanpy as sc

from .config import QCConfig


def compute_qc_metrics(adata: sc.AnnData, modality: str = "auto") -> sc.AnnData:
    """Annotate ``.obs`` with per-cell QC metrics, in place.

    Parameters
    ----------
    modality
        ``"gene"`` also flags MT / ribosomal / haemoglobin genes and computes
        their percentages. ``"isoform"`` just adds counts / feature counts.
        ``"auto"`` reads ``adata.uns['sclr']['modality']``.
    """
    if modality == "auto":
        modality = adata.uns.get("sclr", {}).get("modality", "isoform")

    adata.obs["total_counts"] = np.asarray(adata.X.sum(axis=1)).flatten()
    n_feat = np.asarray((adata.X > 0).sum(axis=1)).flatten()
    adata.obs["n_features"] = n_feat
    # keep the old, modality-specific names too for convenience
    adata.obs["n_genes" if modality == "gene" else "n_isoforms"] = n_feat

    if modality == "gene":
        adata.var["mt"] = adata.var_names.str.startswith("MT-")
        adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
        adata.var["hb"] = adata.var_names.str.contains("^HB[^(P)]")
        sc.pp.calculate_qc_metrics(
            adata, qc_vars=["mt", "ribo", "hb"],
            percent_top=None, log1p=False, inplace=True,
        )
        adata.obs["pct_mt"] = adata.obs["pct_counts_mt"]
    return adata


def filter_adata(adata: sc.AnnData, qc: QCConfig, modality: str = "auto",
                 verbose: bool = True) -> sc.AnnData:
    """Filter cells and features according to ``qc``.

    The order mirrors the notebooks: feature pre-filter, then the count and
    feature-number cell filters, then (genes only) the MT% filter, then a
    feature cleanup pass.

    Returns a new (filtered) AnnData.
    """
    if modality == "auto":
        modality = adata.uns.get("sclr", {}).get("modality", "isoform")

    adata = adata.copy()
    if "total_counts" not in adata.obs:
        compute_qc_metrics(adata, modality=modality)

    def log(msg):
        if verbose:
            print(f"    {msg}: {adata.n_obs:,} cells x {adata.n_vars:,} features")

    if verbose:
        print(f"[{adata.uns.get('sclr', {}).get('sample', '?')}] "
              f"filtering {modality} | {qc.describe()}")
    log("before")

    # feature pre-filter (isoforms use the stricter min_cells_per_isoform)
    min_cells = (qc.min_cells_per_isoform if modality == "isoform"
                 else qc.min_cells_per_feature)
    sc.pp.filter_genes(adata, min_cells=min_cells)
    log(f"feature min_cells>={min_cells}")

    # cell count filters
    adata = adata[adata.obs.total_counts > qc.min_counts, :]
    adata = adata[adata.obs.total_counts < qc.max_counts, :]
    log(f"counts in ({qc.min_counts:,}, {qc.max_counts:,})")

    # cell feature-number filters
    sc.pp.filter_cells(adata, min_genes=qc.min_features)
    adata = adata[adata.obs.n_features < qc.max_features, :]
    log(f"features in ({qc.min_features:,}, {qc.max_features:,})")

    # MT% filter for gene matrices
    if modality == "gene" and "pct_mt" in adata.obs:
        adata = adata[adata.obs.pct_mt < qc.max_pct_mt, :]
        log(f"pct_mt < {qc.max_pct_mt}%")

    # feature cleanup after cells were removed
    detection = np.asarray((adata.X > 0).sum(axis=0)).flatten()
    adata = adata[:, detection >= qc.min_cells_post_filter].copy()
    log(f"feature cleanup >= {qc.min_cells_post_filter} cells")

    if verbose:
        print(f"    -> done: {adata.n_obs:,} cells x {adata.n_vars:,} features | "
              f"total counts {adata.X.sum():,.0f}")
    return adata
