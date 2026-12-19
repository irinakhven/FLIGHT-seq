"""
sclr.io
=======

Loading count matrices into AnnData.

Two entry points:

* :func:`load_isoform_adata` — reads the isoform matrix (.mtx + features + cells
  + metadata). Works for both GENCODE-only and "hybrid" (pigeon + GENCODE)
  matrices; the difference is auto-detected from the metadata.
* :func:`load_gene_adata` — reads the gene-level matrix.

Both return a standard ``AnnData`` (cells x features) and stamp
``adata.uns["sclr"]`` with the dataset kind and column schema, so every
downstream function can branch on it without you having to remember which
sample is which.
"""

from __future__ import annotations

import pandas as pd
import numpy as np
import scanpy as sc
from scipy.io import mmread

from .config import DatasetConfig


def _read_features(path: str) -> pd.Series:
    """Read a one-column features/cells file (no header) -> Series of strings."""
    df = pd.read_csv(path, header=None, sep="\t")
    return df[0].astype(str)


def _choose_index_col(metadata: pd.DataFrame, requested: str) -> str:
    """Decide which metadata column indexes the isoforms."""
    if requested != "auto":
        if requested not in metadata.columns:
            raise KeyError(
                f"Requested iso_index_col='{requested}' not in metadata columns "
                f"{list(metadata.columns)}"
            )
        return requested
    for candidate in ("transcript_id", "isoform_id"):
        if candidate in metadata.columns:
            return candidate
    return metadata.columns[0]


def load_isoform_adata(cfg: DatasetConfig, verbose: bool = True) -> sc.AnnData:
    """Load an isoform count matrix into AnnData (cells x isoforms).

    Handles both layouts:

    * **GENCODE-only** — metadata indexed by ``transcript_id``.
    * **hybrid** — metadata also has a ``source`` column (``pigeon`` / ``gencode``)
      and is often indexed by ``isoform_id``.

    The metadata is aligned to the matrix with ``reindex`` (not ``loc``), so an
    isoform missing from the metadata becomes a row of NaNs rather than raising.

    Returns
    -------
    AnnData
        ``adata.var`` carries the full metadata; ``adata.uns["sclr"]`` records
        the dataset ``kind`` and the column schema.
    """
    matrix = mmread(cfg.iso_matrix)
    adata = sc.AnnData(matrix.T.tocsr())  # transpose -> cells x isoforms

    features = _read_features(cfg.iso_features)
    cells = _read_features(cfg.iso_cells)
    metadata = pd.read_csv(cfg.iso_metadata, sep="\t")

    adata.var_names = features.values
    adata.obs_names = cells.values

    index_col = _choose_index_col(metadata, cfg.iso_index_col)
    meta_indexed = metadata.set_index(index_col)
    # align metadata to the matrix order; missing -> NaN row
    adata.var = meta_indexed.reindex(adata.var_names).copy()

    # auto-detect hybrid vs gencode
    kind = cfg.kind
    has_source = cfg.source_col in adata.var.columns
    if kind == "auto":
        kind = "hybrid" if has_source else "gencode"

    adata.uns["sclr"] = {
        "sample": cfg.sample,
        "kind": kind,
        "gene_col": cfg.gene_col,
        "biotype_col": cfg.biotype_col,
        "source_col": cfg.source_col,
        "structural_category_col": cfg.structural_category_col,
        "modality": "isoform",
    }

    if verbose:
        print(f"[{cfg.sample}] isoform matrix ({kind}): "
              f"{adata.n_obs:,} cells x {adata.n_vars:,} isoforms | "
              f"total counts {adata.X.sum():,.0f}")
        if has_source:
            counts = adata.var[cfg.source_col].value_counts(dropna=False)
            for src, n in counts.items():
                print(f"    source={src}: {n:,} isoforms")
    return adata


def load_gene_adata(cfg: DatasetConfig, verbose: bool = True) -> sc.AnnData:
    """Load a gene count matrix into AnnData (cells x genes)."""
    matrix = mmread(cfg.gene_matrix)
    adata = sc.AnnData(matrix.T.tocsr())  # transpose -> cells x genes

    genes = _read_features(cfg.gene_features)
    cells = _read_features(cfg.gene_cells)

    adata.var_names = genes.values
    adata.obs_names = cells.values
    adata.var_names_make_unique()

    adata.uns["sclr"] = {
        "sample": cfg.sample,
        "kind": cfg.kind,
        "modality": "gene",
    }

    if verbose:
        print(f"[{cfg.sample}] gene matrix: "
              f"{adata.n_obs:,} cells x {adata.n_vars:,} genes | "
              f"total counts {adata.X.sum():,.0f}")
    return adata


def is_hybrid(adata: sc.AnnData) -> bool:
    """True if this isoform AnnData carries pigeon/GENCODE source info."""
    info = adata.uns.get("sclr", {})
    return info.get("kind") == "hybrid"


def gene_col(adata: sc.AnnData, default: str = "associated_gene") -> str:
    """Return the gene-symbol column name recorded for this AnnData."""
    return adata.uns.get("sclr", {}).get("gene_col", default)
