"""
sclr.summary
============

Quick descriptive summaries — the "sanity check" blocks from the notebooks,
de-duplicated into reusable functions that *return* tidy DataFrames instead of
only printing.

* :func:`top_expressed` — top-N features by total counts.
* :func:`compare_iso_vs_gene` — side-by-side totals / ratios / per-cell means.
* :func:`source_statistics` — pigeon vs GENCODE breakdown (hybrid only).
* :func:`source_by_gene` — per-gene source composition (hybrid only).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc

from .io import gene_col, is_hybrid


def _ensure_total_counts(adata: sc.AnnData) -> np.ndarray:
    tc = np.asarray(adata.X.sum(axis=0)).flatten()
    adata.var["total_counts"] = tc
    return tc


def top_expressed(adata: sc.AnnData, n: int = 20, modality: str = "auto",
                  verbose: bool = True) -> pd.DataFrame:
    """Return the top ``n`` features by total counts.

    For isoform matrices the gene symbol is included when available.
    """
    if modality == "auto":
        modality = adata.uns.get("sclr", {}).get("modality", "isoform")
    _ensure_total_counts(adata)
    top = adata.var.nlargest(n, "total_counts").copy()

    cols = ["total_counts"]
    if modality == "isoform":
        gc = gene_col(adata)
        if gc in top.columns:
            cols = [gc, "total_counts"]

    out = top[cols].copy()
    if verbose:
        label = "isoforms" if modality == "isoform" else "genes"
        print(f"Top {n} {label} by total counts:")
        print(out.to_string())
    return out


def compare_iso_vs_gene(adata_iso: sc.AnnData, adata_gene: sc.AnnData,
                        verbose: bool = True) -> pd.DataFrame:
    """One-row-per-metric comparison of the isoform and gene matrices."""
    for a in (adata_iso, adata_gene):
        if "total_counts" not in a.obs:
            a.obs["total_counts"] = np.asarray(a.X.sum(axis=1)).flatten()

    iso_total = adata_iso.X.sum()
    gene_total = adata_gene.X.sum()
    rows = {
        "n_cells": (adata_iso.n_obs, adata_gene.n_obs),
        "n_features": (adata_iso.n_vars, adata_gene.n_vars),
        "total_counts": (iso_total, gene_total),
        "mean_counts_per_cell": (adata_iso.obs["total_counts"].mean(),
                                 adata_gene.obs["total_counts"].mean()),
    }
    if "pct_counts_mt" in adata_iso.obs and "pct_mt" in adata_gene.obs:
        rows["mean_pct_mt"] = (adata_iso.obs["pct_counts_mt"].mean(),
                               adata_gene.obs["pct_mt"].mean())
    df = pd.DataFrame(rows, index=["isoform", "gene"]).T
    df["ratio_iso_over_gene"] = df["isoform"] / df["gene"]

    if verbose:
        print("Isoform vs gene comparison:")
        print(df.to_string(float_format=lambda x: f"{x:,.3f}"))
        print(f"\nTotal counts ratio (iso/gene): {iso_total / gene_total:.3f}")
    return df


def source_statistics(adata: sc.AnnData, verbose: bool = True) -> pd.DataFrame:
    """Pigeon vs GENCODE isoform / count / gene breakdown (hybrid matrices).

    Returns an empty DataFrame (and warns) if there is no source column.
    """
    if not is_hybrid(adata):
        if verbose:
            print("Not a hybrid matrix (no source column) — nothing to summarise.")
        return pd.DataFrame()

    src_col = adata.uns["sclr"]["source_col"]
    gc = gene_col(adata)
    total = adata.X.sum()

    rows = []
    for src in adata.var[src_col].dropna().unique():
        mask = (adata.var[src_col] == src).values
        n_iso = int(mask.sum())
        counts = float(adata[:, mask].X.sum())
        n_genes = (adata.var.loc[mask, gc].dropna().nunique()
                   if gc in adata.var.columns else np.nan)
        rows.append({
            "source": src,
            "n_isoforms": n_iso,
            "pct_isoforms": 100 * n_iso / adata.n_vars,
            "total_counts": counts,
            "pct_counts": 100 * counts / total,
            "n_genes": n_genes,
        })
    df = pd.DataFrame(rows).sort_values("total_counts", ascending=False)

    if verbose:
        print("Source breakdown (pigeon vs GENCODE):")
        print(df.to_string(index=False, float_format=lambda x: f"{x:,.1f}"))
        if "structural_category" in adata.var.columns:
            print("\nStructural categories (top 10):")
            print(adata.var["structural_category"].value_counts().head(10).to_string())
    return df


def source_by_gene(adata: sc.AnnData, top_n: int = 20,
                   verbose: bool = True) -> pd.DataFrame:
    """Per-gene source composition: which genes have isoforms from both sources.

    Hybrid matrices only. Ported from ``analyze_source_by_gene``.
    """
    if not is_hybrid(adata):
        if verbose:
            print("Not a hybrid matrix — nothing to summarise.")
        return pd.DataFrame()

    src_col = adata.uns["sclr"]["source_col"]
    gc = gene_col(adata)
    if "total_counts" not in adata.var:
        _ensure_total_counts(adata)

    g = (adata.var
         .groupby(gc, observed=True)
         .agg(source=(src_col, list), total_counts=("total_counts", "sum"))
         .reset_index())
    g["n_isoforms"] = g["source"].apply(len)
    g["n_pigeon"] = g["source"].apply(lambda xs: sum(s == "pigeon" for s in xs))
    g["n_gencode"] = g["source"].apply(lambda xs: sum(s == "gencode" for s in xs))
    g["has_both"] = (g["n_pigeon"] > 0) & (g["n_gencode"] > 0)
    g["pigeon_only"] = (g["n_pigeon"] > 0) & (g["n_gencode"] == 0)
    g["gencode_only"] = (g["n_pigeon"] == 0) & (g["n_gencode"] > 0)
    g = g.drop(columns=["source"]).sort_values("total_counts", ascending=False)

    if verbose:
        print(f"Genes with BOTH sources : {int(g['has_both'].sum()):,}")
        print(f"Genes pigeon-only       : {int(g['pigeon_only'].sum()):,}")
        print(f"Genes GENCODE-only      : {int(g['gencode_only'].sum()):,}")
        print(f"\nTop {top_n} genes with both sources:")
        print(g[g["has_both"]].head(top_n).to_string(index=False))
    return g
