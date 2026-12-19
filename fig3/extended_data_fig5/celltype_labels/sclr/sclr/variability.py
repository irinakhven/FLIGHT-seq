"""
sclr.variability
================

Isoform-usage variability and diversity.

* :func:`genes_with_n_isoforms` — find genes with between N and M expressed
  isoforms (optionally requiring a per-isoform count floor).
* :func:`isoform_variability` — per-gene variability score combining count CV,
  per-cell isoform-ratio CV, and normalised entropy of the isoform distribution.
* :func:`isoform_diversity_by_celltype` — number of isoform clusters per cell
  type, normalised per 100 cells.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc

from .io import gene_col


def genes_with_n_isoforms(adata: sc.AnnData, *, min_iso: int = 2, max_iso: int = 20,
                          count_floor: int = 200, verbose: bool = True) -> pd.DataFrame:
    """Genes whose number of high-count isoforms falls in ``[min_iso, max_iso]``.

    ``count_floor`` is the minimum per-isoform total count for an isoform to be
    counted as "high-count". Set it to 0 to count every detected isoform.
    """
    gc = gene_col(adata)
    if "total_counts" not in adata.var:
        adata.var["total_counts"] = np.asarray(adata.X.sum(axis=0)).flatten()

    rows = []
    per_gene = adata.var.groupby(gc, observed=True)
    for gene, sub in per_gene:
        n_total = len(sub)
        n_high = int((sub["total_counts"] > count_floor).sum())
        if min_iso <= n_high <= max_iso:
            rows.append({
                "gene": gene,
                "total_isoforms": n_total,
                "high_count_isoforms": n_high,
                "gene_total_counts": sub["total_counts"].sum(),
            })
    df = pd.DataFrame(rows).sort_values("gene_total_counts", ascending=False)
    if verbose:
        print(f"{len(df)} genes with {min_iso}-{max_iso} isoforms "
              f"(> {count_floor} counts each)")
    return df


def isoform_variability(adata: sc.AnnData, candidate_genes: pd.DataFrame, *,
                        count_floor: int = 200,
                        weights=(0.4, 0.3, 0.3), verbose: bool = True) -> pd.DataFrame:
    """Per-gene isoform-usage variability score.

    For each gene in ``candidate_genes`` (output of :func:`genes_with_n_isoforms`)
    computes three components and combines them with ``weights``:

    1. CV of total counts across the gene's high-count isoforms,
    2. mean per-cell CV of isoform-to-gene ratios,
    3. normalised Shannon entropy of the isoform count distribution.
    """
    gc = gene_col(adata)
    w_cv, w_cell, w_ent = weights
    results = []

    for _, row in candidate_genes.iterrows():
        gene = row["gene"]
        gene_mask = (adata.var[gc] == gene).values
        gene_sub = adata.var[gene_mask]
        high = gene_sub[gene_sub["total_counts"] > count_floor]
        if len(high) < 2:
            continue

        gene_expr = np.asarray(adata[:, gene_mask].X.sum(axis=1)).flatten()
        iso_exprs = []
        for iso_id in high.index:
            j = np.where(adata.var_names == iso_id)[0][0]
            iso_exprs.append(np.asarray(adata[:, j].X.todense()).flatten())

        counts = high["total_counts"].values
        cv_total = counts.std() / counts.mean() if counts.mean() else 0.0

        cell_cvs = []
        nz = np.where(gene_expr > 0)[0]
        for c in nz:
            ratios = [e[c] / gene_expr[c] for e in iso_exprs]
            if len(ratios) > 1 and np.mean(ratios) > 0:
                cell_cvs.append(np.std(ratios) / np.mean(ratios))
        avg_cell_cv = float(np.mean(cell_cvs)) if cell_cvs else 0.0

        props = counts / counts.sum()
        entropy = -np.sum(props * np.log2(props + 1e-10))
        max_ent = np.log2(len(props))
        norm_ent = entropy / max_ent if max_ent > 0 else 0.0

        results.append({
            "gene": gene,
            "total_isoforms": row["total_isoforms"],
            "high_count_isoforms": len(high),
            "gene_total_counts": row["gene_total_counts"],
            "cv_total_counts": cv_total,
            "avg_cell_cv": avg_cell_cv,
            "normalized_entropy": norm_ent,
            "isoform_ids": list(high.index),
        })

    df = pd.DataFrame(results)
    if len(df):
        df["variability_score"] = (df["cv_total_counts"] * w_cv
                                   + df["avg_cell_cv"] * w_cell
                                   + df["normalized_entropy"] * w_ent)
        df = df.sort_values("variability_score", ascending=False).reset_index(drop=True)
    if verbose:
        print(f"computed variability for {len(df)} genes")
    return df


def isoform_diversity_by_celltype(adata_iso: sc.AnnData, *,
                                  celltype_key: str = "gene_cell_type",
                                  iso_leiden_key: str = "leiden",
                                  verbose: bool = True) -> pd.DataFrame:
    """Isoform-cluster diversity per cell type.

    Counts how many distinct isoform-level Leiden clusters appear within each
    gene-defined cell type, and normalises per 100 cells.
    """
    obs = adata_iso.obs
    rows = []
    for ct, sub in obs.groupby(celltype_key, observed=True):
        n_clusters = sub[iso_leiden_key].nunique()
        n_cells = len(sub)
        rows.append({
            "Cell_Type": ct,
            "n_cells": n_cells,
            "n_isoform_clusters": n_clusters,
            "diversity_score": 100 * n_clusters / n_cells if n_cells else 0.0,
        })
    df = pd.DataFrame(rows).sort_values("diversity_score", ascending=False).reset_index(drop=True)
    if verbose:
        print(df.to_string(index=False, float_format=lambda x: f"{x:,.2f}"))
    return df
