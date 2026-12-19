"""
sclr.mane
=========

MANE (Matched Annotation from NCBI and EMBL-EBI) annotation as a downstream
layer on the isoform matrix.

* :func:`annotate_mane` — tag each isoform as MANE Select / Plus Clinical / Not
  MANE by matching version-stripped Ensembl transcript ids.
* :func:`mane_counts_summary` — counts / detection breakdown by MANE status, plus
  the per-gene "what fraction of this gene's counts come from MANE Select" table
  that surfaces non-canonical isoform usage (e.g. the OTX2 finding).

GENCODE-style transcript ids (ENST...) are required for matching.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc

from .config import DEFAULT_MANE_SUMMARY
from .io import gene_col


def annotate_mane(adata: sc.AnnData, mane_summary_path: str = DEFAULT_MANE_SUMMARY,
                  verbose: bool = True) -> sc.AnnData:
    """Annotate ``adata.var`` with MANE status (in place).

    Adds ``mane_status``, ``is_mane_select``, ``is_mane_plus_clinical``,
    ``is_mane`` and ``mane_refseq_nuc``.
    """
    mane = pd.read_csv(mane_summary_path, sep="\t")
    mane["ensembl_unv"] = mane["Ensembl_nuc"].astype(str).str.split(".").str[0]
    lookup_status = dict(zip(mane["ensembl_unv"], mane["MANE_status"]))
    lookup_refseq = dict(zip(mane["ensembl_unv"], mane["RefSeq_nuc"]))

    var_unv = pd.Series(adata.var_names).astype(str).str.split(".").str[0]
    adata.var["mane_status"] = var_unv.map(lookup_status).fillna("Not MANE").values
    adata.var["mane_refseq_nuc"] = var_unv.map(lookup_refseq).fillna("").values
    adata.var["is_mane_select"] = adata.var["mane_status"] == "MANE Select"
    adata.var["is_mane_plus_clinical"] = adata.var["mane_status"] == "MANE Plus Clinical"
    adata.var["is_mane"] = adata.var["is_mane_select"] | adata.var["is_mane_plus_clinical"]

    if verbose:
        n = adata.n_vars
        n_sel = int(adata.var["is_mane_select"].sum())
        n_plc = int(adata.var["is_mane_plus_clinical"].sum())
        print(f"MANE: {n_sel:,} Select ({100*n_sel/n:.2f}%), "
              f"{n_plc:,} Plus Clinical ({100*n_plc/n:.2f}%), "
              f"{n - n_sel - n_plc:,} Not MANE")
    return adata


def mane_counts_summary(adata: sc.AnnData, detection_threshold: int = 0,
                        verbose: bool = True) -> pd.DataFrame:
    """Counts and detection breakdown by MANE status; returns the per-gene table.

    The returned DataFrame is indexed by gene and gives, for genes where a MANE
    Select isoform is detected, the fraction of that gene's counts coming from
    MANE Select (``pct_mane_select``). Low values flag non-canonical usage.
    """
    X = adata.X
    df = adata.var.copy()
    df["total_counts"] = np.asarray(X.sum(axis=0)).flatten()
    df["n_cells"] = np.asarray((X > 0).sum(axis=0)).flatten()
    df["detected"] = df["n_cells"] > detection_threshold
    grand = df["total_counts"].sum()

    if verbose:
        print("Counts by MANE status:")
        for status in ["MANE Select", "MANE Plus Clinical", "Not MANE"]:
            sub = df[df["mane_status"] == status]
            c = sub["total_counts"].sum()
            print(f"  {status:<20} {len(sub):>8,} iso  {c:>14,.0f}  {100*c/grand:5.2f}%")

    gc = gene_col(adata)
    df_g = df[["total_counts", gc, "is_mane_select", "detected"]].copy()
    mane_genes = df_g[(df_g["is_mane_select"]) & (df_g["detected"])][gc].unique()
    sub = df_g[df_g[gc].isin(mane_genes)]
    per_gene = sub.groupby(gc, observed=True).apply(lambda g: pd.Series({
        "mane_select_counts": g.loc[g["is_mane_select"], "total_counts"].sum(),
        "other_counts": g.loc[~g["is_mane_select"], "total_counts"].sum(),
        "gene_total": g["total_counts"].sum(),
    }))
    per_gene["pct_mane_select"] = 100 * per_gene["mane_select_counts"] / per_gene["gene_total"]

    if verbose and len(per_gene):
        print(f"\nGenes with MANE Select detected: {len(per_gene):,}")
        print(f"Median % of gene counts from MANE Select: "
              f"{per_gene['pct_mane_select'].median():.1f}%")
        print(f"MANE Select dominant (>50%): "
              f"{(per_gene['pct_mane_select'] > 50).sum():,} / {len(per_gene):,}")
        print("\nLeast MANE-dominant genes (non-canonical usage):")
        print(per_gene.nsmallest(10, "pct_mane_select").round(2).to_string())
    return per_gene
