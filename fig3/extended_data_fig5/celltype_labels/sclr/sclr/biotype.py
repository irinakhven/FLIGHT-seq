"""
sclr.biotype
============

Transcript-biotype and NMD-vs-protein-coding analysis — the largest analytical
thread in the GENCODE notebook, ported faithfully and grouped here.

Pipeline:

1. :func:`annotate_biotype_supergroup` — collapse fine GENCODE biotypes into
   supergroups (protein_coding, NMD, retained_intron, ...).
2. :func:`biotype_summary` / :func:`per_cell_biotype_fractions` — matrix- and
   cell-level breakdowns.
3. :func:`build_gene_biotype_matrices` — per-biotype (cells x genes) matrices and
   a per-gene summary table with NMD fractions.
4. :func:`find_nmd_biased_genes` / :func:`find_cluster_biased_nmd_genes` — rank
   genes by NMD dominance and test for cluster-specific NMD usage.

Helpers :func:`gene_id_to_name_from_gtf` and :func:`attach_gene_names` recover
gene symbols when the matrix is keyed by gene id.
"""

from __future__ import annotations

import re
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats

from .config import BIOTYPE_SUPERGROUP, CATEGORY_ORDER


def annotate_biotype_supergroup(adata: sc.AnnData, biotype_col: str = None, *,
                                pigeon_biotypes=None, pigeon_classification=None,
                                gencode_gtf=None, min_orf: int = 30,
                                fasta: str = None, matrix_gtf: str = None,
                                nmd_threshold: int = 50,
                                source_col: str = None, verbose: bool = True) -> sc.AnnData:
    """Map a fine per-isoform biotype to a ``biotype_group`` supergroup (in place).

    For a **GENCODE-only** matrix this just maps the ``transcript_type`` column
    through ``BIOTYPE_SUPERGROUP`` (anything unmapped -> ``other``), exactly as
    before.

    For a **hybrid** matrix the GENCODE isoforms keep their ``transcript_type``,
    but the **pigeon isoforms have no biotype of their own** and would otherwise
    all collapse to ``other``. This function fills them in using the pigeon /
    SQANTI3 classification (via :mod:`sclr.pigeon_biotype`), so they map to real
    categories (``protein_coding``, ``NMD``, ``retained_intron``, …) just like
    the GENCODE half.

    The unified fine biotype is stored in ``adata.var['isoform_biotype']`` and the
    supergroup in ``adata.var['biotype_group']``.

    Parameters
    ----------
    biotype_col
        Column holding the GENCODE biotype (default from the dataset schema,
        usually ``transcript_type``).
    pigeon_biotypes
        Optional pre-computed ``{isoform_id: biotype}`` mapping (Series or dict).
        Use this if you've already run :func:`sclr.predict_pigeon_biotypes`.
    pigeon_classification
        Path to the pigeon ``classification.txt``. If given (and
        ``pigeon_biotypes`` is not), biotypes are predicted from it for the
        pigeon isoforms present in the matrix.
    gencode_gtf, min_orf, fasta, matrix_gtf, nmd_threshold
        Passed through to :func:`sclr.predict_pigeon_biotypes` (``gencode_gtf``
        supplies parent-gene biotypes; ``fasta`` + ``matrix_gtf`` are only needed
        when the classification lacks ORF columns).
    source_col
        Column flagging pigeon vs gencode rows (default from the schema,
        usually ``source``).
    """
    info = adata.uns.get("sclr", {})
    if biotype_col is None:
        biotype_col = info.get("biotype_col", "transcript_type")
    if source_col is None:
        source_col = info.get("source_col", "source")

    if biotype_col not in adata.var.columns:
        raise KeyError(
            f"'{biotype_col}' missing from adata.var — set DatasetConfig.biotype_col "
            f"or recover it from your GTF before running biotype analysis."
        )

    # start from the GENCODE biotype column for every isoform
    fine = adata.var[biotype_col].astype("object").copy()

    # ---- hybrid: fill in the pigeon isoforms ----
    hybrid = info.get("kind") == "hybrid" and source_col in adata.var.columns
    if hybrid:
        is_pigeon = (adata.var[source_col].astype(str).str.lower()
                     .str.contains("pigeon", na=False)).values
        n_pigeon = int(is_pigeon.sum())

        if pigeon_biotypes is None and pigeon_classification is not None:
            from .pigeon_biotype import predict_pigeon_biotypes
            pigeon_ids = adata.var_names[is_pigeon]
            pigeon_biotypes = predict_pigeon_biotypes(
                pigeon_classification, gencode_gtf=gencode_gtf, min_orf=min_orf,
                fasta=fasta, matrix_gtf=matrix_gtf, nmd_threshold=nmd_threshold,
                restrict_isoforms=pigeon_ids, verbose=verbose)
        elif pigeon_biotypes is None and n_pigeon:
            # convenience: if the SQANTI columns are already merged into var
            # (some hybrid builders do this), classify straight from var.
            sqanti_cols = {"coding", "predicted_NMD", "subcategory"}
            if sqanti_cols.issubset(adata.var.columns):
                from .pigeon_biotype import predict_pigeon_biotypes
                sub = adata.var.loc[is_pigeon].copy()
                pigeon_biotypes = predict_pigeon_biotypes(
                    sub, gencode_gtf=gencode_gtf, min_orf=min_orf, verbose=verbose)
            elif verbose:
                print(f"[biotype] {n_pigeon:,} pigeon isoforms have no biotype and no "
                      "pigeon_classification/pigeon_biotypes was given — they will map "
                      "to 'other'. Pass pigeon_classification=... to classify them.")

        if pigeon_biotypes is not None:
            bt = (pigeon_biotypes if isinstance(pigeon_biotypes, pd.Series)
                  else pd.Series(pigeon_biotypes))
            mapped = bt.reindex(adata.var_names)            # align to matrix order
            # only overwrite the pigeon rows, and only where we got a value
            take = is_pigeon & mapped.notna().values
            fine.values[take] = mapped.values[take]
            if verbose:
                print(f"[biotype] filled biotype for {int(take.sum()):,} / "
                      f"{n_pigeon:,} pigeon isoforms")

    adata.var["isoform_biotype"] = fine.values
    adata.var["biotype_group"] = fine.map(BIOTYPE_SUPERGROUP).fillna("other").values
    return adata


def biotype_summary(adata: sc.AnnData, verbose: bool = True) -> pd.DataFrame:
    """Per-category table: n isoforms, n detected, total/percent counts, etc."""
    if "biotype_group" not in adata.var.columns:
        annotate_biotype_supergroup(adata)

    var = adata.var.copy()
    if "total_counts" not in var.columns:
        var["total_counts"] = np.asarray(adata.X.sum(axis=0)).flatten()
    if "n_cells" not in var.columns:
        var["n_cells"] = np.asarray((adata.X > 0).sum(axis=0)).flatten()
    var["detected"] = var["n_cells"] > 0

    grand_counts = var["total_counts"].sum()
    grand_isos = len(var)
    rows = []
    for cat in CATEGORY_ORDER:
        sub = var[var["biotype_group"] == cat]
        if len(sub) == 0:
            continue
        rows.append({
            "category": cat,
            "n_isoforms_in_matrix": len(sub),
            "n_isoforms_detected": int(sub["detected"].sum()),
            "total_counts": sub["total_counts"].sum(),
            "pct_of_all_counts": 100 * sub["total_counts"].sum() / grand_counts,
            "pct_of_all_isoforms": 100 * len(sub) / grand_isos,
            "mean_counts_per_iso": sub["total_counts"].mean(),
            "median_n_cells": sub["n_cells"].median(),
        })
    df = pd.DataFrame(rows)
    if verbose:
        print(df.to_string(index=False,
              float_format=lambda x: f"{x:,.2f}" if abs(x) < 1e5 else f"{x:,.0f}"))
    return df


def per_cell_biotype_fractions(adata: sc.AnnData) -> sc.AnnData:
    """Add ``pct_<biotype>`` columns to ``.obs`` (per-cell count fractions)."""
    if "biotype_group" not in adata.var.columns:
        annotate_biotype_supergroup(adata)
    X = adata.X.tocsc() if sparse.issparse(adata.X) else sparse.csc_matrix(adata.X)
    totals = np.asarray(X.sum(axis=1)).flatten()
    safe = np.where(totals > 0, totals, 1)
    for cat in adata.var["biotype_group"].unique():
        idx = np.where(adata.var["biotype_group"].values == cat)[0]
        if len(idx) == 0:
            continue
        cat_counts = np.asarray(X[:, idx].sum(axis=1)).flatten()
        adata.obs[f"pct_{cat}"] = 100 * cat_counts / safe
    return adata


def build_gene_biotype_matrices(adata: sc.AnnData, gene_col: str = None,
                                biotypes=("protein_coding", "NMD", "retained_intron",
                                          "processed_transcript", "lncRNA")):
    """Per-biotype (cells x genes) matrices plus a per-gene summary table.

    Returns ``(gene_index, mats, gene_summary)`` where ``mats[biotype]`` is a
    ``(n_cells, n_genes)`` CSR matrix of summed counts and ``gene_summary`` holds
    per-gene counts, cell counts and NMD fractions.
    """
    if gene_col is None:
        gene_col = adata.uns.get("sclr", {}).get("gene_col", "associated_gene")
    if gene_col not in adata.var.columns:
        raise KeyError(f"{gene_col} missing from adata.var")
    if "biotype_group" not in adata.var.columns:
        annotate_biotype_supergroup(adata)

    X = adata.X.tocsc() if sparse.issparse(adata.X) else sparse.csc_matrix(adata.X)
    var = adata.var
    gene_index = list(pd.unique(var[gene_col].astype(str)))
    gene_to_col = {g: i for i, g in enumerate(gene_index)}
    n_genes = len(gene_index)

    mats, n_iso_per_gene = {}, {}
    for bt in biotypes:
        mask = (var["biotype_group"] == bt).values
        if mask.sum() == 0:
            continue
        sub_X = X[:, mask]
        sub_var = var.loc[mask]
        rows = np.arange(mask.sum())
        cols = sub_var[gene_col].astype(str).map(gene_to_col).values
        agg = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)),
                                shape=(mask.sum(), n_genes))
        mats[bt] = (sub_X @ agg).tocsr()
        n_iso_per_gene[bt] = sub_var.groupby(gene_col, observed=True).size()

    summary = pd.DataFrame(index=gene_index)
    summary.index.name = gene_col
    for bt, mat in mats.items():
        summary[f"counts_{bt}"] = np.asarray(mat.sum(axis=0)).flatten()
        summary[f"n_cells_{bt}"] = np.asarray((mat > 0).sum(axis=0)).flatten()
        summary[f"n_isos_{bt}"] = summary.index.map(n_iso_per_gene[bt]).fillna(0).astype(int)

    summary["counts_total"] = summary.filter(like="counts_").sum(axis=1)
    pc = summary.get("counts_protein_coding", pd.Series(0, index=summary.index))
    nmd = summary.get("counts_NMD", pd.Series(0, index=summary.index))
    summary["nmd_fraction_of_pc_nmd"] = nmd / (pc + nmd).replace(0, np.nan)
    summary["nmd_fraction_of_total"] = nmd / summary["counts_total"].replace(0, np.nan)

    if "gene_name" in var.columns:
        name_map = var.drop_duplicates(gene_col).set_index(gene_col)["gene_name"]
        summary.insert(0, "gene_name", summary.index.map(name_map))
    return gene_index, mats, summary


def find_nmd_biased_genes(gene_summary: pd.DataFrame, min_total_counts: int = 100,
                          min_cells: int = 30, top_n: int = 100, verbose: bool = True):
    """Classify genes into nmd_only / nmd_dominant / pc_dominant_with_nmd."""
    df = gene_summary[
        (gene_summary["counts_total"] >= min_total_counts)
        & (gene_summary.get("n_cells_NMD", 0) >= min_cells)
    ].copy()
    pc = df.get("counts_protein_coding", pd.Series(0, index=df.index))
    df["class"] = np.where(
        pc == 0, "nmd_only",
        np.where(df["nmd_fraction_of_pc_nmd"] >= 0.5, "nmd_dominant",
                 "pc_dominant_with_nmd"))
    nmd_only = df[df["class"] == "nmd_only"].sort_values("counts_NMD", ascending=False)
    nmd_dominant = df[df["class"] == "nmd_dominant"].sort_values(
        "nmd_fraction_of_pc_nmd", ascending=False)
    if verbose:
        print(f"NMD-only genes     : {len(nmd_only):>5}")
        print(f"NMD-dominant genes : {len(nmd_dominant):>5}")
        print(f"PC-dominant w/ NMD : {(df['class'] == 'pc_dominant_with_nmd').sum():>5}")
    return {"nmd_only": nmd_only.head(top_n),
            "nmd_dominant": nmd_dominant.head(top_n),
            "all": df}


def find_cluster_biased_nmd_genes(adata, gene_index, mats, gene_summary,
                                  cluster_key="leiden", min_cells_with_expression=50,
                                  min_cells_per_cluster=10, min_counts_per_gene=100,
                                  top_n=50):
    """Kruskal-Wallis test of per-cell NMD fraction across clusters (BH corrected)."""
    if cluster_key not in adata.obs.columns:
        raise KeyError(f"{cluster_key} not in adata.obs — run clustering first")
    from statsmodels.stats.multitest import multipletests

    eligible = gene_summary[
        (gene_summary.get("counts_protein_coding", 0) > 0)
        & (gene_summary.get("counts_NMD", 0) > 0)
        & (gene_summary["counts_total"] >= min_counts_per_gene)
    ].index.tolist()

    pc_mat, nmd_mat = mats["protein_coding"], mats["NMD"]
    gene_to_col = {g: i for i, g in enumerate(gene_index)}
    clusters = adata.obs[cluster_key].astype(str).values
    uniq = pd.unique(clusters)

    results = []
    for g in eligible:
        gi = gene_to_col[g]
        pc_v = np.asarray(pc_mat[:, gi].todense()).flatten()
        nmd_v = np.asarray(nmd_mat[:, gi].todense()).flatten()
        total = pc_v + nmd_v
        valid = total > 0
        if valid.sum() < min_cells_with_expression:
            continue
        ratio = nmd_v[valid] / total[valid]
        cl = clusters[valid]
        groups = [ratio[cl == c] for c in uniq if (cl == c).sum() >= min_cells_per_cluster]
        if len(groups) < 2:
            continue
        try:
            H, p = stats.kruskal(*groups)
        except ValueError:
            continue
        per_cl = {f"nmd_frac_{c}": float(ratio[cl == c].mean())
                  for c in uniq if (cl == c).sum() >= min_cells_per_cluster}
        results.append({
            "gene_id": g,
            "gene_name": gene_summary.loc[g, "gene_name"] if "gene_name" in gene_summary else g,
            "kruskal_H": H, "kruskal_p": p,
            "n_cells_expressing": int(valid.sum()),
            "overall_nmd_frac": float(gene_summary.loc[g, "nmd_fraction_of_pc_nmd"]),
            "cluster_range": max(per_cl.values()) - min(per_cl.values()),
            **per_cl,
        })
    df = pd.DataFrame(results)
    if len(df) == 0:
        return df
    df["kruskal_q"] = multipletests(df["kruskal_p"], method="fdr_bh")[1]
    return df.sort_values(["kruskal_q", "cluster_range"],
                          ascending=[True, False]).head(top_n)


def gene_id_to_name_from_gtf(gtf_path: str) -> dict:
    """Build a ``{gene_id: gene_name}`` map from a GENCODE/Ensembl GTF."""
    mapping = {}
    pat_id = re.compile(r'gene_id "([^"]+)"')
    pat_nm = re.compile(r'gene_name "([^"]+)"')
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#") or "\tgene\t" not in line:
                continue
            attrs = line.rstrip("\n").split("\t")[8]
            gi, gn = pat_id.search(attrs), pat_nm.search(attrs)
            if gi and gn:
                mapping[gi.group(1)] = gn.group(1)
    return mapping


def attach_gene_names(adata, gene_summary, id2name, gene_col=None, verbose=True):
    """Attach ``gene_name`` to both ``adata.var`` and ``gene_summary`` via ``id2name``."""
    if gene_col is None:
        gene_col = adata.uns.get("sclr", {}).get("gene_col", "gene_id")
    adata.var["gene_name"] = adata.var[gene_col].astype(str).map(id2name)
    if verbose:
        missing = adata.var["gene_name"].isna().sum()
        print(f"adata.var: {missing}/{len(adata.var)} isoforms without gene_name")
    if "gene_name" in gene_summary.columns:
        gene_summary["gene_name"] = gene_summary.index.map(id2name)
    else:
        gene_summary.insert(0, "gene_name", gene_summary.index.map(id2name))
    return adata, gene_summary
