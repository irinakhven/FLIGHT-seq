#!/usr/bin/env python3
"""
cmp03_qc.py — per-cell QC of 10x-PacBio vs FLIGHT-seq after cell calling,
raw and at matched depth.

Depth differs between libraries (10x ~11k UMI/cell, FLIGHT-seq 3-10k), and
genes/isoforms per cell rise with depth, so every count is also reported after
multinomial downsampling of each cell to fixed UMI totals (bd_retorg.downsample,
the short-read QC routine). Gene and isoform matrices are downsampled separately.

Per cell (qc/cell_qc.csv.gz):
  gene_umi, n_genes, iso_umi, n_isoforms, pct_mt, pct_ribo, cell type label
  iso_per_gene        isoforms detected / genes with >= 1 detected isoform
  frac_umi_exact      expected share of the cell's isoform UMIs that came from
                      reads with an exact GENCODE splice-chain (fsm_exact) or
                      mono-exon match — per-isoform read shares from
                      *_gencode_isoform_reason_counts.tsv, weighted by the
                      cell's UMIs (the builder does not write reasons per cell)
  frac_umi_bestmatch  same, for the bestmatch fallback
  genes_at_<D>, isoforms_at_<D>, iso_per_gene_at_<D>   after downsampling to D
                      (NaN when the cell has fewer than D UMIs)

Per sample (qc/sample_qc.csv): medians of the above, plus features detected in
a matched pseudo-library (MATCH_CELLS cells, each downsampled to MATCH_DEPTH).
Saturation curves: qc/saturation.csv (median genes/isoforms per cell vs D).

    python cmp03_qc.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp

# =============================================================================
# CONFIG
# =============================================================================
OUT_DIR = os.environ.get("CMP_OUT", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_embedding_explorer/tenx_vs_flight")
BD_RETORG_DIR = os.environ.get("BD_RETORG_DIR", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis")
DEPTHS = [500, 1000, 2000, 3000, 5000, 8000]   # per-cell UMI targets
MATCH_DEPTH = 3000                             # the matched-depth headline
MATCH_CELLS = 1000                             # pseudo-library size
MIN_CELLS_DETECTED = 10                        # feature "detected" in the pseudo-library
SEED = 0
EXACT_REASONS = ["fsm_exact", "monoexon"]
BESTMATCH_REASONS = ["fb_bestmatch"]

# =============================================================================
sys.path.insert(0, BD_RETORG_DIR)
from bd_retorg.downsample import downsample_to_target   # noqa: E402


def samples_and_platform():
    f = pd.read_csv(os.path.join(OUT_DIR, "cmp_sample_factors.csv"), index_col=0)
    return list(f.index), f["platform"].to_dict()


def reason_shares(s, iso_ids):
    r = pd.read_csv(os.path.join(OUT_DIR, "assignment", f"{s}_gencode_isoform_reason_counts.tsv"),
                    sep="\t", index_col=0)
    r = r.reindex(iso_ids).fillna(0)
    tot = r["total"].replace(0, np.nan)
    ex = (r[EXACT_REASONS].sum(1) / tot).fillna(0).to_numpy()
    bm = (r[BESTMATCH_REASONS].sum(1) / tot).fillna(0).to_numpy()
    return ex, bm


def gene_indicator(genes):
    codes, uniq = pd.factorize(pd.Series(genes).fillna("NA").astype(str))
    return sp.csr_matrix((np.ones(len(codes), np.float32), (np.arange(len(codes)), codes)),
                         shape=(len(codes), len(uniq)))


def per_cell_iso_per_gene(X, G):
    B = (X > 0).astype(np.float32)
    n_iso = np.asarray(B.sum(1)).ravel()
    n_gen = np.asarray(((B @ G) > 0).sum(1)).ravel()
    return n_iso, n_gen, np.where(n_gen > 0, n_iso / np.maximum(n_gen, 1), np.nan)


def process(s, platform, labels):
    import anndata as ad
    g = ad.read_h5ad(os.path.join(OUT_DIR, "cells", f"{s}_gene.h5ad"))
    i = ad.read_h5ad(os.path.join(OUT_DIR, "cells", f"{s}_iso.h5ad"))
    assert (g.obs_names == i.obs_names).all()
    Xg = sp.csr_matrix(g.X)
    Xi = sp.csr_matrix(i.X)
    G = gene_indicator(i.var["associated_gene"].values)
    ex, bm = reason_shares(s, i.var_names)

    df = pd.DataFrame(index=g.obs_names)
    df["sample"], df["platform"] = s, platform
    df["cell_type"] = labels.reindex([f"{s}:{b}" for b in g.obs_names]).values
    df["gene_umi"] = np.asarray(Xg.sum(1)).ravel()
    df["n_genes"] = np.asarray((Xg > 0).sum(1)).ravel()
    df["iso_umi"] = np.asarray(Xi.sum(1)).ravel()
    n_iso, n_gen, ipg = per_cell_iso_per_gene(Xi, G)
    df["n_isoforms"], df["iso_per_gene"] = n_iso, ipg
    df["pct_mt"], df["pct_ribo"] = g.obs["pct_mt"].values, g.obs["pct_ribo"].values
    df["frac_umi_exact"] = (Xi @ ex) / df["iso_umi"].to_numpy()
    df["frac_umi_bestmatch"] = (Xi @ bm) / df["iso_umi"].to_numpy()

    for D in DEPTHS:
        dg, mg = downsample_to_target(Xg, D, seed=SEED)
        di, mi = downsample_to_target(Xi, D, seed=SEED)
        okg = np.asarray(Xg.sum(1)).ravel() >= D
        oki = np.asarray(Xi.sum(1)).ravel() >= D
        df[f"genes_at_{D}"] = np.where(okg, np.asarray((dg > 0).sum(1)).ravel(), np.nan)
        a, _, r = per_cell_iso_per_gene(di, G)
        df[f"isoforms_at_{D}"] = np.where(oki, a, np.nan)
        df[f"iso_per_gene_at_{D}"] = np.where(oki, r, np.nan)

    # matched pseudo-library: MATCH_CELLS cells with >= MATCH_DEPTH on both levels
    rng = np.random.default_rng(SEED)
    ok = np.flatnonzero((df["gene_umi"] >= MATCH_DEPTH) & (df["iso_umi"] >= MATCH_DEPTH))
    pick = np.sort(rng.choice(ok, min(MATCH_CELLS, len(ok)), replace=False))
    dg, _ = downsample_to_target(Xg[pick], MATCH_DEPTH, seed=SEED)
    di, _ = downsample_to_target(Xi[pick], MATCH_DEPTH, seed=SEED)
    det_g = int((np.asarray((dg > 0).sum(0)).ravel() >= MIN_CELLS_DETECTED).sum())
    det_i_mask = np.asarray((di > 0).sum(0)).ravel() >= MIN_CELLS_DETECTED
    det_i = int(det_i_mask.sum())
    # isoforms detected per detected multi-isoform gene, pseudo-library level
    genes_i = pd.Series(i.var["associated_gene"].values)
    per_gene = genes_i[det_i_mask].value_counts()
    summ = dict(sample=s, platform=platform, cells=len(df),
                cells_at_match=len(ok), cells_used_for_pseudolib=len(pick),
                pseudolib_genes_detected=det_g, pseudolib_isoforms_detected=det_i,
                pseudolib_isoforms_per_gene=float(per_gene.mean()),
                pseudolib_isoform_umi_exact=float((di @ ex).sum() / di.sum()),
                pseudolib_isoform_umi_bestmatch=float((di @ bm).sum() / di.sum()))
    med = df.drop(columns=["sample", "platform", "cell_type"]).median()
    summ.update({f"median_{k}": float(v) for k, v in med.items()})
    print(f"{s:7s} {platform:10s} cells {len(df):5d}  med gene UMI {med.gene_umi:7.0f} "
          f"genes {med.n_genes:5.0f}  isoforms {med.n_isoforms:5.0f}  "
          f"@{MATCH_DEPTH}: genes {med[f'genes_at_{MATCH_DEPTH}']:5.0f} "
          f"iso {med[f'isoforms_at_{MATCH_DEPTH}']:5.0f}  exact {med.frac_umi_exact:.2f}")
    return df, summ


def main():
    samples, plat = samples_and_platform()
    emb = pd.read_csv(os.path.join(OUT_DIR, "gene", "joint", "joint_embedding.csv.gz"),
                      index_col=0, usecols=["cell", "cell_type_cluster"])
    labels = emb["cell_type_cluster"]
    cells, rows = [], []
    for s in samples:
        df, summ = process(s, plat[s], labels)
        cells.append(df.assign(barcode=df.index))
        rows.append(summ)
    os.makedirs(os.path.join(OUT_DIR, "qc"), exist_ok=True)
    cells = pd.concat(cells, ignore_index=True)
    cells.to_csv(os.path.join(OUT_DIR, "qc", "cell_qc.csv.gz"), index=False, compression="gzip")
    pd.DataFrame(rows).to_csv(os.path.join(OUT_DIR, "qc", "sample_qc.csv"), index=False)
    sat = []
    for D in DEPTHS:
        m = cells.groupby("sample")[[f"genes_at_{D}", f"isoforms_at_{D}", f"iso_per_gene_at_{D}"]].median()
        n = cells.groupby("sample")[f"isoforms_at_{D}"].count()
        m.columns = ["genes", "isoforms", "iso_per_gene"]
        m["depth"], m["n_cells"] = D, n
        sat.append(m.reset_index())
    sat = pd.concat(sat)
    sat["platform"] = sat["sample"].map(plat)
    sat.to_csv(os.path.join(OUT_DIR, "qc", "saturation.csv"), index=False)


if __name__ == "__main__":
    main()
