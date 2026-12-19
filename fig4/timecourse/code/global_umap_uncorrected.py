"""Uncorrected UMAP over every QC cell of a grouping (same HVG / PCA / neighbour settings as
lr_isoform_timecourse.py, without Harmony). Writes <GROUP_DIR>/results/umap_uncorrected_all_cells.csv.

    LR_GROUP=std13 python global_umap_uncorrected.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import numpy as np
import pandas as pd

# ============================== CONFIG =======================================
GROUP = os.environ.get("LR_GROUP", "std13")
ROOT = os.environ.get("LR_ROOT", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled")
N_HVG, N_PCS, K, SEED = 2000, 30, 15, 0
# ============================================================================


def main():
    import anndata as ad
    import scanpy as sc
    gd = os.path.join(ROOT, GROUP, "results")
    c = pd.read_csv(os.path.join(gd, "cells.csv.gz"), index_col=0)
    parts = []
    for s in sorted(c["sample"].unique()):
        a = ad.read_h5ad(os.path.join(gd, "cache", f"{s}_gene.h5ad"))
        parts.append(a[c.index[c["sample"] == s]].copy())
    A = ad.concat(parts, join="outer", fill_value=0)
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)
    sc.pp.highly_variable_genes(A, n_top_genes=N_HVG, flavor="seurat")
    A = A[:, A.var.highly_variable.to_numpy(bool)].copy()
    sc.pp.scale(A, max_value=10)
    sc.tl.pca(A, n_comps=N_PCS, svd_solver="randomized", random_state=SEED)
    sc.pp.neighbors(A, n_neighbors=K, n_pcs=N_PCS, random_state=SEED)
    sc.tl.umap(A, random_state=SEED)
    pd.DataFrame(A.obsm["X_umap"], index=A.obs_names, columns=["umap1", "umap2"]).reindex(c.index).to_csv(
        os.path.join(gd, "umap_uncorrected_all_cells.csv"), float_format="%.5g")
    print("->", os.path.join(gd, "umap_uncorrected_all_cells.csv"), A.n_obs)


if __name__ == "__main__":
    main()
