#!/usr/bin/env python3
"""Cluster all nuclei of BD-113 and BD-114 together, from the gene counts of the BD Rhapsody pipeline.

Usage : 03_cluster.py [resolution, default 1.5] [input folder, default input/bd_pipe] [output folder, default analysis]
Input : <input folder>/<lib>/{matrix.mtx.gz,features.tsv.gz,barcodes.tsv.gz}  (RSEC molecules per cell)
Output: <output folder>/clustered.h5ad, markers_leiden.csv, qc_per_library.csv

The positions on the tile are not used here: nuclei are clustered by expression only, so the cell
types do not depend on which nuclei could be placed.
"""
import ast
import gzip
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp

W = Path(__file__).resolve().parents[1]
SEED = 0
RESOLUTION = float(sys.argv[1]) if len(sys.argv) > 1 else 1.5
IN = W / (sys.argv[2] if len(sys.argv) > 2 else "input/bd_pipe")
OUT = W / (sys.argv[3] if len(sys.argv) > 3 else "analysis")
OUT.mkdir(parents=True, exist_ok=True)


def rhapsody_index_to_barcode():
    """The BD pipeline names a nucleus by a number. The Trekker pipeline and the long-read tables
    name it by its 27-base barcode. Both functions that translate one into the other are taken,
    unchanged, from the Trekker pipeline (common/fastq_parser.py)."""
    src = (W / "pipeline/common/fastq_parser.py").read_text()
    ns = {}
    for node in ast.parse(src).body:
        if isinstance(node, ast.FunctionDef) and node.name in ("get_rhapsody_keys", "index_to_sequence"):
            exec(compile(ast.Module([node], []), "fastq_parser.py", "exec"), ns)
    keys = ns["get_rhapsody_keys"]()
    return lambda idx: ns["index_to_sequence"](idx, *keys)[1]


def load(lib):
    d = IN / lib
    m = scipy.io.mmread(str(d / "matrix.mtx.gz")).T.tocsr().astype(np.float32)  # nuclei x genes
    feats = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None, names=["gene_id", "symbol", "type"])
    with gzip.open(d / "barcodes.tsv.gz", "rt") as fh:
        idx = [l.strip() for l in fh]
    to_bc = rhapsody_index_to_barcode()
    a = ad.AnnData(m)
    a.var_names = feats["gene_id"].values
    a.var["symbol"] = feats["symbol"].values
    a.obs["library"] = lib
    a.obs["bd_cell_index"] = idx
    a.obs["barcode"] = [to_bc(i) for i in idx]
    a.obs_names = [f"{lib}_{b}" for b in a.obs["barcode"]]
    return a


libs = [load("BD113"), load("BD114")]
adata = ad.concat(libs, join="outer", merge="first")
adata.var["symbol"] = pd.concat([l.var["symbol"] for l in libs]).groupby(level=0).first().reindex(adata.var_names).values
adata.X = sp.csr_matrix(adata.X)
adata.layers["counts"] = adata.X.copy()

sym = adata.var["symbol"].astype(str)
adata.var["mt"] = sym.str.startswith("mt-").values
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=[20], log1p=False, inplace=True)

# doublet score, per library, on raw counts
adata.obs["doublet_score"] = np.nan
adata.obs["predicted_doublet"] = False
for lib in adata.obs["library"].unique():
    sub = adata[adata.obs["library"] == lib].copy()
    sc.pp.scrublet(sub, random_state=SEED)
    adata.obs.loc[sub.obs_names, "doublet_score"] = sub.obs["doublet_score"].values
    adata.obs.loc[sub.obs_names, "predicted_doublet"] = sub.obs["predicted_doublet"].values

qc = adata.obs.groupby("library", observed=True).agg(
    nuclei=("total_counts", "size"), median_molecules=("total_counts", "median"),
    median_genes=("n_genes_by_counts", "median"), median_pct_mt=("pct_counts_mt", "median"),
    predicted_doublets=("predicted_doublet", "sum"))
qc.to_csv(OUT / "qc_per_library.csv")
print(qc)

sc.pp.filter_genes(adata, min_cells=10)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat_v3", layer="counts", batch_key="library")
hv = adata[:, adata.var["highly_variable"]].copy()
sc.pp.scale(hv, max_value=10)
sc.tl.pca(hv, n_comps=50, random_state=SEED)
adata.obsm["X_pca"] = hv.obsm["X_pca"]
del hv
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=40, random_state=SEED)
sc.tl.umap(adata, random_state=SEED)
sc.tl.leiden(adata, resolution=RESOLUTION, flavor="igraph", n_iterations=2, random_state=SEED, key_added="leiden")
print(adata.obs["leiden"].value_counts().head(60))

sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", tie_correct=True, pts=True)
res = sc.get.rank_genes_groups_df(adata, group=None)
res["symbol"] = adata.var["symbol"].reindex(res["names"]).values
res = res[(res["logfoldchanges"] > 1) & (res["pvals_adj"] < 0.01) & (res["pct_nz_group"] > 0.2)]
res.groupby("group", observed=True).head(40).to_csv(OUT / "markers_leiden.csv", index=False)

adata.write_h5ad(OUT / "clustered.h5ad", compression="gzip")
print("written", adata.shape)
