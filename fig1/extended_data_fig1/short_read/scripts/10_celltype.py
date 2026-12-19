"""Broad retinal cell class per cell, from marker genes, the same way for every library.
Steps (scanpy): normalise to 10,000 counts, log1p, 3,000 variable genes, PCA, neighbours, Leiden clusters;
score each marker set (sc.tl.score_genes); every cluster gets the class with the highest mean score.

usage: 10_celltype.py IN.h5ad OUT.csv
"""
import sys

import numpy as np
import pandas as pd
import scanpy as sc

MARKERS = {
    "Rods": ["NRL", "NR2E3", "RHO", "GNAT1", "CNGB1", "SAG", "PDE6B", "GNGT1", "ROM1", "PDE6G"],
    "Cones": ["ARR3", "PDE6H", "GNAT2", "GNGT2", "OPN1SW", "OPN1MW", "OPN1LW", "THRB", "RXRG", "PDE6C"],
    "PR/BC precursors": ["PRDM1", "NEUROD4", "OTX2", "CRX", "NEUROD1", "RCVRN", "ATOH7", "HES6"],
    "Bipolar": ["VSX1", "GRM6", "TRPM1", "CABP5", "GRIK1", "PRKCA", "LHX4", "PCP2", "VSX2", "ISL1"],
    "Muller glia": ["RLBP1", "SLC1A3", "GLUL", "CLU", "DKK3", "VIM", "SOX9", "HES1", "CRYM", "WIF1"],
    "Proliferating": ["MKI67", "TOP2A", "CENPF", "NUSAP1", "UBE2C", "BIRC5"],
    "Amacrine": ["TFAP2A", "TFAP2B", "GAD1", "GAD2", "SLC32A1", "MEIS2", "SLC6A9", "TFAP2C", "PAX6"],
    "Horizontal": ["ONECUT1", "ONECUT2", "ONECUT3", "LHX1", "PROX1", "TMOD1"],
    "RGC": ["POU4F2", "RBPMS", "NEFL", "NEFM", "GAP43", "SNCG", "ELAVL4"],
}
BROAD = {"Rods": "Photoreceptors", "Cones": "Photoreceptors", "PR/BC precursors": "Photoreceptors",
         "Bipolar": "Bipolar", "Muller glia": "Muller glia / progenitors", "Proliferating": "Muller glia / progenitors",
         "Amacrine": "Amacrine / horizontal", "Horizontal": "Amacrine / horizontal",
         # on the 2022 FLASH-seq cells, the cluster that scores highest for the RGC set is the one the paper labelled apoptotic
         "RGC": "Other"}

a = sc.read_h5ad(sys.argv[1])
a.var_names = a.var["gene_name"].astype(str).values
a.var_names_make_unique()
sc.pp.filter_genes(a, min_cells=3)
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
sc.pp.highly_variable_genes(a, n_top_genes=3000)
sc.pp.pca(a, n_comps=30, mask_var="highly_variable")
sc.pp.neighbors(a, n_neighbors=15)
sc.tl.leiden(a, resolution=1.5, flavor="igraph", n_iterations=2, directed=False, random_state=0)
for k, genes in MARKERS.items():
    sc.tl.score_genes(a, [g for g in genes if g in a.var_names], score_name=k, random_state=0)
scores = a.obs[list(MARKERS)].groupby(a.obs["leiden"], observed=True).mean()
cl_class = scores.idxmax(axis=1)
a.obs["cell_class"] = a.obs["leiden"].map(cl_class).astype(str)
a.obs["broad_class"] = a.obs["cell_class"].map(BROAD)
a.obs[["leiden", "cell_class", "broad_class"] + list(MARKERS)].to_csv(sys.argv[2])
print(sys.argv[1], a.n_obs, "cells,", a.obs["leiden"].nunique(), "clusters")
print(a.obs["cell_class"].value_counts().to_string())
