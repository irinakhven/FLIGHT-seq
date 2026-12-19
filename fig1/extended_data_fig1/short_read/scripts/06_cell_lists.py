"""Called cells of one library, as indices in the library's own barcode space, written to WORK/LIBRARY/called_cells.txt.
  10x:        Cell Ranger filtered barcodes -> line number in the 10x whitelist
  FLIGHT-seq: BD pipeline putative cells (BD cell index, 1-based) -> (CLS1*384 + CLS2)*384 + CLS3, 0-based
  FLASH-seq:  every well
For the two 2022 libraries the cells kept in the paper (with their cell type labels) are written to paper_cells.csv.
usage: 06_cell_lists.py LIBRARY
"""
import glob
import gzip
import sys

import h5py
import numpy as np
import pandas as pd

from pipeline_config import CFG

ds = sys.argv[1]
W, P22 = CFG["WORK"], CFG["PAPER2022"]


def whitelist(path):
    return {l.split()[0]: i for i, l in enumerate(gzip.open(path, "rt"))}


def filtered(h5):
    return [b.decode().split("-")[0] for b in h5py.File(h5, "r")["matrix/barcodes"][:]]


if ds == "tenx_v3_w18":
    wl = whitelist(CFG["WHITELIST_10X_V3"])
    cells = np.array([wl[b] for b in filtered(f"{P22}/filtered_feature_bc_matrix.h5")])
    t = pd.read_csv(f"{P22}/tenx_w18_processed_meta.csv", index_col=0)
    t["cell"] = [wl[x.split("_")[-1]] for x in t.index]
    t[["cell", "cell_type", "nCount_RNA", "nFeature_RNA", "percent.mito"]].to_csv(f"{W}/{ds}/paper_cells.csv", index=False)
elif ds == "tenx_v4_w20":
    wl = whitelist(CFG["WHITELIST_10X_V4"])
    cells = np.array([wl[b] for b in filtered(f"{CFG['CELLRANGER_1450']}/filtered_feature_bc_matrix.h5")])
elif ds.startswith("flight_174"):
    f = glob.glob(f"{CFG['BD_CALLS']}/BD_174{ds[-1]}Library_*_cells.txt")[0]
    cells = np.array([int(x) for x in open(f).read().split()]) - 1
elif ds == "flash_w18":
    wells = pd.read_csv(f"{W}/{ds}/cells.tsv", sep="\t", header=None, names=["idx", "cell", "r1", "r2"])
    cells = wells["idx"].to_numpy()
    m = pd.read_csv(f"{P22}/flash_all_ssce_coldata.csv", index_col=0)
    idx = wells.set_index("cell")["idx"]
    m["cell"] = [idx[x[1:]] for x in m.index]  # the Seurat object prefixes well names with X
    m[["cell", "cell_type", "nCount_RNA", "nFeature_RNA"]].to_csv(f"{W}/{ds}/paper_cells.csv", index=False)
np.savetxt(f"{W}/{ds}/called_cells.txt", cells, fmt="%d")
print(ds, len(cells), "called cells")
