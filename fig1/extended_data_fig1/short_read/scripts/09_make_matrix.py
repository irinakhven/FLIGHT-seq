"""Cell x gene count matrix from the read table, at full depth or at exactly N raw reads per cell.
3' libraries: UMI counts (distinct UMIs per cell and gene). FLASH-seq: read counts (all reads).
Gene = exon assignment (FEATURE exon) or exon first, else intron (FEATURE exonintron).

usage: 09_make_matrix.py DATASET_DIR CELLS.txt KIND DEPTH FEATURE OUT.h5ad      DEPTH 0 = all reads
"""
import sys

import anndata as ad
import numpy as np
import polars as pl
import scipy.sparse as sp

from pipeline_config import CFG

ds, cells_file, kind, depth, feature, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], sys.argv[6]
genes = pl.read_csv(f"{CFG['REF']}/genes.tsv", separator="\t")
G = len(genes)
t = np.load(f"{ds}/table.npz")
cell_all = t["cell"]
sel = np.array([int(x) for x in open(cells_file).read().split()], dtype=np.int64)
lut = np.full(int(max(cell_all.max(), sel.max())) + 1, -1, dtype=np.int32)
lut[sel] = np.arange(len(sel), dtype=np.int32)
dense = lut[cell_all]
keep = np.flatnonzero(dense >= 0)
c = dense[keep]
key = keep.astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15)
key ^= key >> np.uint64(29); key *= np.uint64(0xBF58476D1CE4E5B9); key ^= key >> np.uint64(32)
order = np.lexsort((key, c)); keep = keep[order]; c = c[order]
nc = len(sel)
total = np.bincount(c, minlength=nc)
rank = np.arange(len(c), dtype=np.int64) - np.concatenate([[0], np.cumsum(total)[:-1]])[c]
exon = t["exon"][keep]
g = exon if feature == "exon" else np.where(exon >= 0, exon, t["body"][keep])
m = g >= 0
if depth:
    m &= (rank < depth) & (total >= depth)[c]
ci, gi = c[m].astype(np.int64), g[m].astype(np.int64)
if kind == "3p":
    u = np.unique((ci * G + gi) * (1 << 24) + t["umi"][keep][m])
    cg = u >> 24
    ci, gi = cg // G, cg % G
X = sp.coo_matrix((np.ones(len(ci), dtype=np.float32), (ci, gi)), shape=(nc, G)).tocsr()
a = ad.AnnData(X)
a.obs_names = [str(x) for x in sel]
a.var_names = genes["gene_id"].to_list()
a.var["gene_name"] = genes["gene_name"].to_list(); a.var["gene_type"] = genes["gene_type"].to_list(); a.var["chrom"] = genes["chrom"].to_list()
a.obs["raw_reads"] = total
if depth:
    a = a[total >= depth].copy()
a.write_h5ad(out, compression="gzip")
print(out, a.shape, "median counts", float(np.median(np.asarray(a.X.sum(1)).ravel())))
