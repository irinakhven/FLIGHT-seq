"""Check that selecting reads from the full read table equals downsampling the FASTQ before alignment.

step 'names':   write the read names (serials) of the first DEPTH reads (same pseudo-random order as 07_depth_stats.py)
                of every listed cell with at least DEPTH raw reads
step 'compare': read the featureCounts per-read output of the separately aligned, downsampled FASTQ, count genes per
                cell and compare with the table-based result at the same depth

usage: 13_validate_fastq_downsampling.py names   DATASET_DIR CELLS.txt DEPTH OUT_NAMES
       13_validate_fastq_downsampling.py compare DATASET_DIR CORE_FILE STATS.parquet DEPTH NAMES
"""
import sys

import numpy as np
import polars as pl

step, ds = sys.argv[1], sys.argv[2]
t = np.load(f"{ds}/table.npz")
block_n, shift = t["block_n"], int(t["shift"])
offsets = np.concatenate([[0], np.cumsum(block_n)[:-1]])
if step == "names":
    cells_file, depth, out = sys.argv[3], int(sys.argv[4]), sys.argv[5]
    cell_all = t["cell"]
    sel = np.array([int(x) for x in open(cells_file).read().split()], dtype=np.int64)
    lut = np.full(int(max(cell_all.max(), sel.max())) + 1, -1, dtype=np.int32); lut[sel] = np.arange(len(sel), dtype=np.int32)
    dense = lut[cell_all]
    keep = np.flatnonzero(dense >= 0); c = dense[keep]
    key = keep.astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15)
    key ^= key >> np.uint64(29); key *= np.uint64(0xBF58476D1CE4E5B9); key ^= key >> np.uint64(32)
    order = np.lexsort((key, c)); keep = keep[order]; c = c[order]
    total = np.bincount(c, minlength=len(sel))
    rank = np.arange(len(c), dtype=np.int64) - np.concatenate([[0], np.cumsum(total)[:-1]])[c]
    idx = np.sort(keep[(rank < depth) & (total >= depth)[c]])
    block = np.searchsorted(offsets, idx, side="right") - 1
    np.savetxt(out, (block.astype(np.int64) << shift) | (idx - offsets[block]), fmt="%d")
    print("cells", int((total >= depth).sum()), "reads", len(idx))
else:
    core, stats, depth, names = sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6]
    cell_of = lambda serial: t["cell"][offsets[serial >> shift] + (serial & ((1 << shift) - 1))]
    in_fastq = np.unique(cell_of(np.loadtxt(names, dtype=np.int64)))  # the cells written to the downsampled FASTQ
    df = pl.read_csv(core, separator="\t", has_header=False, new_columns=["serial", "status", "nt", "gene"],
                     schema_overrides={"serial": pl.Int64}).filter(pl.col("status") == "Assigned")
    g = (df.with_columns(pl.Series("cell", cell_of(df["serial"].to_numpy()))).group_by("cell")
         .agg(pl.col("gene").n_unique().alias("genes_fastq"), pl.len().alias("exonic_fastq")))
    ref = pl.read_parquet(stats).filter((pl.col("depth") == depth) & pl.col("cell").is_in(in_fastq.tolist())).select("cell", "genes_exon", "exonic")
    j = ref.join(g, on="cell", how="left").fill_null(0)
    same_g, same_r = int((j["genes_fastq"] == j["genes_exon"]).sum()), int((j["exonic_fastq"] == j["exonic"]).sum())
    import json
    print(json.dumps(dict(depth=depth, cells=j.height, identical_gene_counts=same_g, identical_exonic_read_counts=same_r,
                          median_genes_table=float(j["genes_exon"].median()), median_genes_fastq=float(j["genes_fastq"].median()))))
