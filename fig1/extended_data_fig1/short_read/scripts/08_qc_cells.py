"""Uniform cell QC, applied to each library separately, on statistics taken at exactly QC_DEPTH raw reads per cell.
A called cell (or FLASH-seq well) is kept if
  - it has at least QC_DEPTH raw reads,
  - its gene count (exonic reads) is at least half of the library's 90th percentile,
  - its share of reads in exons is at least half of the library's 90th percentile,
  - its mitochondrial share of exonic reads is not more than 3 MADs above the median of the cells that pass
    the two rules above (MAD = median absolute deviation, scaled by 1.4826).
Thresholds relative to the best cells of a library still work when a library holds a large second population
of low-complexity barcodes (the 2022 10x lane), where thresholds around the median do not.

usage: 08_qc_cells.py DATASET [QC_DEPTH]
"""
import json
import sys

import numpy as np
import polars as pl

from pipeline_config import CFG

ds = sys.argv[1]
QC_DEPTH = int(sys.argv[2]) if len(sys.argv) > 2 else 2500
a = pl.read_parquet(f"{CFG['RESULTS']}/{ds}.called.exact.parquet")
n_called = a.filter(pl.col("depth") == 0).height
d = a.filter(pl.col("depth") == QC_DEPTH).with_columns(
    (100 * pl.col("mito_reads_exon") / pl.col("exonic").clip(lower_bound=1)).alias("mito_pct"),
    (100 * pl.col("exonic") / pl.col("reads")).alias("exonic_pct"))
g, ex, mt = d["genes_exon"].to_numpy(), d["exonic_pct"].to_numpy(), d["mito_pct"].to_numpy()
lo_g, lo_ex = 0.5 * np.percentile(g, 90), 0.5 * np.percentile(ex, 90)
f_g, f_ex = g < lo_g, ex < lo_ex
ok = ~(f_g | f_ex)
med = np.median(mt[ok])
hi_mt = med + 3 * 1.4826 * np.median(np.abs(mt[ok] - med))
f_mt = ok & (mt > hi_mt)
keep = ok & ~f_mt
np.savetxt(f"{CFG['WORK']}/{ds}/qc_cells.txt", d["cell"].to_numpy()[keep], fmt="%d")
summ = dict(dataset=ds, qc_depth=QC_DEPTH, called=n_called, with_enough_reads=d.height, kept=int(keep.sum()),
            thresholds=dict(min_genes=round(float(lo_g), 1), min_exonic_pct=round(float(lo_ex), 1), max_mito_pct=round(float(hi_mt), 2)),
            failed=dict(too_few_reads=n_called - d.height, low_genes=int(f_g.sum()), low_exonic=int(f_ex.sum()), high_mito=int(f_mt.sum())))
json.dump(summ, open(f"{CFG['WORK']}/{ds}/qc_summary.json", "w"), indent=1)
print(json.dumps(summ))
