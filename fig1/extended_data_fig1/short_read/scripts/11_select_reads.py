"""Pick uniquely mapped reads of the listed cells for gene body coverage and write their read names (serials).
A fixed number of reads is drawn at random so every dataset contributes the same amount.

usage: 11_select_reads.py DATASET_DIR CELLS.txt N_READS OUT_NAMES.txt [all|internal|umi]
  internal / umi: FLASH-seq only (reads without / with the 5' UMI)
"""
import sys

import numpy as np

ds, cells_file, n, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
which = sys.argv[5] if len(sys.argv) > 5 else "all"
t = np.load(f"{ds}/table.npz")
cell = t["cell"]
sel = np.array([int(x) for x in open(cells_file).read().split()], dtype=np.int64)
ok = np.zeros(int(max(cell.max(), sel.max())) + 1, dtype=bool); ok[sel] = True
m = ok[cell] & (t["mapcls"] == 2)
if which == "internal":
    m &= t["umi"] < 0
elif which == "umi":
    m &= t["umi"] >= 0
idx = np.flatnonzero(m)
if len(idx) > n:
    idx = np.sort(np.random.default_rng(11).choice(idx, n, replace=False))
block_n, shift = t["block_n"], int(t["shift"])
offsets = np.concatenate([[0], np.cumsum(block_n)[:-1]])
block = np.searchsorted(offsets, idx, side="right") - 1
serial = (block.astype(np.int64) << shift) | (idx - offsets[block])
np.savetxt(out, serial, fmt="%d")
print(ds, which, "available", int(m.sum()), "written", len(idx))
