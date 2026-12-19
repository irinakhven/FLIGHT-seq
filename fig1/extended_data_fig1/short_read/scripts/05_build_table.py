"""Join the per-read gene assignments (featureCounts -R CORE, exon run and gene-body run) with the per-read
side arrays written before alignment (cell, UMI). Output: one row per raw read, as numpy arrays.

  cell     int32   cell index (10x: whitelist line; BD: bead index; FLASH-seq: well number)
  umi      int32   UMI, 2 bits per base (-1: FLASH-seq internal read)
  mapcls   uint8   0 unmapped, 1 multi-mapped, 2 uniquely mapped
  exon     int32   gene index if assigned to exons of one gene, else -1
  body     int32   gene index if assigned to one gene body (exon or intron), else -1
  amb      uint8   1 if uniquely mapped but ambiguous between genes in the exon run
  block_n, shift   layout of the serial numbers used as read names (to go back from a row to a read name)

usage: 05_build_table.py DATASET_DIR KIND     KIND = 3p (blocks = tag/chunk*.npy, shift 28) or flash (blocks = wells, shift 20)
"""
import glob
import json
import sys

import numpy as np
import polars as pl

from pipeline_config import CFG

ds, kind = sys.argv[1], sys.argv[2]
GTF_GENES = f"{CFG['REF']}/genes.tsv"
genes = pl.read_csv(GTF_GENES, separator="\t")
gid2idx = dict(zip(genes["gene_id"].to_list(), genes["idx"].to_list()))
# status codes, ordered from most to least informative (a pair with one unmapped mate gets two lines)
CODE = {"Assigned": 0, "Unassigned_Ambiguity": 1, "Unassigned_MultiMapping": 2, "Unassigned_Overlapping_Length": 3,
        "Unassigned_NoFeatures": 5, "Unassigned_Unmapped": 6}  # anything else: 4

if kind == "3p":
    shift = 28
    chunks = sorted(glob.glob(f"{ds}/tag/chunk*.cell.npy"), key=lambda p: int(p.split("chunk")[-1].split(".")[0]))
    cells = [np.load(p) for p in chunks]
    umis = [np.load(p.replace(".cell.npy", ".umi.npy")) for p in chunks]
    block_n = np.array([len(c) for c in cells], dtype=np.int64)
    cell = np.concatenate(cells); umi = np.concatenate(umis)
    del cells, umis
else:
    shift = 20
    summ = sorted(json.load(open(f"{ds}/prep/prep_summary.json")), key=lambda r: r["cell_index"])
    block_n = np.array([r["kept_pairs"] for r in summ], dtype=np.int64)
    cell = np.repeat(np.arange(len(summ), dtype=np.int32), block_n)
    umi = np.concatenate([np.load(f"{ds}/prep/cells/{r['cell']}.npz")["umi"] for r in summ])
offsets = np.concatenate([[0], np.cumsum(block_n)[:-1]])
n = int(block_n.sum())
print("reads:", n, flush=True)


def load(run):
    """per read: best status code and gene index of that line"""
    path = glob.glob(f"{ds}/{run}/*.featureCounts")[0]
    df = (pl.scan_csv(path, separator="\t", has_header=False, new_columns=["serial", "status", "nt", "gene"],
                      schema_overrides={"serial": pl.Int64, "status": pl.Categorical, "nt": pl.Int32, "gene": pl.Categorical},
                      null_values=["NA"])
          .select("serial", "status", "gene").collect(engine="streaming"))
    serial = df["serial"].to_numpy()
    idx = offsets[serial >> shift] + (serial & ((1 << shift) - 1))
    del serial
    scats = df["status"].cat.get_categories().to_list()
    st = np.array([CODE.get(s, 4) for s in scats], dtype=np.int8)[df["status"].to_physical().to_numpy()]
    gcats = df["gene"].cat.get_categories().to_list()
    # categories can be shared between the two columns, hence .get()
    glut = np.array([gid2idx.get(g, -1) for g in gcats] + [-1], dtype=np.int32)
    g = glut[df["gene"].to_physical().fill_null(len(gcats)).to_numpy()]
    del df
    names = {v: k for k, v in CODE.items()} | {4: "other"}
    counts = {names[c]: int(k) for c, k in enumerate(np.bincount(st, minlength=7)) if k}
    best = np.full(n, 127, dtype=np.int8)
    gene = np.full(n, -1, dtype=np.int32)
    for code in (6, 5, 4, 3, 2, 1, 0):  # the most informative line is written last
        m = st == code
        best[idx[m]] = code
        gene[idx[m]] = g[m]
    assert (best != 127).all(), "reads missing from the featureCounts output"
    return best, gene, counts


best, gene, counts = load("fc_exon")
mapcls = np.full(n, 2, dtype=np.uint8)
mapcls[best == 6] = 0
mapcls[best == 2] = 1
amb = (best == 1).astype(np.uint8)
exon = np.where(best == 0, gene, -1).astype(np.int32)
summary = {"reads": n, "exon_run_lines": counts,
           "exon_run_reads": {k: int((best == v).sum()) for k, v in list(CODE.items()) + [("other", 4)]}}
del best, gene
best, gene, counts = load("fc_gene")
body = np.where(best == 0, gene, -1).astype(np.int32)
summary["gene_run_lines"] = counts
summary["gene_run_reads"] = {k: int((best == v).sum()) for k, v in list(CODE.items()) + [("other", 4)]}
np.savez(f"{ds}/table.npz", cell=cell, umi=umi, mapcls=mapcls, exon=exon, body=body, amb=amb, block_n=block_n, shift=np.int64(shift))
json.dump(summary, open(f"{ds}/table_summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
