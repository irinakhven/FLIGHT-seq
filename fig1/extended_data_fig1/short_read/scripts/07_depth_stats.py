"""Per-cell statistics at fixed numbers of raw reads per cell.

Input: DATASET_DIR/table.npz (one row per raw read, see 05_build_table.py) and a list of cell indices.
For each cell the raw reads are put in one fixed pseudo-random order; smaller depths are nested in larger ones.
  MODE exact: depth N = the first N reads of that order, so every cell contributes exactly N raw reads
              (mapped or not). Cells with fewer than N raw reads are left out at depth N.
  MODE mean:  every cell keeps the same fraction of its reads, chosen so that the mean over the listed cells
              is N raw reads per cell. No cell is left out; cells keep their natural differences in read number.
              FLASH-seq: the table holds at most 250,000 pairs per well, so the share is taken of the well's
              sequenced read pairs (WEIGHTS file), not of the capped number.
Depth 0 in the output means "all reads" (exact mode only).

usage: 07_depth_stats.py DATASET_DIR CELLS.txt KIND OUT.parquet [exact|mean] [WEIGHTS.tsv]     KIND = 3p | flash
  CELLS.txt: one cell index per line (same indexing as table.npz 'cell')
  WEIGHTS.tsv: cell index and sequenced reads of that cell (mean mode; default: reads in the table)
"""
import re
import sys

import numpy as np
import polars as pl

from pipeline_config import CFG

ds, cells_file, kind, out = sys.argv[1:5]
MODE = sys.argv[5] if len(sys.argv) > 5 else "exact"
WEIGHTS = sys.argv[6] if len(sys.argv) > 6 else None
DEPTHS = [1000, 2500, 5000, 7500, 10000, 15000, 20000, 30000, 50000, 75000, 100000, 150000, 250000, 0]
genes = pl.read_csv(f"{CFG['REF']}/genes.tsv", separator="\t")
G = len(genes)
name = genes["gene_name"].to_list()
is_mito = (genes["chrom"] == "chrM").to_numpy()
is_ribo = np.array([bool(re.match(r"^RP[LS](\d+[AXYL]?\d*L?\d*|P\d|A)$", x)) for x in name])
is_pc = (genes["gene_type"] == "protein_coding").to_numpy()
is_lnc = (genes["gene_type"] == "lncRNA").to_numpy()

t = np.load(f"{ds}/table.npz")
cell_all = t["cell"]
sel_cells = np.array([int(x) for x in open(cells_file).read().split()], dtype=np.int64)
lut = np.full(int(max(cell_all.max(), sel_cells.max())) + 1, -1, dtype=np.int32)
lut[sel_cells] = np.arange(len(sel_cells), dtype=np.int32)
dense = lut[cell_all]
keep = np.flatnonzero(dense >= 0)
del cell_all
c = dense[keep]
# fixed pseudo-random key per read (hash of its row number), so the order within a cell does not depend on
# which other cells are in the list
key = keep.astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15)
key ^= key >> np.uint64(29)
key *= np.uint64(0xBF58476D1CE4E5B9)
key ^= key >> np.uint64(32)
order = np.lexsort((key, c))
keep = keep[order]; c = c[order]
del key, order
nc = len(sel_cells)
total = np.bincount(c, minlength=nc)
start = np.concatenate([[0], np.cumsum(total)[:-1]])
rank = np.arange(len(c), dtype=np.int64) - start[c]
umi = t["umi"][keep]; mapcls = t["mapcls"][keep]; exon = t["exon"][keep]; body = t["body"][keep]; amb = t["amb"][keep]
del t, keep
gene_any = np.where(exon >= 0, exon, body)  # exon assignment first, else gene body (intron)


def per_cell(mask_idx, weights=None):
    return np.bincount(c[mask_idx], weights=weights, minlength=nc)


UMI_LEN = (int(umi.max()).bit_length() + 1) // 2


def umi_keep(K, C):
    """K: sorted distinct keys ((cell*G + gene) << 24 | UMI), C: reads per key.
    Returns a mask of keys kept after 1-mismatch UMI correction: within one cell and gene, UMIs that differ
    at a single base are merged into the one with most reads (ties: the first)."""
    keep_ = np.ones(len(K), dtype=bool)
    grp = K >> 24
    multi = np.zeros(len(K), dtype=bool)
    same = grp[1:] == grp[:-1]
    multi[1:] |= same; multi[:-1] |= same
    cand = np.flatnonzero(multi)  # only groups with at least two UMIs can contain neighbours
    if len(cand) == 0:
        return keep_
    Kc, Cc = K[cand], C[cand]
    lose = np.zeros(len(cand), dtype=bool)
    for p in range(UMI_LEN):
        M = Kc & ~(np.int64(3) << np.int64(2 * p))
        o = np.argsort(M, kind="stable")
        Ms, Cs = M[o], Cc[o]
        new = np.ones(len(Ms), dtype=bool); new[1:] = Ms[1:] != Ms[:-1]
        starts = np.flatnonzero(new)
        rid = np.cumsum(new) - 1
        is_max = Cs == np.maximum.reduceat(Cs, starts)[rid]
        im = np.flatnonzero(is_max)
        first = np.ones(len(im), dtype=bool); first[1:] = rid[im][1:] != rid[im][:-1]
        win = np.zeros(len(Ms), dtype=bool); win[im[first]] = True
        lose[o[~win]] = True
    keep_[cand[lose]] = False
    return keep_


if WEIGHTS:
    w_ = dict((int(a), float(b)) for a, b in (l.split() for l in open(WEIGHTS)))
    weight = np.array([w_[int(x)] for x in sel_cells])
else:
    weight = total.astype(float)
rows = []
for d in DEPTHS:
    if d == 0:
        if MODE != "exact":
            continue
        ok = np.ones(nc, dtype=bool); m = np.ones(len(c), dtype=bool)
    elif MODE == "exact":
        ok = total >= d
        if not ok.any():
            continue
        m = (rank < d) & ok[c]
    else:
        target = np.round(d / weight.mean() * weight)
        if d > weight.mean() or (target > total).mean() > 0.01:  # not enough reads in the table for this depth
            continue
        ok = np.ones(nc, dtype=bool)
        m = rank < target[c]
    i = np.flatnonzero(m)
    ci = c[i]; ex = exon[i]; ga = gene_any[i]; mc = mapcls[i]; um = umi[i]
    res = dict(
        reads=np.bincount(ci, minlength=nc),
        unmapped=np.bincount(ci[mc == 0], minlength=nc),
        multimapped=np.bincount(ci[mc == 1], minlength=nc),
        unique=np.bincount(ci[mc == 2], minlength=nc),
        exonic=np.bincount(ci[ex >= 0], minlength=nc),
        intronic=np.bincount(ci[(ex < 0) & (ga >= 0)], minlength=nc),
        ambiguous=np.bincount(ci[(amb[i] == 1) & (ga < 0)], minlength=nc),
    )
    e = ex >= 0
    res["mito_reads_exon"] = np.bincount(ci[e][is_mito[ex[e]]], minlength=nc)
    res["ribo_reads_exon"] = np.bincount(ci[e][is_ribo[ex[e]]], minlength=nc)
    # genes detected: at least one read
    for tag, gsel, gg in (("exon", e, ex), ("exonintron", ga >= 0, ga)):
        cg = np.unique(ci[gsel].astype(np.int64) * G + gg[gsel])
        cc, gi = cg // G, cg % G
        res[f"genes_{tag}"] = np.bincount(cc, minlength=nc)
        res[f"genes_{tag}_pc"] = np.bincount(cc[is_pc[gi]], minlength=nc)
        res[f"genes_{tag}_lnc"] = np.bincount(cc[is_lnc[gi]], minlength=nc)
        res[f"genes_{tag}_nomt_noribo"] = np.bincount(cc[~is_mito[gi] & ~is_ribo[gi]], minlength=nc)
        # UMIs: distinct (gene, UMI) per cell, raw and after 1-mismatch correction.
        # FLASH-seq: only the 5' UMI reads carry a UMI (umi >= 0)
        u = gsel & (um >= 0)
        K, C = np.unique(((ci[u].astype(np.int64) * G + gg[u]) << 24) | um[u], return_counts=True)
        kc, kg = (K >> 24) // G, (K >> 24) % G
        kk = umi_keep(K, C)
        res[f"umis_{tag}_raw"] = np.bincount(kc, minlength=nc)
        res[f"umis_{tag}"] = np.bincount(kc[kk], minlength=nc)
        res[f"umi_reads_{tag}"] = np.bincount(ci[u], minlength=nc)
        res[f"mito_umis_{tag}"] = np.bincount(kc[kk & is_mito[kg]], minlength=nc)
        res[f"ribo_umis_{tag}"] = np.bincount(kc[kk & is_ribo[kg]], minlength=nc)
    df = pl.DataFrame({k: v[ok] for k, v in res.items()}).with_columns(
        pl.Series("cell", sel_cells[ok]), pl.lit(d).alias("depth"), pl.lit(MODE).alias("mode"), pl.Series("total_reads", total[ok]))
    rows.append(df)
    print(d, int(ok.sum()), "cells; median genes exon", float(np.median(res["genes_exon"][ok])), flush=True)
pl.concat(rows).write_parquet(out)
