"""Gene body coverage per transcript (the approach of Picard CollectRnaSeqMetrics: every transcript is scaled to its
own average before averaging, so a few very highly expressed genes cannot set the shape).

For every uniquely mapped read that featureCounts assigned to the exons of gene G, the aligned bases that fall in
the exons of G's canonical transcript are added to that transcript's coverage. Each transcript is then cut into
100 equal steps from the 5' end to the 3' end.

usage: 12_genebody_profile.py DATASET_DIR LABEL        (reads DATASET_DIR/genebody/LABEL.bam, writes LABEL.profile.npz)
"""
import sys
from bisect import bisect_right

import numpy as np
import polars as pl
import pysam

from pipeline_config import CFG

ds, label = sys.argv[1], sys.argv[2]
genes = pl.read_csv(f"{CFG['REF']}/genes.tsv", separator="\t")
gidx = dict(zip(genes["gene_id"].to_list(), genes["idx"].to_list()))
# canonical transcript models
tx = {}  # gene index -> (chrom, strand, exon starts, exon ends, cumulative length before each exon, offset in the big array)
order, off = [], 0
for line in open(f"{CFG['REF']}/canonical_pc.bed12"):
    f = line.split("\t")
    s = int(f[1]); sizes = [int(x) for x in f[10].strip(",").split(",")]; starts = [s + int(x) for x in f[11].strip().strip(",").split(",")]
    ends = [a + b for a, b in zip(starts, sizes)]
    cum = [0]
    for z in sizes[:-1]:
        cum.append(cum[-1] + z)
    L = sum(sizes)
    tx[gidx[f[3]]] = (f[0], f[5], starts, ends, cum, off, L)
    order.append((gidx[f[3]], f[5], off, L)); off += L + 1
diff = np.zeros(off + 1, dtype=np.int32)

t = np.load(f"{ds}/table.npz")
exon = t["exon"]; block_n, shift = t["block_n"], int(t["shift"])
offsets = np.concatenate([[0], np.cumsum(block_n)[:-1]]).tolist(); mask = (1 << shift) - 1
nreads = np.zeros(len(genes), dtype=np.int64)
bam = pysam.AlignmentFile(f"{ds}/genebody/{label}.bam")
for r in bam.fetch(until_eof=True):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    serial = int(r.query_name)
    g = int(exon[offsets[serial >> shift] + (serial & mask)])
    m = tx.get(g)
    if m is None or m[0] != r.reference_name:
        continue
    _, _, es, ee, cum, o, _ = m
    hit = False
    for bs, be in r.get_blocks():
        i = bisect_right(ee, bs)
        while i < len(es) and es[i] < be:
            a, b = max(bs, es[i]), min(be, ee[i])
            diff[o + cum[i] + a - es[i]] += 1
            diff[o + cum[i] + b - es[i]] -= 1
            hit = True
            i += 1
    if hit and not r.is_read2:
        nreads[g] += 1
cov = np.cumsum(diff)
prof = np.zeros((len(order), 100), dtype=np.float32)
for k, (g, strand, o, L) in enumerate(order):
    if L < 300 or nreads[g] == 0:
        continue
    c = cov[o:o + L]
    edges = np.linspace(0, L, 101).astype(np.int64)
    p = np.add.reduceat(c, edges[:-1]) / np.maximum(np.diff(edges), 1)
    prof[k] = p[::-1] if strand == "-" else p
np.savez_compressed(f"{ds}/genebody/{label}.profile.npz", profile=prof, reads=nreads[[g for g, _, _, _ in order]],
                    gene=np.array([g for g, _, _, _ in order]), length=np.array([L for _, _, _, L in order]))
print(ds, label, "transcripts with reads:", int((prof.sum(1) > 0).sum()), "reads used:", int(nreads.sum()))
