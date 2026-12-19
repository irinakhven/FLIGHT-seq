"""Prepare the raw per-cell FLASH-seq-UMI FASTQs (bcl2fastq output, R1 100 nt + R2 50 nt) for alignment.

Per cell:
  1. count all read pairs; if there are more than CAP, keep a random CAP of them (seeded, uniform);
  2. find 5' UMI reads. Layout seen in the raw reads: the read starts inside the TSO, with 0-23 nt of the
     ISPCR tail (Tn5 cuts inside the ISPCR sequence), then UMI(8) + CTAAC spacer + GGG + cDNA. The motif can
     be in R1 or in R2. The prefix up to and including GGG is cut off and the UMI is stored;
  3. write R1/R2 with a serial number as read name (cell_index * 2^20 + position), plus side arrays
     kind (0 internal, 1 UMI in R1, 2 UMI in R2) and umi (2 bits per base, -1 for internal reads).

usage: 03_prep_flash.py CELLS.tsv OUT_DIR N_PROCESSES     (CELLS.tsv: cell_index, cell_id, R1, R2)
"""
import json
import subprocess
import sys
from multiprocessing import Pool

import numpy as np

CAP = 250_000
ISPCR = "AAGCAGTGGTATCAACGCAGAGT"
MOTIF = "CTAACGGG"
CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
cells_tsv, outdir, nproc = sys.argv[1], sys.argv[2], int(sys.argv[3])


def find_umi(s):
    """Return (umi, cut) if s starts with [ISPCR tail][UMI8]CTAACGGG, else None."""
    i = s.find(MOTIF, 8, 39)  # motif start between index 8 and 31
    while i >= 0:
        p = i - 8
        if p <= 23 and (p == 0 or sum(a != b for a, b in zip(s[:p], ISPCR[23 - p:])) <= (1 if p >= 6 else 0)):
            return s[p:i], i + 8
        i = s.find(MOTIF, i + 1, 39)
    for p in range(2, 24):  # one sequencing error inside the motif: needs an exact ISPCR tail in front
        if s[:p] == ISPCR[23 - p:] and sum(a != b for a, b in zip(s[p + 8:p + 16], MOTIF)) == 1:
            return s[p:p + 8], p + 16
    return None


def umi_int(u):
    v = 0
    for ch in u:
        c = CODE.get(ch)
        if c is None:
            return -1
        v = (v << 2) | c
    return v


def lines(path):
    p = subprocess.Popen(["pigz", "-dc", path], stdout=subprocess.PIPE, text=True, bufsize=1 << 22)
    return p.stdout.read().split("\n")


def one(row):
    ci, cid, f1, f2 = row
    ci = int(ci)
    l1, l2 = lines(f1), lines(f2)
    n = len(l1) // 4
    assert len(l2) // 4 == n, cid
    if n > CAP:
        keep = np.sort(np.random.default_rng(1000 + ci).choice(n, CAP, replace=False))
    else:
        keep = np.arange(n)
    kind = np.zeros(len(keep), dtype=np.int8)
    umi = np.full(len(keep), -1, dtype=np.int32)
    base = ci << 20
    o1, o2 = [], []
    for k, j in enumerate(keep.tolist()):
        s1, q1, s2, q2 = l1[4 * j + 1], l1[4 * j + 3], l2[4 * j + 1], l2[4 * j + 3]
        r = find_umi(s1)
        if r is not None:
            kind[k] = 1; umi[k] = umi_int(r[0])
            s1, q1 = s1[r[1]:] or "N", q1[r[1]:] or "#"
        else:
            r = find_umi(s2)
            if r is not None:
                kind[k] = 2; umi[k] = umi_int(r[0])
                s2, q2 = s2[r[1]:] or "N", q2[r[1]:] or "#"
        o1.append(f"@{base + k}\n{s1}\n+\n{q1}\n")
        o2.append(f"@{base + k}\n{s2}\n+\n{q2}\n")
    for tag, o in (("R1", o1), ("R2", o2)):
        p = subprocess.Popen(f"pigz -1 -p 2 > {outdir}/cells/{cid}_{tag}.fq.gz", shell=True, stdin=subprocess.PIPE, text=True)
        p.stdin.write("".join(o)); p.stdin.close(); p.wait()
    np.savez(f"{outdir}/cells/{cid}.npz", kind=kind, umi=umi)
    return dict(cell_index=ci, cell=cid, raw_pairs=n, kept_pairs=len(keep),
                umi_in_r1=int((kind == 1).sum()), umi_in_r2=int((kind == 2).sum()))


if __name__ == "__main__":
    rows = [l.split() for l in open(cells_tsv) if l.strip()]
    with Pool(nproc) as pool:
        res = pool.map(one, rows, chunksize=4)
    json.dump(res, open(f"{outdir}/prep_summary.json", "w"))
    # sequenced read pairs per well: the weights of the same-mean-depth downsampling (07_depth_stats.py, mode mean)
    open(f"{outdir}/../raw_pairs.tsv", "w").write("".join(f"{r['cell_index']}\t{r['raw_pairs']}\n" for r in res))
    print(len(res), "cells;", sum(r["raw_pairs"] for r in res), "raw pairs;", sum(r["kept_pairs"] for r in res), "kept")
