"""Barcode extraction for 3' libraries (10x v3/v4 and BD Rhapsody Enhanced beads, i.e. FLIGHT-seq).

For every read pair: read the cell barcode and UMI from R1, correct the barcode against the whitelist
(exact match, or the only whitelist barcode within one mismatch), and write the cDNA read (R2, cut to
90 nt) to a FASTQ whose read name is a serial number. Cell index and UMI of each written read go to
side arrays (same order as the FASTQ), so nothing has to be parsed back out of read names.

Read pairs without a valid barcode or with an N in the UMI are only counted.

usage: 02_tag_3prime.py CHEM R1.fastq.gz R2.fastq.gz OUT_PREFIX CHUNK_ID WHITELIST...
  CHEM = 10x (16 nt barcode + 12 nt UMI; one whitelist file)
       = bd  ([0-3 nt][CLS1 9]GTGA[CLS2 9]GACA[CLS3 9][UMI 8]; three whitelist files cls1 cls2 cls3)
"""
import gzip
import json
import subprocess
import sys
from array import array

import numpy as np

chem, fq1, fq2, out, chunk = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
wl_files = sys.argv[6:]
CDNA_LEN = 90
SERIAL_BASE = chunk << 28
CODE = {"A": 0, "C": 1, "G": 2, "T": 3}


def umi_int(u):
    v = 0
    for ch in u:
        v = (v << 2) | CODE[ch]
    return v


def read_list(path, col=-1):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return [line.split()[col] for line in fh if line.strip()]


def neighbours(seqs):
    """dict: sequence within one mismatch of exactly one whitelist entry -> index of that entry."""
    exact = {s: i for i, s in enumerate(seqs)}
    near, clash = {}, set()
    for i, s in enumerate(seqs):
        for p in range(len(s)):
            for b in "ACGTN":
                if b == s[p]:
                    continue
                t = s[:p] + b + s[p + 1:]
                if t in exact or t in clash:
                    continue
                if t in near and near[t] != i:
                    del near[t]
                    clash.add(t)
                else:
                    near[t] = i
    return exact, near


if chem == "10x":
    wl = {s: i for i, s in enumerate(read_list(wl_files[0], 0))}

    def parse(s):
        cb, umi = s[:16], s[16:28]
        i = wl.get(cb)
        fixed = 0
        if i is None:
            hit = -1
            for p in range(16):
                for b in "ACGT":
                    if b == cb[p]:
                        continue
                    j = wl.get(cb[:p] + b + cb[p + 1:])
                    if j is not None:
                        if hit >= 0 and hit != j:
                            return None
                        hit = j
            if hit < 0:
                return None
            i, fixed = hit, 1
        return i, umi, fixed

elif chem == "bd":
    (e1, n1), (e2, n2), (e3, n3) = (neighbours(read_list(f)) for f in wl_files)
    N2, N3 = len(e2), len(e3)

    def mm1(a, b):
        return (a[0] != b[0]) + (a[1] != b[1]) + (a[2] != b[2]) + (a[3] != b[3]) <= 1

    def parse(s):
        for d in range(4):
            if mm1(s[d + 9:d + 13], "GTGA") and mm1(s[d + 22:d + 26], "GACA"):
                a, b, c = s[d:d + 9], s[d + 13:d + 22], s[d + 26:d + 35]
                fixed = 0
                i = e1.get(a)
                if i is None:
                    i = n1.get(a); fixed = 1
                j = e2.get(b)
                if j is None:
                    j = n2.get(b); fixed = 1
                k = e3.get(c)
                if k is None:
                    k = n3.get(c); fixed = 1
                if i is None or j is None or k is None:
                    return None
                return (i * N2 + j) * N3 + k, s[d + 35:d + 43], fixed
        return None
else:
    sys.exit("unknown chemistry")

p1 = subprocess.Popen(["pigz", "-dc", fq1], stdout=subprocess.PIPE, text=True, bufsize=1 << 22)
p2 = subprocess.Popen(["pigz", "-dc", fq2], stdout=subprocess.PIPE, text=True, bufsize=1 << 22)
po = subprocess.Popen(f"pigz -1 -p 3 > {out}.fq.gz", shell=True, stdin=subprocess.PIPE, text=True, bufsize=1 << 22)
w = po.stdin.write
cells, umis = array("i"), array("i")
n = n_fixed = n_nobc = n_numi = 0
it1, it2 = iter(p1.stdout), iter(p2.stdout)
for _h1, s1, _p1, _q1, _h2, s2, _p2, q2 in zip(it1, it1, it1, it1, it2, it2, it2, it2):
    n += 1
    r = parse(s1)
    if r is None:
        n_nobc += 1
        continue
    ci, umi, fixed = r
    if "N" in umi or len(umi.strip()) != len(umi) or not umi:
        n_numi += 1
        continue
    w(f"@{SERIAL_BASE + len(cells)}\n{s2[:CDNA_LEN].rstrip()}\n+\n{q2[:CDNA_LEN].rstrip()}\n")
    cells.append(ci)
    umis.append(umi_int(umi))
    n_fixed += fixed
po.stdin.close()
po.wait()
np.save(f"{out}.cell.npy", np.frombuffer(cells, dtype=np.int32))
np.save(f"{out}.umi.npy", np.frombuffer(umis, dtype=np.int32))
json.dump(dict(r1=fq1, chunk=chunk, pairs=n, valid=len(cells), valid_after_correction=n_fixed,
               no_valid_barcode=n_nobc, n_in_umi=n_numi), open(f"{out}.json", "w"), indent=1)
