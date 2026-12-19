#!/usr/bin/env python3
"""Spliced transcript FASTA from a GTF + genome (stdlib + pysam only)."""

import argparse
import re
from collections import defaultdict

import pysam

TID = re.compile(r'transcript_id "([^"]+)"')
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    exons, meta = defaultdict(list), {}
    with open(a.gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] != "exon":
                continue
            m = TID.search(f[8])
            if not m:
                continue
            exons[m.group(1)].append((int(f[3]), int(f[4])))
            meta[m.group(1)] = (f[0], f[6])
    fa = pysam.FastaFile(a.fasta)
    n = 0
    with open(a.out, "w") as out:
        for tid in sorted(exons):
            chrom, strand = meta[tid]
            seq = "".join(fa.fetch(chrom, s - 1, e) for s, e in sorted(exons[tid]))
            if strand == "-":
                seq = seq.translate(COMP)[::-1]
            out.write(f">{tid}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")
            n += 1
    print(f"transcripts={n}")


if __name__ == "__main__":
    main()
