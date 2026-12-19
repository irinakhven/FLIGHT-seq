#!/usr/bin/env python3
"""Splice-junction BED from a long-read BAM: the only annotation-free junction
source FLAIR 3 `flair transcriptome` accepts (it refuses to run with neither a
GTF nor a junction file).

BED6: chrom, intron start (0-based), intron end (half-open), name, score = number
of primary reads with that intron, strand = transcript strand (reads are aligned
with minimap2 -uf, so the read orientation is the transcript orientation).
"""
import argparse
from collections import Counter

import pysam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-reads", type=int, default=1, help="write junctions seen in >= N reads")
    a = ap.parse_args()
    junc = Counter()
    with pysam.AlignmentFile(a.bam) as bam:
        for r in bam.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            pos = r.reference_start
            strand = "-" if r.is_reverse else "+"
            for op, n in r.cigartuples or []:
                if op in (0, 2, 7, 8):
                    pos += n
                elif op == 3:
                    junc[(r.reference_name, pos, pos + n, strand)] += 1
                    pos += n
    kept = 0
    with open(a.out, "w") as fh:
        for (c, s, e, st), k in sorted(junc.items()):
            if k >= a.min_reads:
                fh.write(f"{c}\t{s}\t{e}\tlr_junction\t{k}\t{st}\n")
                kept += 1
    print(f"junctions={len(junc)}\twritten={kept}")


if __name__ == "__main__":
    main()
