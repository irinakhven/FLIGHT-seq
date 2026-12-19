#!/usr/bin/env python3
"""Threaded terminal soft-clip trimming for an fltnc aligned BAM.

A CLI, threaded reimplementation of ``trim_softclips.py`` (the Downloads
reference copy). The trimming logic below is that script's ``trim_read``
unchanged -- same end assignment, same drop rules, same pysam mutation order --
because the whole point is to reproduce the preprocessing the PB556 organoid
samples already went through, not to improve on it. What is added is a proper
command line, threaded BGZF on both streams, a ``.partial`` output that is
renamed only after validation, and a machine-readable QC table.

WHY THIS RUNS BEFORE DEDUP
--------------------------
The dedup step admits a read on ``aligned_qlen / qlen``. On an untrimmed FLNC
BAM the 3' soft clip holds the barcode, the UMI and the poly(A) -- a mean of
83 bp on BD166b -- so coverage measured against the full query length is low by
construction and a 0.90 gate throws away reads for having a tail. Measured:
trim-then-dedup admitted 66.8M of 76.2M primary reads on BD166b (88%), while
dedup straight off the untrimmed BAM admitted 49.0M of 85.7M on BD144_kin
(57%), with 28.7M rejected as ``reject_low_coverage``. That is a third of the
library lost to a gate that is measuring the adapter.

Trimming does not move ``reference_start`` and does not touch the aligned
blocks, so the founder families and the representative ranking are identical
either way. Only admission changes.

AND WHY THE TRIMMED BAM IS NOT WHAT flightcollapse READS
--------------------------------------------------------
flightcollapse 0.5.0's ``nontemplated`` tier compares each read's terminal
A-run against the genomic A-run underneath it; a trimmed BAM has no terminal
A-run left to compare, and ``gates.measure_polya_tail`` would return zero for
every read. So the trimmed BAM is an input to the dedup DECISION only. The
selected founder read names are then re-materialised from the original
untrimmed alignment, which is what the collapse actually reads.

Usage:
    trim_softclips_fast.py --in aligned.bam --out aligned.softclip_trimmed.bam \\
        --threads 6 [--no-trim-5p] [--qc out.qc.tsv]
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import pysam


def trim_read(read, trim_5p: bool, trim_3p: bool):
    """Trim terminal soft clip(s) in place. ``(modified, n_5p, n_3p)``.

    Unchanged from trim_softclips.py. Two things in here are easy to get wrong
    and are therefore spelled out:

    * Which end is the read's 3' end depends on the strand. The stored record
      is in reference orientation, so on a reverse alignment the LEADING soft
      clip is the read's 3' end. Getting this backwards would strip the TSO
      remnant and keep the poly(A) on half the library.
    * pysam validates the CIGAR against the current query length, so sequence,
      qualities and CIGAR must be assigned in that order. Assigning the CIGAR
      first raises; assigning qualities before the sequence silently drops them
      (setting query_sequence resets query_qualities to None).
    """
    cigar = read.cigartuples
    seq = read.query_sequence
    qual = read.query_qualities
    if not cigar or seq is None:
        return False, 0, 0

    head_is_3p = read.is_reverse

    head_is_sc = cigar[0][0] == 4
    tail_is_sc = cigar[-1][0] == 4
    head_L = cigar[0][1] if head_is_sc else 0
    tail_L = cigar[-1][1] if tail_is_sc else 0

    drop_head = head_is_sc and (
        (head_is_3p and trim_3p) or (not head_is_3p and trim_5p))
    drop_tail = tail_is_sc and (
        (not head_is_3p and trim_3p) or (head_is_3p and trim_5p))

    if not drop_head and not drop_tail:
        return False, 0, 0

    start = head_L if drop_head else 0
    end = len(seq) - tail_L if drop_tail else len(seq)
    new_seq = seq[start:end]
    new_qual = qual[start:end] if qual is not None else None

    new_cigar = list(cigar)
    if drop_tail:
        new_cigar = new_cigar[:-1]
    if drop_head:
        new_cigar = new_cigar[1:]

    read.query_sequence = new_seq
    if new_qual is not None:
        read.query_qualities = new_qual
    read.cigartuples = new_cigar

    trimmed_5p = trimmed_3p = 0
    if drop_head:
        if head_is_3p:
            trimmed_3p += head_L
        else:
            trimmed_5p += head_L
    if drop_tail:
        if head_is_3p:
            trimmed_5p += tail_L
        else:
            trimmed_3p += tail_L
    return True, trimmed_5p, trimmed_3p


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__.split("Usage:")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--in", dest="inp", required=True, help="aligned BAM")
    ap.add_argument("--out", required=True, help="trimmed BAM to write")
    ap.add_argument("--threads", type=int, default=6,
                    help="BGZF threads per stream (read and write get this each)")
    ap.add_argument("--no-trim-5p", action="store_true",
                    help="leave the 5' clip alone. The 3' trim is the one that "
                         "matters (untrimmed poly(A)); the 5' trim is a few bp "
                         "and only squeezes the last of the coverage")
    ap.add_argument("--no-trim-3p", action="store_true")
    ap.add_argument("--progress", type=int, default=1_000_000)
    ap.add_argument("--qc", default=None, help="write a QC TSV here")
    ap.add_argument("--index", action="store_true",
                    help="index the output. Not needed when the next step "
                         "streams it with `samtools view -N`")
    args = ap.parse_args()

    trim_5p = not args.no_trim_5p
    trim_3p = not args.no_trim_3p
    if not trim_5p and not trim_3p:
        raise SystemExit("nothing to do: both 5' and 3' trimming are disabled")

    inp = Path(args.inp)
    out = Path(args.out)
    if not inp.is_file():
        raise SystemExit(f"input not found: {inp}")
    if out.exists():
        raise SystemExit(f"refusing to overwrite: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    # Written under .partial and renamed only once the record counts agree, so
    # an interrupted run leaves something obviously unfinished rather than a
    # truncated BAM that looks complete to the next step.
    partial = Path(str(out) + ".partial")

    print(f"input: {inp}", flush=True)
    print(f"output: {partial}", flush=True)
    print(f"trim_5p={trim_5p} trim_3p={trim_3p} "
          f"BGZF_threads_per_stream={args.threads}", flush=True)

    n_total = n_primary = n_trimmed = 0
    sum_5p = sum_3p = 0
    with pysam.AlignmentFile(str(inp), "rb", check_sq=False,
                             threads=args.threads) as bin_, \
         pysam.AlignmentFile(str(partial), "wb", template=bin_,
                             threads=args.threads) as bout:
        for read in bin_:
            n_total += 1
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                bout.write(read)
            else:
                n_primary += 1
                modified, t5, t3 = trim_read(read, trim_5p, trim_3p)
                if modified:
                    n_trimmed += 1
                    sum_5p += t5
                    sum_3p += t3
                bout.write(read)
            if args.progress and n_total % args.progress == 0:
                print(f"{n_total:,} records processed", flush=True)

    stats = {
        "total_records": n_total,
        "primary_alignments": n_primary,
        "reads_trimmed": n_trimmed,
        "trimmed_fraction": (n_trimmed / n_primary) if n_primary else 0.0,
        "mean_bases_trimmed_5p": (sum_5p / n_trimmed) if n_trimmed else 0.0,
        "mean_bases_trimmed_3p": (sum_3p / n_trimmed) if n_trimmed else 0.0,
        "trim_5p": int(trim_5p),
        "trim_3p": int(trim_3p),
        "bgzf_threads_per_stream": args.threads,
    }
    for k, v in stats.items():
        print(f"{k}\t{v}", flush=True)

    # A BAM that stopped early still opens and still reads; the only cheap
    # check that catches a truncated write is counting what came out.
    n_out = 0
    with pysam.AlignmentFile(str(partial), "rb", check_sq=False,
                             threads=args.threads) as chk:
        for _rec in chk:
            n_out += 1
    if n_out != n_total:
        raise SystemExit(
            f"output holds {n_out:,} records but the input had {n_total:,}; "
            f"leaving {partial} in place for inspection"
        )

    os.replace(partial, out)
    if args.index:
        pysam.index("-@", str(args.threads), str(out))

    if args.qc:
        Path(args.qc).parent.mkdir(parents=True, exist_ok=True)
        with open(args.qc, "w") as fh:
            fh.write("metric\tvalue\n")
            for k, v in stats.items():
                fh.write(f"{k}\t{v}\n")
            fh.write(f"input\t{inp}\n")
            fh.write(f"output\t{out}\n")

    print(f"trimmed BAM completed and validated: {out}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
