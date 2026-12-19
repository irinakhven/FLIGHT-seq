#!/usr/bin/env python3
"""What fraction of a BAM's reads would survive an alignment-coverage gate?

    python lib/aln_coverage.py --bam x.bam [--max-reads 200000]

WHY THIS IS A PERMANENT TOOL AND NOT A ONE-OFF

`isoseq collapse` admits a read on aligned_qlen/qlen and defaults that to 0.99.
On an untrimmed FLNC BAM the 3' soft clip holds the barcode, the UMI and the
poly(A) -- a median of 101 bp here -- so coverage measured against the full
query length is low by construction and the gate throws away essentially the
whole library for having a tail. It does this silently: collapse exits 0 and
writes an empty GFF.

The first version of the smoke test called that a PASS, because it only checked
the exit code. This script is what the smoke test now runs when the model count
comes back zero, so the next person sees the distribution rather than a guess.

It also prints what each candidate fix would admit, because "trim the reads" and
"lower the threshold" are different edits with different consequences and the
numbers are how you choose between them.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys

CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--max-reads", type=int, default=200_000)
    ap.add_argument("--thresholds", default="0.99 0.95 0.90 0.80 0.50")
    a = ap.parse_args()

    p = subprocess.Popen(
        ["samtools", "view", "-F", "0x904", a.bam],
        stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    rows = []
    for line in p.stdout:
        f = line.rstrip("\n").split("\t", 10)
        if len(f) < 6 or f[5] == "*":
            continue
        ops = [(int(n), o) for n, o in CIG.findall(f[5])]
        if not ops:
            continue
        qaln = sum(n for n, o in ops if o in "MI=X")
        lead = ops[0][0] if ops[0][1] in "SH" else 0
        trail = ops[-1][0] if ops[-1][1] in "SH" else 0
        rev = bool(int(f[1]) & 16)
        # the stored record is in REFERENCE orientation, so on a reverse
        # alignment the LEADING clip is the read's 3' end. Getting this
        # backwards reports the TSO remnant as the poly(A) tail.
        c5, c3 = (trail, lead) if rev else (lead, trail)
        rows.append((qaln, c5, c3))
        if len(rows) >= a.max_reads:
            break
    p.stdout.close()
    p.terminate()

    n = len(rows)
    if not n:
        print("no alignments read", file=sys.stderr)
        return 1

    def as_is(r):     return r[0] / (r[0] + r[1] + r[2])
    def trim3(r):     return r[0] / (r[0] + r[1])
    def trim_both(r): return 1.0

    def pct(fn, t):
        k = sum(1 for r in rows if fn(r) >= t)
        return f"{k:>8,} ({100 * k / n:5.1f}%)"

    print(f"{n:,} alignments from {a.bam}\n")
    print(f"{'min-aln-coverage':>18} {'as-is':>18} {'3p trimmed':>18} {'both trimmed':>18}")
    for t in (float(x) for x in a.thresholds.split()):
        print(f"{t:>18.2f} {pct(as_is, t):>18} {pct(trim3, t):>18} {pct(trim_both, t):>18}")

    med = lambda v: sorted(v)[n // 2]
    p99 = lambda v: sorted(v)[int(0.99 * (n - 1))]
    print()
    print(f"median coverage as-is      : {med([as_is(r) for r in rows]):.4f}")
    print(f"median coverage 3p-trimmed : {med([trim3(r) for r in rows]):.4f}")
    print(f"5' soft clip               : median {med([r[1] for r in rows])} bp, "
          f"p99 {p99([r[1] for r in rows])} bp")
    print(f"3' soft clip               : median {med([r[2] for r in rows])} bp, "
          f"p99 {p99([r[2] for r in rows])} bp")
    print()
    print("READING THIS TABLE")
    print("  'as-is'        the BAM as it stands. If the 0.99 column is near zero,")
    print("                 the gate is measuring the 3' adapter, not the alignment.")
    print("  '3p trimmed'   the barcode/UMI/polyA clip removed, the 5' clip kept, so")
    print("                 the gate still rejects genuinely bad alignments.")
    print("  'both trimmed' coverage becomes 1.0 for every read by construction --")
    print("                 the filter is then a no-op, which is a decision, not a fix.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
