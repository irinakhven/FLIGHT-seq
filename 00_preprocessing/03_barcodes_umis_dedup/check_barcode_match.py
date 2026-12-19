#!/usr/bin/env python3
"""Pre-flight: do this BAM's read names actually appear in this barcode table?

WHY.  flightcollapse fails within seconds when fewer than half of the BAM's
read names resolve in the barcode/UMI table -- but dedup runs FIRST, and dedup
reads the same table.  On a mismatch the pipeline therefore spends an hour
trimming and another deduplicating before anything notices.  This check costs
a few seconds and is run for every sample before any work starts.

It only ever READS the cached index (`<tsv>.fcidx.none.npz`).  Building one
means a pass over a 13-17 GB table, which is the `index` stage's job, not a
check's, so a missing cache is reported and skipped rather than built.

    check_barcode_match.py --bam aligned.bam --tsv barcodes.tsv [-n 2000]

Exit 0 = matched, 1 = mismatch or unreadable, 2 = skipped (no cached index).
"""
from __future__ import annotations

import argparse
import os
import sys


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("    check")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--tsv", required=True)
    ap.add_argument("-n", "--n-reads", type=int, default=2000)
    ap.add_argument("--min-frac", type=float, default=0.5,
                    help="the same 0.5 gate flightcollapse itself applies")
    ap.add_argument("--label", default="")
    args = ap.parse_args()

    tag = f"{args.label}: " if args.label else ""
    try:
        import pysam
        from flightcollapse.molecules import MoleculeIndex, default_index_path
    except Exception as exc:
        print(f"{tag}SKIP -- cannot import flightcollapse/pysam ({exc})")
        return 2

    idx = default_index_path(args.tsv, "none")
    if not os.path.exists(idx):
        print(f"{tag}SKIP -- no cached index at {idx}; run the `index` stage")
        return 2
    if os.path.getmtime(idx) < os.path.getmtime(args.tsv):
        print(f"{tag}SKIP -- cached index is older than the table; rebuild it")
        return 2

    names = []
    with pysam.AlignmentFile(args.bam, "rb", check_sq=False) as bam:
        for rec in bam:
            if rec.is_secondary or rec.is_supplementary:
                continue
            names.append(rec.query_name)
            if len(names) >= args.n_reads:
                break
    if not names:
        print(f"{tag}FAIL -- no primary reads in {args.bam}")
        return 1

    mi = MoleculeIndex.load(idx)
    cid, _umi = mi.lookup(names)
    from flightcollapse.molecules import NO_CELL
    hit = float((cid != NO_CELL).sum()) / len(names)
    if hit < args.min_frac:
        print(f"{tag}FAIL -- only {hit:.1%} of {len(names):,} BAM read names are "
              f"in the table")
        print(f"    BAM   : {args.bam}")
        print(f"    table : {args.tsv}")
        print(f"    BAM example read name: {names[0]}")
        print(f"    Either the table belongs to a different alignment of this "
              f"sample, or\n    molecules.read_name_normalise needs to be set "
              f"(strip_segment | strip_ccs | zmw).")
        return 1
    print(f"{tag}ok -- {hit:.1%} of {len(names):,} BAM read names resolve")
    return 0


if __name__ == "__main__":
    sys.exit(main())
