#!/usr/bin/env python3
"""Split canonical sample:barcode cells into per-sample raw-barcode lists."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cells", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    with open(args.samples, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    names = [r["sample"] for r in rows]
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    handles = {s: (out / f"{s}.cells.txt").open("w") for s in names}
    counts = {s: 0 for s in names}
    try:
        with open(args.cells) as fh:
            for line in fh:
                cell = line.rstrip("\n")
                if not cell:
                    continue
                sample, sep, barcode = cell.partition(":")
                if not sep or sample not in handles:
                    raise SystemExit(f"unexpected pooled cell ID: {cell}")
                handles[sample].write(barcode + "\n")
                counts[sample] += 1
    finally:
        for fh in handles.values():
            fh.close()
    for sample in names:
        print(f"{sample}\t{counts[sample]}")
    print(f"total\t{sum(counts.values())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
