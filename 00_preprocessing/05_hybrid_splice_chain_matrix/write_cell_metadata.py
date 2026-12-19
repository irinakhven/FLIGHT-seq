#!/usr/bin/env python3
"""Write matrix-column metadata for sample-prefixed pooled cell IDs."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


FIELDS = [
    "matrix_column", "cell_id", "barcode", "sample_raw", "sample_id",
    "metadata_id", "age_week", "timepoint", "organoid_batch", "condition",
]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cells", required=True, help="matrix *_cells.txt")
    ap.add_argument("--samples", required=True, help="pooled run samples.tsv")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    with open(args.samples, newline="") as fh:
        sample_rows = list(csv.DictReader(fh, delimiter="\t"))
    samples = {row["sample"]: row for row in sample_rows}
    if len(samples) != len(sample_rows):
        raise SystemExit(f"duplicate sample values in {args.samples}")

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    counts: dict[str, int] = {sample: 0 for sample in samples}
    seen: set[str] = set()
    with open(args.cells) as src, out.open("w", newline="") as dst:
        writer = csv.DictWriter(dst, fieldnames=FIELDS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for column, line in enumerate(src, 1):
            cell_id = line.rstrip("\n")
            if not cell_id:
                continue
            if cell_id in seen:
                raise SystemExit(f"duplicate cell ID in {args.cells}: {cell_id}")
            seen.add(cell_id)
            if ":" not in cell_id:
                raise SystemExit(f"cell ID lacks sample prefix: {cell_id}")
            sample_raw, barcode = cell_id.split(":", 1)
            if sample_raw not in samples:
                raise SystemExit(
                    f"cell sample {sample_raw!r} is absent from {args.samples}")
            row = samples[sample_raw]
            metadata_id = row.get("metadata_id", "")
            sample_id = metadata_id.replace("_", "") or sample_raw
            writer.writerow({
                "matrix_column": column,
                "cell_id": cell_id,
                "barcode": barcode,
                "sample_raw": sample_raw,
                "sample_id": sample_id,
                "metadata_id": metadata_id,
                "age_week": row.get("age_week", ""),
                "timepoint": row.get("stage", ""),
                "organoid_batch": row.get("organoid_batch", ""),
                "condition": row.get("condition", ""),
            })
            counts[sample_raw] += 1

    print(f"wrote {len(seen):,} cells to {out}")
    for sample in samples:
        print(f"  {sample}: {counts[sample]:,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
