#!/usr/bin/env python3
"""Write the primary SIRV alignments admitted by the shared 0.90/0.95 gate."""

from __future__ import annotations

import argparse
import json

import pysam


def identity(read: pysam.AlignedSegment) -> float:
    """Match the FlightCollapse/Iso-Seq denominator: aligned M/I/D/=/X bases."""
    denominator = sum(
        length for operation, length in (read.cigartuples or [])
        if operation in {0, 1, 2, 7, 8}
    )
    if not denominator:
        return 0.0
    nm = read.get_tag("NM") if read.has_tag("NM") else denominator
    return 1.0 - nm / denominator


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--min-coverage", type=float, default=0.90)
    parser.add_argument("--min-identity", type=float, default=0.95)
    args = parser.parse_args()

    counts = {
        "records_total": 0,
        "primary_mapped": 0,
        "admitted": 0,
        "rejected_coverage": 0,
        "rejected_identity": 0,
    }
    names = set()
    with pysam.AlignmentFile(args.input, "rb") as source:
        with pysam.AlignmentFile(args.output, "wb", header=source.header) as sink:
            for read in source.fetch(until_eof=True):
                counts["records_total"] += 1
                if read.is_unmapped or read.is_secondary or read.is_supplementary:
                    continue
                counts["primary_mapped"] += 1
                query_length = read.query_length or 0
                coverage = (read.query_alignment_length or 0) / query_length if query_length else 0.0
                if coverage < args.min_coverage:
                    counts["rejected_coverage"] += 1
                    continue
                if identity(read) < args.min_identity:
                    counts["rejected_identity"] += 1
                    continue
                if read.query_name in names:
                    raise RuntimeError(f"duplicate admitted primary read: {read.query_name}")
                names.add(read.query_name)
                counts["admitted"] += 1
                sink.write(read)

    counts["unique_admitted_read_names"] = len(names)
    counts["min_coverage"] = args.min_coverage
    counts["min_identity"] = args.min_identity
    with open(args.summary, "w") as handle:
        json.dump(counts, handle, indent=2, sort_keys=True)
        handle.write("\n")


if __name__ == "__main__":
    main()
