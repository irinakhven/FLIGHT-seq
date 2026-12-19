#!/usr/bin/env python3
"""Extract 10x barcodes and UMIs from refined PacBio FLNC reads.

The 1419 library has the dominant refined-read layout

    transcript -- poly(A) -- reverse-complemented 12 nt UMI
               -- reverse-complemented 16 nt cell barcode -- read end

The script converts barcode and UMI back to standard 10x orientation and
matches the barcode to a supplied called-cell list. Exact matches are preferred;
an unambiguous Hamming-distance-one correction is optionally accepted.

The emitted TSV deliberately follows the column convention used by the BD
barcode finder so the same deduplication and matrix scripts can consume it.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Iterable, Optional

import pysam


DNA16 = re.compile(r"^[ACGT]{16}$")
COMP = str.maketrans("ACGT", "TGCA")
BASES = "ACGT"
OUTPUT_COLUMNS = [
    "cell_barcode",
    "umi",
    "barcode_umi",
    "read_name",
    "vb",
    "cls1",
    "cls2",
    "cls3",
    "start_pos",
    "end_pos",
    "total_errors",
    "cls1_errors",
    "cls2_errors",
    "cls3_errors",
    "linker1_errors",
    "linker2_errors",
    "orientation",
    "has_polyt",
    "umi_start",
    "umi_quality",
    "umi_direction",
    "detection_method",
    "source_bam",
]


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMP)[::-1]


def normalize_barcode(value: str) -> Optional[str]:
    barcode = value.strip().strip('"').split("-", 1)[0].upper()
    return barcode if DNA16.fullmatch(barcode) else None


def load_called_cells(path: Path) -> set[str]:
    """Read a one-column list or the first column of a CSV/TSV metadata file."""
    cells: set[str] = set()
    with path.open(newline="") as handle:
        for line in handle:
            if not line.strip():
                continue
            first = re.split(r"[\t,]", line.rstrip("\n"), maxsplit=1)[0]
            barcode = normalize_barcode(first)
            if barcode is not None:
                cells.add(barcode)
    if not cells:
        raise ValueError(f"no 16 nt cell barcodes found in {path}")
    return cells


def open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def validate_called_cells(called: set[str], chemistry_whitelist: Path) -> None:
    """Stream the large 10x whitelist without retaining it in memory."""
    missing = set(called)
    with open_text(chemistry_whitelist) as handle:
        for line in handle:
            barcode = line.strip().upper()
            if barcode in missing:
                missing.remove(barcode)
                if not missing:
                    break
    if missing:
        examples = ", ".join(sorted(missing)[:5])
        raise ValueError(
            f"{len(missing):,}/{len(called):,} called cell barcodes are absent "
            f"from {chemistry_whitelist}; examples: {examples}"
        )


class CalledCellMatcher:
    def __init__(self, cells: set[str], max_errors: int) -> None:
        if max_errors not in (0, 1):
            raise ValueError("max_errors must be 0 or 1")
        self.cells = cells
        self.max_errors = max_errors
        self.one_error: dict[str, Optional[str]] = {}
        if max_errors == 1:
            # Precompute the small called-cell neighbourhood once. This keeps
            # per-read matching O(1), even when several terminal offsets are
            # inspected.
            for barcode in cells:
                chars = list(barcode)
                for index, original in enumerate(chars):
                    for base in BASES:
                        if base == original:
                            continue
                        chars[index] = base
                        neighbour = "".join(chars)
                        previous = self.one_error.get(neighbour)
                        if previous is None and neighbour not in self.one_error:
                            self.one_error[neighbour] = barcode
                        elif previous != barcode:
                            self.one_error[neighbour] = None
                    chars[index] = original

    def match(self, query: str) -> tuple[Optional[str], int, bool]:
        """Return (barcode, errors, ambiguous)."""
        if query in self.cells:
            return query, 0, False
        if self.max_errors == 0 or not DNA16.fullmatch(query):
            return None, 99, False
        if query not in self.one_error:
            return None, 99, False
        match = self.one_error[query]
        if match is None:
            return None, 99, True
        return match, 1, False


def mean_quality(qualities: Optional[Iterable[int]], start: int, end: int) -> float:
    if qualities is None:
        return 0.0
    values = list(qualities)[start:end]
    return round(sum(values) / len(values), 2) if values else 0.0


def homopolymer_run_before(sequence: str, boundary: int, base: str) -> int:
    run = 0
    index = boundary - 1
    while index >= 0 and sequence[index] == base:
        run += 1
        index -= 1
    return run


def homopolymer_run_after(sequence: str, boundary: int, base: str) -> int:
    run = 0
    while boundary + run < len(sequence) and sequence[boundary + run] == base:
        run += 1
    return run


def find_assignment(
    sequence: str,
    qualities,
    matcher: CalledCellMatcher,
    min_polya: int,
    max_terminal_slop: int,
):
    """Find the best supported terminal barcode geometry.

    Refined 1419 reads are overwhelmingly in the terminal-poly(A) orientation.
    The start/poly(T) geometry is included as a conservative orientation guard.
    """
    sequence = sequence.upper()
    candidates = []

    # Dominant layout: poly(A) -- UMI_rc -- BC_rc -- optional terminal slop.
    for tail in range(max_terminal_slop + 1):
        end = len(sequence) - tail
        bc_start = end - 16
        umi_start = bc_start - 12
        if umi_start < min_polya:
            continue
        if homopolymer_run_before(sequence, umi_start, "A") < min_polya:
            continue
        raw_barcode = sequence[bc_start:end]
        raw_umi = sequence[umi_start:bc_start]
        barcode_query = reverse_complement(raw_barcode)
        barcode, errors, ambiguous = matcher.match(barcode_query)
        if ambiguous:
            candidates.append((99, tail, "ambiguous", None))
        elif barcode is not None:
            candidates.append(
                (
                    errors,
                    tail,
                    "terminal_polya_rc",
                    {
                        "barcode": barcode,
                        "umi": reverse_complement(raw_umi),
                        "start": umi_start,
                        "end": end,
                        "errors": errors,
                        "orientation": "reverse_complement",
                        "umi_start": umi_start,
                        "umi_quality": mean_quality(qualities, umi_start, bc_start),
                        "method": "terminal_polya_12umi_16bc",
                    },
                )
            )

    # Orientation guard: optional prefix -- BC -- UMI -- poly(T).
    for prefix in range(max_terminal_slop + 1):
        bc_start = prefix
        umi_start = bc_start + 16
        polyt_start = umi_start + 12
        if polyt_start + min_polya > len(sequence):
            continue
        if homopolymer_run_after(sequence, polyt_start, "T") < min_polya:
            continue
        barcode_query = sequence[bc_start:umi_start]
        barcode, errors, ambiguous = matcher.match(barcode_query)
        if ambiguous:
            candidates.append((99, prefix, "ambiguous", None))
        elif barcode is not None:
            candidates.append(
                (
                    errors,
                    prefix,
                    "leading_polyt_forward",
                    {
                        "barcode": barcode,
                        "umi": sequence[umi_start:polyt_start],
                        "start": bc_start,
                        "end": polyt_start,
                        "errors": errors,
                        "orientation": "forward",
                        "umi_start": umi_start,
                        "umi_quality": mean_quality(qualities, umi_start, polyt_start),
                        "method": "leading_16bc_12umi_polyt",
                    },
                )
            )

    valid = [item for item in candidates if item[3] is not None]
    if not valid:
        return None, any(item[2] == "ambiguous" for item in candidates)
    valid.sort(key=lambda item: (item[0], item[1], item[2]))
    best = valid[0]
    tied_barcodes = {
        item[3]["barcode"]
        for item in valid
        if item[0] == best[0] and item[1] == best[1]
    }
    if len(tied_barcodes) > 1:
        return None, True
    return best[3], False


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Extract called-cell 10x barcode/UMI pairs from refined FLNC reads.",
    )
    parser.add_argument("bam", type=Path, help="refined, unaligned FLNC BAM")
    parser.add_argument("called_cells", type=Path, help="called-cell list or metadata CSV/TSV")
    parser.add_argument("chemistry_whitelist", type=Path, help="matching 10x chemistry whitelist")
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("--stats", type=Path, default=None)
    parser.add_argument("--threads", type=int, default=4, help="BAM decompression threads")
    parser.add_argument("--max-errors", type=int, choices=(0, 1), default=1)
    parser.add_argument("--min-polya", type=int, default=8)
    parser.add_argument("--max-terminal-slop", type=int, default=32)
    parser.add_argument("--source-name", default=None)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    called = load_called_cells(args.called_cells)
    print(f"Loaded {len(called):,} called cell barcodes", flush=True)
    validate_called_cells(called, args.chemistry_whitelist)
    print("All called cells occur in the chemistry whitelist", flush=True)
    matcher = CalledCellMatcher(called, args.max_errors)
    source_name = args.source_name or args.bam.name
    stats = Counter()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(
        str(args.bam), "rb", check_sq=False, threads=max(1, args.threads)
    ) as bam, args.output.open("w", newline="") as destination:
        writer = csv.DictWriter(
            destination, fieldnames=OUTPUT_COLUMNS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for read in bam.fetch(until_eof=True):
            stats["reads_total"] += 1
            sequence = read.query_sequence
            if not sequence:
                stats["reads_without_sequence"] += 1
                continue
            assignment, ambiguous = find_assignment(
                sequence,
                read.query_qualities,
                matcher,
                args.min_polya,
                args.max_terminal_slop,
            )
            if assignment is None:
                stats["reads_ambiguous"] += int(ambiguous)
                stats["reads_no_called_cell_match"] += int(not ambiguous)
                continue
            barcode = assignment["barcode"]
            umi = assignment["umi"]
            stats["reads_assigned"] += 1
            stats[f"barcode_errors_{assignment['errors']}"] += 1
            stats[f"orientation_{assignment['orientation']}"] += 1
            writer.writerow(
                {
                    "cell_barcode": barcode,
                    "umi": umi,
                    "barcode_umi": f"{barcode}|{umi}",
                    "read_name": read.query_name,
                    "vb": "none",
                    "cls1": "",
                    "cls2": "",
                    "cls3": "",
                    "start_pos": assignment["start"],
                    "end_pos": assignment["end"],
                    "total_errors": assignment["errors"],
                    "cls1_errors": "",
                    "cls2_errors": "",
                    "cls3_errors": "",
                    "linker1_errors": "",
                    "linker2_errors": "",
                    "orientation": assignment["orientation"],
                    "has_polyt": True,
                    "umi_start": assignment["umi_start"],
                    "umi_quality": assignment["umi_quality"],
                    "umi_direction": assignment["orientation"],
                    "detection_method": assignment["method"],
                    "source_bam": source_name,
                }
            )

    total = stats["reads_total"]
    assigned = stats["reads_assigned"]
    summary = {
        "bam": str(args.bam),
        "called_cells": str(args.called_cells),
        "chemistry_whitelist": str(args.chemistry_whitelist),
        "called_cell_count": len(called),
        "parameters": {
            "max_errors": args.max_errors,
            "min_polya": args.min_polya,
            "max_terminal_slop": args.max_terminal_slop,
        },
        "counts": dict(sorted(stats.items())),
        "assigned_percent": round(100.0 * assigned / total, 4) if total else 0.0,
    }
    if args.stats is not None:
        args.stats.parent.mkdir(parents=True, exist_ok=True)
        args.stats.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)
    if assigned == 0:
        print("ERROR: no reads were assigned", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
