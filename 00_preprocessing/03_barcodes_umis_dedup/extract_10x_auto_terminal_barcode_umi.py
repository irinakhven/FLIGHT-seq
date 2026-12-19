#!/usr/bin/env python3
"""Call 10x cells from PacBio FLNC reads, then emit barcode/UMI assignments.

The refined reads use the same terminal layout validated for the earlier 1419
retinal-organoid library:

    transcript -- poly(A) -- reverse-complemented 12 nt UMI
               -- reverse-complemented 16 nt 10x barcode -- read end

No matching short-read called-cell lists are available for the PB601 Lib*
libraries.  This program therefore uses two passes.  Pass one counts exact
chemistry-whitelist barcodes and calls the knee of the barcode-rank curve.
Pass two assigns reads to those called cells, accepting an unambiguous
Hamming-distance-one barcode correction.  Exact-count caches make interrupted
runs restartable without repeating pass one.
"""

from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import argparse
import csv
import gzip
import importlib.util
import json
import os
import sys
from collections import Counter
from pathlib import Path
from typing import Optional

import numpy as np
import pysam


BASE_EXTRACTOR = Path(
    f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/"
    "late_organoid_pipeline/extract_10x_terminal_barcode_umi.py"
)


def load_base_extractor():
    spec = importlib.util.spec_from_file_location("tenx_terminal_base", BASE_EXTRACTOR)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot import base extractor: {BASE_EXTRACTOR}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


base = load_base_extractor()


def open_text(path: Path, mode: str = "rt"):
    return gzip.open(path, mode) if ".gz" in path.suffixes else path.open(mode)


def load_whitelist(path: Path) -> set[str]:
    with open_text(path) as handle:
        whitelist = {line.strip().upper() for line in handle if line.strip()}
    invalid = [value for value in whitelist if base.DNA16.fullmatch(value) is None]
    if invalid:
        raise ValueError(f"invalid 16 nt chemistry barcodes in {path}: {invalid[:3]}")
    if not whitelist:
        raise ValueError(f"empty chemistry whitelist: {path}")
    return whitelist


def file_identity(path: Path) -> dict[str, object]:
    stat = path.stat()
    return {
        "path": str(path.resolve()),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def cache_metadata(args: argparse.Namespace) -> dict[str, object]:
    return {
        "bam": file_identity(args.bam),
        "chemistry_whitelist": file_identity(args.chemistry_whitelist),
        "min_polya": args.min_polya,
        "max_terminal_slop": args.max_terminal_slop,
        "max_reads": args.max_reads,
    }


def exact_terminal_barcode(
    sequence: str,
    whitelist: set[str],
    min_polya: int,
    max_terminal_slop: int,
) -> tuple[Optional[str], Optional[str]]:
    """Return the first exact-whitelist barcode and its orientation."""
    sequence = sequence.upper()
    for tail in range(max_terminal_slop + 1):
        end = len(sequence) - tail
        barcode_start = end - 16
        umi_start = barcode_start - 12
        if umi_start < min_polya:
            continue
        if base.homopolymer_run_before(sequence, umi_start, "A") < min_polya:
            continue
        barcode = base.reverse_complement(sequence[barcode_start:end])
        if barcode in whitelist:
            return barcode, "reverse_complement"

    for prefix in range(max_terminal_slop + 1):
        barcode_start = prefix
        umi_start = barcode_start + 16
        polyt_start = umi_start + 12
        if polyt_start + min_polya > len(sequence):
            continue
        if base.homopolymer_run_after(sequence, polyt_start, "T") < min_polya:
            continue
        barcode = sequence[barcode_start:umi_start]
        if barcode in whitelist:
            return barcode, "forward"
    return None, None


def scan_exact_counts(
    args: argparse.Namespace, whitelist: set[str]
) -> tuple[Counter[str], Counter[str]]:
    counts: Counter[str] = Counter()
    stats: Counter[str] = Counter()
    with pysam.AlignmentFile(
        str(args.bam), "rb", check_sq=False, threads=max(1, args.threads)
    ) as bam:
        for read in bam.fetch(until_eof=True):
            stats["reads_total"] += 1
            if args.max_reads and stats["reads_total"] > args.max_reads:
                stats["reads_total"] -= 1
                break
            sequence = read.query_sequence
            if not sequence:
                stats["reads_without_sequence"] += 1
                continue
            barcode, orientation = exact_terminal_barcode(
                sequence,
                whitelist,
                args.min_polya,
                args.max_terminal_slop,
            )
            if barcode is None:
                stats["reads_without_exact_whitelist_barcode"] += 1
            else:
                counts[barcode] += 1
                stats["reads_exact_whitelist_barcode"] += 1
                stats[f"orientation_{orientation}"] += 1
            if stats["reads_total"] % 1_000_000 == 0:
                print(
                    f"pass 1: {stats['reads_total']:,} reads; "
                    f"{stats['reads_exact_whitelist_barcode']:,} exact matches; "
                    f"{len(counts):,} observed barcodes",
                    flush=True,
                )
    return counts, stats


def write_counts_cache(
    path: Path,
    metadata: dict[str, object],
    counts: Counter[str],
    stats: Counter[str],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(f"{path}.partial.{os.getpid()}")
    with open_text(temporary, "wt") as handle:
        handle.write("cell_barcode\tread_count\n")
        for barcode, count in counts.most_common():
            handle.write(f"{barcode}\t{count}\n")
    os.replace(temporary, path)
    meta_path = Path(f"{path}.meta.json")
    meta_tmp = Path(f"{meta_path}.partial.{os.getpid()}")
    payload = {"identity": metadata, "pass1_counts": dict(stats)}
    meta_tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    os.replace(meta_tmp, meta_path)


def load_counts_cache(
    path: Path, metadata: dict[str, object]
) -> Optional[tuple[Counter[str], Counter[str]]]:
    meta_path = Path(f"{path}.meta.json")
    if not path.is_file() or path.stat().st_size == 0 or not meta_path.is_file():
        return None
    payload = json.loads(meta_path.read_text())
    if payload.get("identity") != metadata:
        print(f"Ignoring stale exact-count cache: {path}", flush=True)
        return None
    counts: Counter[str] = Counter()
    with open_text(path) as handle:
        header = next(handle, "").rstrip("\n")
        if header != "cell_barcode\tread_count":
            return None
        for line in handle:
            barcode, count = line.rstrip("\n").split("\t")
            counts[barcode] = int(count)
    stats = Counter(payload.get("pass1_counts") or {})
    print(
        f"Reusing exact-count cache: {path} "
        f"({len(counts):,} observed barcodes)",
        flush=True,
    )
    return counts, stats


def call_cells(
    counts: Counter[str],
    min_cells: int,
    max_cells: int,
    tail_fraction: float,
    tail_min_count: int,
) -> tuple[set[str], int, int, int]:
    ranked = counts.most_common()
    if len(ranked) < min_cells:
        raise ValueError(
            f"only {len(ranked):,} exact barcodes observed; need at least {min_cells:,}"
        )
    values = np.asarray([count for _, count in ranked], dtype=np.float64)
    # Exclude the low-count ambient/error plateau before finding the knee.  A
    # relative floor scales with sequencing depth; five reads protects small
    # pilot runs.  On the remaining log-count curve, the largest positive
    # distance above the endpoint chord is the standard geometric elbow.
    tail_cutoff = max(tail_min_count, int(np.ceil(values[0] * tail_fraction)))
    retained = min(max_cells, int(np.sum(values >= tail_cutoff)))
    if retained < min_cells:
        raise ValueError(
            f"only {retained:,} barcodes remain above the knee-tail cutoff "
            f"{tail_cutoff:,}; need at least {min_cells:,}"
        )
    logs = np.log10(values[:retained])
    normalized_y = (logs - logs[-1]) / (logs[0] - logs[-1])
    normalized_x = np.linspace(0.0, 1.0, retained)
    scores = normalized_y - (1.0 - normalized_x)
    search_start = min_cells - 1
    knee_index = search_start + int(np.argmax(scores[search_start:]))
    threshold = int(values[knee_index])
    called = {barcode for barcode, count in ranked if count >= threshold}
    if not min_cells <= len(called) <= max_cells:
        raise ValueError(
            f"automatic knee called {len(called):,} cells outside allowed range "
            f"{min_cells:,}..{max_cells:,}"
        )
    return called, knee_index + 1, threshold, tail_cutoff


def write_cell_call_outputs(
    args: argparse.Namespace,
    counts: Counter[str],
    called: set[str],
    knee_rank: int,
    threshold: int,
) -> None:
    args.called_cells_out.parent.mkdir(parents=True, exist_ok=True)
    with args.called_cells_out.open("w") as handle:
        for barcode, _ in counts.most_common():
            if barcode in called:
                handle.write(f"{barcode}\n")

    if args.knee_data:
        args.knee_data.parent.mkdir(parents=True, exist_ok=True)
        with open_text(args.knee_data, "wt") as handle:
            handle.write("rank\tcell_barcode\tread_count\tcalled\n")
            for rank, (barcode, count) in enumerate(counts.most_common(), 1):
                handle.write(
                    f"{rank}\t{barcode}\t{count}\t{int(barcode in called)}\n"
                )

    if args.knee_plot:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        values = np.asarray(
            [count for _, count in counts.most_common(100_000)], dtype=float
        )
        ranks = np.arange(1, len(values) + 1)
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.loglog(ranks, values, linewidth=1.2)
        ax.axvline(knee_rank, color="red", linestyle="--", label=f"knee rank {knee_rank:,}")
        ax.axhline(threshold, color="orange", linestyle=":", label=f"threshold {threshold:,}")
        ax.set_xlabel("Barcode rank")
        ax.set_ylabel("Exact-whitelist reads")
        ax.set_title("10x long-read barcode cell calling")
        ax.grid(alpha=0.25)
        ax.legend()
        fig.tight_layout()
        args.knee_plot.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.knee_plot, dpi=220)
        plt.close(fig)


def emit_assignments(
    args: argparse.Namespace, called: set[str]
) -> Counter[str]:
    matcher = base.CalledCellMatcher(called, args.max_errors)
    stats: Counter[str] = Counter()
    source_name = args.source_name or args.bam.name
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(
        str(args.bam), "rb", check_sq=False, threads=max(1, args.threads)
    ) as bam, args.output.open("w", newline="") as destination:
        writer = csv.DictWriter(
            destination,
            fieldnames=base.OUTPUT_COLUMNS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for read in bam.fetch(until_eof=True):
            stats["reads_total"] += 1
            if args.max_reads and stats["reads_total"] > args.max_reads:
                stats["reads_total"] -= 1
                break
            sequence = read.query_sequence
            if not sequence:
                stats["reads_without_sequence"] += 1
                continue
            assignment, ambiguous = base.find_assignment(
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
            if stats["reads_total"] % 1_000_000 == 0:
                print(
                    f"pass 2: {stats['reads_total']:,} reads; "
                    f"{stats['reads_assigned']:,} assigned",
                    flush=True,
                )
    return stats


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Automatically call 10x cells and extract terminal barcode/UMI pairs.",
    )
    parser.add_argument("bam", type=Path, help="refined, unaligned FLNC BAM")
    parser.add_argument("chemistry_whitelist", type=Path)
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("--stats", type=Path, required=True)
    parser.add_argument("--counts-cache", type=Path, required=True)
    parser.add_argument("--called-cells-out", type=Path, required=True)
    parser.add_argument("--knee-data", type=Path, default=None)
    parser.add_argument("--knee-plot", type=Path, default=None)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--max-errors", type=int, choices=(0, 1), default=1)
    parser.add_argument("--min-polya", type=int, default=8)
    parser.add_argument("--max-terminal-slop", type=int, default=32)
    parser.add_argument("--min-called-cells", type=int, default=500)
    parser.add_argument("--max-called-cells", type=int, default=50_000)
    parser.add_argument("--tail-fraction", type=float, default=0.01)
    parser.add_argument("--tail-min-count", type=int, default=5)
    parser.add_argument("--source-name", default=None)
    parser.add_argument("--max-reads", type=int, default=None, help=argparse.SUPPRESS)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    for path in (args.bam, args.chemistry_whitelist):
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(path)
    if args.threads < 1:
        raise ValueError("--threads must be positive")

    print(f"Loading chemistry whitelist: {args.chemistry_whitelist}", flush=True)
    whitelist = load_whitelist(args.chemistry_whitelist)
    print(f"Loaded {len(whitelist):,} valid 16 nt barcodes", flush=True)
    identity = cache_metadata(args)
    cached = load_counts_cache(args.counts_cache, identity)
    if cached is None:
        print("Pass 1/2: counting exact-whitelist terminal barcodes", flush=True)
        counts, pass1_stats = scan_exact_counts(args, whitelist)
        write_counts_cache(args.counts_cache, identity, counts, pass1_stats)
    else:
        counts, pass1_stats = cached

    called, knee_rank, threshold, tail_cutoff = call_cells(
        counts,
        args.min_called_cells,
        args.max_called_cells,
        args.tail_fraction,
        args.tail_min_count,
    )
    print(
        f"Called {len(called):,} cells at rank {knee_rank:,}; "
        f"minimum exact-read count {threshold:,} "
        f"(knee-tail cutoff {tail_cutoff:,})",
        flush=True,
    )
    write_cell_call_outputs(args, counts, called, knee_rank, threshold)

    print("Pass 2/2: assigning exact and unambiguous one-error barcodes", flush=True)
    pass2_stats = emit_assignments(args, called)
    total = pass2_stats["reads_total"]
    assigned = pass2_stats["reads_assigned"]
    summary = {
        "bam": str(args.bam),
        "chemistry_whitelist": str(args.chemistry_whitelist),
        "counts_cache": str(args.counts_cache),
        "called_cells": str(args.called_cells_out),
        "called_cell_count": len(called),
        "cell_call": {
            "method": "log_count_endpoint_chord",
            "knee_rank": knee_rank,
            "minimum_exact_read_count": threshold,
            "tail_cutoff": tail_cutoff,
        },
        "parameters": {
            "max_errors": args.max_errors,
            "min_polya": args.min_polya,
            "max_terminal_slop": args.max_terminal_slop,
        },
        "pass1_counts": dict(pass1_stats),
        "pass2_counts": dict(pass2_stats),
        "assigned_percent": round(100.0 * assigned / total, 4) if total else 0.0,
    }
    args.stats.parent.mkdir(parents=True, exist_ok=True)
    args.stats.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(
        f"Done: {assigned:,}/{total:,} reads assigned "
        f"({summary['assigned_percent']:.2f}%)",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr, flush=True)
        raise
