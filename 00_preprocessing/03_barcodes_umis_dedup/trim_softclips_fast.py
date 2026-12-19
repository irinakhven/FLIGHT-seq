#!python
"""CLI and multithreaded-BGZF version of trim_softclips.py.

The per-read trimming logic is intentionally identical to the original custom
script. Only BAM decompression/compression and the interface are changed.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pysam


def trim_read(read, trim_5p: bool = True, trim_3p: bool = True) -> tuple[bool, int, int]:
    """Trim terminal soft clips in place; return modified, 5' bases, 3' bases."""
    cigar = read.cigartuples
    seq = read.query_sequence
    qual = read.query_qualities
    if not cigar or seq is None:
        return False, 0, 0

    head_is_3p = read.is_reverse
    head_is_sc = cigar[0][0] == 4
    tail_is_sc = cigar[-1][0] == 4
    head_len = cigar[0][1] if head_is_sc else 0
    tail_len = cigar[-1][1] if tail_is_sc else 0

    drop_head = head_is_sc and (
        (head_is_3p and trim_3p) or (not head_is_3p and trim_5p)
    )
    drop_tail = tail_is_sc and (
        (not head_is_3p and trim_3p) or (head_is_3p and trim_5p)
    )
    if not drop_head and not drop_tail:
        return False, 0, 0

    start = head_len if drop_head else 0
    end = len(seq) - tail_len if drop_tail else len(seq)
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

    trimmed_5p = 0
    trimmed_3p = 0
    if drop_head:
        if head_is_3p:
            trimmed_3p += head_len
        else:
            trimmed_5p += head_len
    if drop_tail:
        if head_is_3p:
            trimmed_5p += tail_len
        else:
            trimmed_3p += tail_len
    return True, trimmed_5p, trimmed_3p


def process_bam(
    input_bam: str,
    output_bam: str,
    threads: int = 8,
    trim_5p: bool = True,
    trim_3p: bool = True,
    progress: int = 5_000_000,
) -> None:
    input_path = Path(input_bam)
    if not input_path.is_file():
        raise SystemExit(f"Input BAM not found: {input_bam}")
    if Path(output_bam).exists():
        raise SystemExit(f"Refusing to overwrite existing output: {output_bam}")

    io_threads = max(1, int(threads))
    print(f"input: {input_bam}", flush=True)
    print(f"output: {output_bam}", flush=True)
    print(
        f"trim_5p={trim_5p} trim_3p={trim_3p} "
        f"BGZF_threads_per_stream={io_threads}",
        flush=True,
    )

    total = primary = trimmed = 0
    sum_5p = sum_3p = 0
    with pysam.AlignmentFile(
        input_bam, "rb", check_sq=False, threads=io_threads
    ) as source, pysam.AlignmentFile(
        output_bam, "wb", template=source, threads=io_threads
    ) as destination:
        for read in source:
            total += 1
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                destination.write(read)
                continue
            primary += 1
            modified, bases_5p, bases_3p = trim_read(read, trim_5p, trim_3p)
            if modified:
                trimmed += 1
                sum_5p += bases_5p
                sum_3p += bases_3p
            destination.write(read)
            if progress > 0 and total % progress == 0:
                print(f"{total:,} records processed", flush=True)

    print(f"total_records\t{total}", flush=True)
    print(f"primary_alignments\t{primary}", flush=True)
    print(f"reads_trimmed\t{trimmed}", flush=True)
    print(f"trimmed_fraction\t{trimmed / max(1, primary):.8f}", flush=True)
    print(f"mean_bases_trimmed_5p\t{sum_5p / max(1, trimmed):.4f}", flush=True)
    print(f"mean_bases_trimmed_3p\t{sum_3p / max(1, trimmed):.4f}", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Trim terminal soft clips with multithreaded BAM I/O.",
    )
    parser.add_argument("--bam", required=True, help="input coordinate-sorted BAM")
    parser.add_argument("--output", required=True, help="new trimmed BAM")
    parser.add_argument("--threads", type=int, default=8, help="BGZF threads per input/output stream")
    parser.add_argument("--progress", type=int, default=5_000_000)
    parser.add_argument("--no-trim-5p", action="store_true")
    parser.add_argument("--no-trim-3p", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    process_bam(
        args.bam,
        args.output,
        threads=args.threads,
        trim_5p=not args.no_trim_5p,
        trim_3p=not args.no_trim_3p,
        progress=args.progress,
    )


if __name__ == "__main__":
    main()
