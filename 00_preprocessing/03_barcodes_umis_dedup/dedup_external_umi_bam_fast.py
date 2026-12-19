#!python
"""Faster I/O implementation of dedup_external_umi_bam.py.

Admission gates, family keys, external-sort keys, representative ranking, UMI
lookup, tags, and soft-clip trimming are imported from the original custom
script unchanged. This version adds threaded BAM decoding/compression, streams
selected reads instead of materializing selected.raw.bam, and writes only the
trimmed deduplicated BAM required by Iso-Seq collapse.
"""

from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))

import argparse
import importlib.util
import os
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from typing import Sequence

import pysam


ORIGINAL_SCRIPT = Path(f"{_FLIGHTSEQ_ROOT}/00_preprocessing/03_barcodes_umis_dedup/dedup_external_umi_bam.py")
if not ORIGINAL_SCRIPT.is_file():
    raise SystemExit(f"Original dedup script not found: {ORIGINAL_SCRIPT}")
_spec = importlib.util.spec_from_file_location("pb555_original_dedup", ORIGINAL_SCRIPT)
_original = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(_original)

MoleculeIndex = _original.MoleculeIndex
NO_CELL = _original.NO_CELL
NO_UMI = _original.NO_UMI
alignment_stats = _original.alignment_stats
choose_representatives = _original.choose_representatives
decode_umi = _original.decode_umi
family_hash = _original.family_hash
trim_terminal_softclips = _original.trim_terminal_softclips


def run(command: Sequence[str]) -> None:
    print("[cmd]", " ".join(map(str, command)), flush=True)
    subprocess.run(list(map(str, command)), check=True)


def scan_candidates(args, molecule_index: MoleculeIndex, candidate_path: Path) -> Counter:
    """Original candidate algorithm with multithreaded BAM decompression."""
    stats = Counter()
    bam = pysam.AlignmentFile(
        args.bam,
        "rb",
        check_sq=False,
        threads=max(1, args.io_threads),
    )
    buffered_reads = []
    buffered_names = []

    with open(candidate_path, "w", buffering=1024 * 1024) as destination:
        def flush() -> None:
            if not buffered_reads:
                return
            cell_ids, umis = molecule_index.lookup(buffered_names)
            for read, cell_id, umi in zip(buffered_reads, cell_ids, umis):
                if int(cell_id) == int(NO_CELL) or int(umi) == int(NO_UMI):
                    stats["missing_barcode_umi"] += 1
                    continue

                coverage, identity, clip5, _clip3, aligned = alignment_stats(read)
                if not args.no_gates:
                    if coverage < args.min_aln_coverage:
                        stats["reject_low_coverage"] += 1
                        continue
                    if identity < args.min_aln_identity:
                        stats["reject_low_identity"] += 1
                        continue
                    if args.max_5p_softclip is not None and clip5 > args.max_5p_softclip:
                        stats["reject_long_5p_softclip"] += 1
                        continue

                key = family_hash(
                    int(cell_id),
                    int(umi),
                    read,
                    end_bin=args.end_bin,
                    min_intron=args.min_intron,
                    max_intron=args.max_intron,
                )
                query_length = read.infer_read_length() or read.query_length or 0
                identity_ppm = int(round(identity * 1_000_000))
                destination.write(
                    f"{key}\t{identity_ppm}\t{aligned}\t{read.mapping_quality}\t"
                    f"{query_length}\t{clip5}\t{read.query_name}\n"
                )
                stats["candidate_reads"] += 1

            buffered_reads.clear()
            buffered_names.clear()

        for read in bam.fetch(until_eof=True):
            if read.is_unmapped:
                stats["unmapped"] += 1
                continue
            stats["mapped_records"] += 1
            if read.is_secondary:
                stats["secondary"] += 1
                continue
            if read.is_supplementary:
                stats["supplementary"] += 1
                continue
            stats["primary_mapped"] += 1
            buffered_reads.append(read)
            buffered_names.append(read.query_name)
            if len(buffered_reads) >= args.lookup_batch:
                flush()
        flush()
    bam.close()
    return stats


def write_trimmed_bam_from_stream(
    args,
    molecule_index: MoleculeIndex,
    selected_names: Path,
    output_bam: Path,
) -> Counter:
    """Stream selected records from samtools and write one threaded final BAM."""
    stats = Counter()
    command = [
        "samtools",
        "view",
        "-@",
        str(args.threads),
        "-N",
        str(selected_names),
        "-F",
        "2308",
        "-u",
        str(args.bam),
    ]
    print("[cmd]", " ".join(command), "| direct BAM writer", flush=True)
    process = subprocess.Popen(command, stdout=subprocess.PIPE)
    if process.stdout is None:
        raise RuntimeError("samtools selection pipe did not provide stdout")

    source = None
    destination = None
    reads = []
    names = []
    try:
        source = pysam.AlignmentFile(process.stdout, "rb", check_sq=False)
        destination = pysam.AlignmentFile(
            output_bam,
            "wb",
            template=source,
            threads=max(1, args.io_threads),
        )

        def flush() -> None:
            if not reads:
                return
            cell_ids, umis = molecule_index.lookup(names)
            for read, cell_id, umi in zip(reads, cell_ids, umis):
                if int(cell_id) == int(NO_CELL) or int(umi) == int(NO_UMI):
                    stats["unexpected_missing_umi"] += 1
                    continue
                barcode = molecule_index.barcodes[int(cell_id)]
                decoded_umi = decode_umi(int(umi))
                if decoded_umi is None:
                    decoded_umi = str(int(umi))

                read.set_tag("CB", barcode, value_type="Z")
                read.set_tag("UB", decoded_umi, value_type="Z")
                read.set_tag("XC", barcode, value_type="Z")
                read.set_tag("XM", decoded_umi, value_type="Z")
                trim_terminal_softclips(read)
                destination.write(read)
                stats["written"] += 1
            reads.clear()
            names.clear()

        for read in source.fetch(until_eof=True):
            reads.append(read)
            names.append(read.query_name)
            if len(reads) >= args.lookup_batch:
                flush()
        flush()
    finally:
        if destination is not None:
            destination.close()
        if source is not None:
            source.close()
        process.stdout.close()

    return_code = process.wait()
    if return_code != 0:
        raise subprocess.CalledProcessError(return_code, command)
    return stats


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="I/O-optimized external-UMI BAM deduplication.",
    )
    parser.add_argument("--bam", required=True, help="aligned BAM")
    parser.add_argument("--umi-tsv", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--tmpdir", default=None)
    parser.add_argument("--threads", type=int, default=16, help="samtools and GNU sort threads")
    parser.add_argument("--io-threads", type=int, default=8, help="BGZF threads per BAM stream")
    parser.add_argument("--sort-memory", default="16G")
    parser.add_argument("--lookup-batch", type=int, default=50_000)
    parser.add_argument("--no-gates", action="store_true")
    parser.add_argument("--min-aln-coverage", type=float, default=0.90)
    parser.add_argument("--min-aln-identity", type=float, default=0.95)
    parser.add_argument("--max-5p-softclip", type=int, default=200)
    parser.add_argument("--end-bin", type=int, default=10)
    parser.add_argument("--min-intron", type=int, default=20)
    parser.add_argument("--max-intron", type=int, default=500_000)
    parser.add_argument("--keep-temp", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    bam = Path(args.bam)
    umi_tsv = Path(args.umi_tsv)
    prefix = Path(args.prefix)
    if not bam.is_file():
        raise SystemExit(f"BAM not found: {bam}")
    if not umi_tsv.is_file():
        raise SystemExit(f"TSV not found: {umi_tsv}")
    if shutil.which("samtools") is None:
        raise SystemExit("samtools is required and was not found in PATH")
    if shutil.which("sort") is None:
        raise SystemExit("GNU sort is required and was not found in PATH")

    prefix.parent.mkdir(parents=True, exist_ok=True)
    temporary_dir = Path(args.tmpdir) if args.tmpdir else Path(str(prefix) + ".tmp")
    temporary_dir.mkdir(parents=True, exist_ok=True)
    candidate = temporary_dir / "candidates.tsv"
    sorted_candidate = temporary_dir / "candidates.sorted.tsv"
    selected_names = Path(str(prefix) + ".selected_read_names.txt")
    family_histogram = Path(str(prefix) + ".family_size_hist.tsv")
    output_bam = Path(str(prefix) + ".aligned.trimmed.bam")
    qc_path = Path(str(prefix) + ".qc.tsv")

    print("[umi] opening/building compact flightcollapse index", flush=True)
    molecule_index = MoleculeIndex.open_or_build(
        str(umi_tsv), normalise="none", verbose=True
    )

    print("[1/4] scanning BAM with threaded decompression", flush=True)
    scan_stats = scan_candidates(args, molecule_index, candidate)
    print("[scan]", dict(scan_stats), flush=True)

    print("[2/4] external sort by unchanged founder/ranking keys", flush=True)
    environment = os.environ.copy()
    environment["LC_ALL"] = "C"
    sort_command = [
        "sort",
        "-T",
        str(temporary_dir),
        "-S",
        args.sort_memory,
        f"--parallel={args.threads}",
        "-t",
        "\t",
        "-k1,1",
        "-k2,2nr",
        "-k3,3nr",
        "-k4,4nr",
        "-k5,5nr",
        "-k6,6n",
        "-k7,7",
        str(candidate),
        "-o",
        str(sorted_candidate),
    ]
    print("[cmd]", " ".join(sort_command), flush=True)
    subprocess.run(sort_command, check=True, env=environment)

    print("[3/4] selecting one representative per unchanged family", flush=True)
    candidates, families = choose_representatives(
        sorted_candidate, selected_names, family_histogram
    )
    print(
        f"[dedup] {candidates:,} admitted reads -> {families:,} founder families "
        f"({candidates - families:,} PCR duplicates removed)",
        flush=True,
    )

    print("[4/4] streaming selected reads into one threaded trimmed BAM", flush=True)
    write_stats = write_trimmed_bam_from_stream(
        args, molecule_index, selected_names, output_bam
    )
    run(["samtools", "index", "-@", str(args.threads), str(output_bam)])

    with open(qc_path, "w") as qc:
        qc.write("metric\tvalue\n")
        for key in sorted(scan_stats):
            qc.write(f"{key}\t{scan_stats[key]}\n")
        qc.write(f"dedup_candidate_reads\t{candidates}\n")
        qc.write(f"dedup_founder_families\t{families}\n")
        qc.write(f"dedup_duplicates_removed\t{candidates - families}\n")
        qc.write(f"dedup_retained_fraction\t{families / candidates if candidates else 0:.8f}\n")
        for key in sorted(write_stats):
            qc.write(f"output_{key}\t{write_stats[key]}\n")
        qc.write(f"end_bin_bp\t{args.end_bin}\n")
        qc.write(f"gates_enabled\t{int(not args.no_gates)}\n")
        qc.write(f"min_aln_coverage\t{args.min_aln_coverage}\n")
        qc.write(f"min_aln_identity\t{args.min_aln_identity}\n")
        qc.write(f"max_5p_softclip\t{args.max_5p_softclip}\n")
        qc.write(f"io_threads\t{args.io_threads}\n")
        qc.write("selected_raw_bam_materialized\t0\n")
        qc.write("untrimmed_duplicate_bam_written\t0\n")

    if not args.keep_temp:
        shutil.rmtree(temporary_dir, ignore_errors=True)

    print("DONE", flush=True)
    print("isoseq-collapse input:", output_bam, flush=True)
    print("selected read names:", selected_names, flush=True)
    print("family-size histogram:", family_histogram, flush=True)
    print("QC:", qc_path, flush=True)


if __name__ == "__main__":
    main()
