#!/usr/bin/env python3
"""Build a joint FlightCollapse+GENCODE isoform matrix with two-pass assignment.

The script first creates one merged catalogue, removing only redundant
FlightCollapse models (same snapped intron chain and both ends within the merge
tolerance). It then runs the same assignment engine as the GENCODE-only case:

  1. exact splice-chain match (and mono-exon-only matching);
  2. historical best-match scoring for reads still unassigned.

The resulting ``*_source_assignment_report.tsv`` separates GENCODE and
FlightCollapse assignments by method and reports UMI-corrected molecule mass.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
MERGER = HERE / "build_merged_catalogue.py"
COUNTER = HERE / "isoform_matrix_builder_gencode.py"


def run(cmd: list[str]) -> None:
    print("\n+ " + " ".join(str(x) for x in cmd), flush=True)
    subprocess.run(cmd, check=True)


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Joint FlightCollapse+GENCODE two-pass isoform matrix builder")
    ap.add_argument("barcode_umi_file")
    ap.add_argument("bam_file")
    ap.add_argument("flightcollapse_gtf")
    ap.add_argument("gencode_gtf")
    ap.add_argument("-o", "--output-prefix", required=True)
    ap.add_argument("--flightcollapse-models", default=None,
                    help="FlightCollapse 0.5.x *.models.tsv; supplies gene and "
                         "structural-category metadata")
    ap.add_argument("--flightcollapse-support", default=None,
                    help="FlightCollapse *.flnc_count.txt")
    ap.add_argument("--merged-prefix", default=None,
                    help="catalogue output prefix; default "
                         "<output-prefix>_merged_catalogue")
    ap.add_argument("--reuse-merged", action="store_true",
                    help="reuse an existing <merged-prefix>.gtf")
    ap.add_argument("--merge-only", action="store_true")
    ap.add_argument("--count-only", action="store_true",
                    help="skip merging; requires an existing <merged-prefix>.gtf")

    merge = ap.add_argument_group("joint catalogue")
    merge.add_argument("--merge-end-tol", type=int, default=50,
                       help="drop a FlightCollapse same-chain model as redundant "
                            "when both ends are within this many bp (default 50)")
    merge.add_argument("--min-flightcollapse-support", type=int, default=0)
    merge.add_argument("--exclude-flightcollapse-categories", nargs="+", default=[])
    merge.add_argument("--exclude-flightcollapse-novelty", nargs="+", default=[])
    merge.add_argument("--keep-redundant", action="store_true")

    count = ap.add_argument_group("two-pass assignment")
    count.add_argument("-t", "--threads", type=int, default=8)
    count.add_argument("--fuzzy", type=int, default=5)
    count.add_argument("--min-mapq", type=int, default=0)
    count.add_argument("--min-aln-coverage", type=float, default=0.0)
    count.add_argument("--min-aln-identity", type=float, default=0.0)
    count.add_argument("--allow-ism", action="store_true",
                       help="allow suffix-chain matches in pass 1; exact only by default")
    count.add_argument("--no-monoexon", action="store_true")
    count.add_argument("--prefer-source-on-tie", default=None,
                       choices=["gencode", "flightcollapse"])
    count.add_argument("--tie-3p-slack", type=int, default=0)
    count.add_argument("--source-priority", default=None,
                       choices=["gencode", "flightcollapse"],
                       help="absolute priority within an evidence tier; exact "
                            "structural matching still precedes bestmatch")
    count.add_argument("--bestmatch-bin-size", type=int, default=10000)
    count.add_argument("--col-read", default="read_name")
    count.add_argument("--col-cell", default="cell_barcode")
    count.add_argument("--col-umi", default="umi")
    count.add_argument("--umi-index", default=None)
    count.add_argument("--cell-universe", default=None,
                       help="one-cell-ID-per-line file fixing output columns/order")
    args = ap.parse_args()

    if args.merge_only and args.count_only:
        ap.error("--merge-only and --count-only are mutually exclusive")

    for path, label in ((MERGER, "catalogue merger"), (COUNTER, "counter")):
        if not path.is_file():
            ap.error(f"missing {label}: {path}")
    for value, label in ((args.barcode_umi_file, "barcode/UMI TSV"),
                         (args.bam_file, "BAM"),
                         (args.flightcollapse_gtf, "FlightCollapse GTF"),
                         (args.gencode_gtf, "GENCODE GTF")):
        if not os.path.isfile(value):
            ap.error(f"{label} not found: {value}")

    out = Path(args.output_prefix)
    out.parent.mkdir(parents=True, exist_ok=True)
    merged = Path(args.merged_prefix or f"{args.output_prefix}_merged_catalogue")
    merged.parent.mkdir(parents=True, exist_ok=True)
    merged_gtf = Path(f"{merged}.gtf")

    should_merge = not args.count_only and not (
        args.reuse_merged and merged_gtf.is_file())
    if should_merge:
        cmd = [sys.executable, str(MERGER), args.gencode_gtf,
               args.flightcollapse_gtf, "--db-name", "flightcollapse",
               "--fuzzy", str(args.fuzzy), "--end-tol",
               str(args.merge_end_tol), "-o", str(merged)]
        if args.flightcollapse_models:
            cmd += ["--db-classification", args.flightcollapse_models]
        if args.flightcollapse_support:
            cmd += ["--db-support", args.flightcollapse_support]
        if args.min_flightcollapse_support:
            cmd += ["--min-support", str(args.min_flightcollapse_support)]
        if args.exclude_flightcollapse_categories:
            cmd += ["--exclude-categories", *args.exclude_flightcollapse_categories]
        if args.exclude_flightcollapse_novelty:
            cmd += ["--exclude-novelty", *args.exclude_flightcollapse_novelty]
        if args.keep_redundant:
            cmd.append("--keep-redundant")
        run(cmd)
    elif not merged_gtf.is_file():
        ap.error(f"merged catalogue not found: {merged_gtf}")

    if args.merge_only:
        return 0

    cmd = [sys.executable, str(COUNTER), args.barcode_umi_file, args.bam_file,
           str(merged_gtf), "-o", args.output_prefix, "-t", str(args.threads),
           "--fuzzy", str(args.fuzzy), "--fallback-tiers", "bestmatch",
           "--min-mapq", str(args.min_mapq),
           "--min-aln-coverage", str(args.min_aln_coverage),
           "--min-aln-identity", str(args.min_aln_identity),
           "--bestmatch-bin-size", str(args.bestmatch_bin_size),
           "--col-read", args.col_read, "--col-cell", args.col_cell,
           "--col-umi", args.col_umi]
    if args.allow_ism:
        cmd.append("--allow-ism")
    if args.no_monoexon:
        cmd.append("--no-monoexon")
    if args.prefer_source_on_tie:
        cmd += ["--prefer-source-on-tie", args.prefer_source_on_tie,
                "--tie-3p-slack", str(args.tie_3p_slack)]
    if args.source_priority:
        cmd += ["--source-priority", args.source_priority]
    if args.umi_index:
        cmd += ["--umi-index", args.umi_index]
    if args.cell_universe:
        cmd += ["--cell-universe", args.cell_universe]
    run(cmd)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except subprocess.CalledProcessError as exc:
        raise SystemExit(exc.returncode)
