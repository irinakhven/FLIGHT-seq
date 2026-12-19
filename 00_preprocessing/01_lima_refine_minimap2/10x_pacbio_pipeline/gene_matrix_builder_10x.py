#!/usr/bin/env python3
"""Run the established best-match gene builder on dedup-keyed 10x tables.

The original builder requires a redundant ``barcode_umi`` column even though
that value is never used for assignment or counting.  The 10x tables paired
with the already-deduplicated BAMs correctly contain only ``read_name``,
``cell_barcode`` (16 nt), and ``umi`` (12 nt).  This adapter changes only the
table loader: it accepts those three columns and stores the same lookup tuples,
using ``None`` for the unused combined value.  GTF parsing, best-gene scoring,
molecule keys, matrix construction, and output formatting all come directly
from the original script.
"""

from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))

import argparse
import importlib.util
from pathlib import Path

import pandas as pd


ORIGINAL = Path(
    f"{_FLIGHTSEQ_ROOT}/00_preprocessing/05_hybrid_splice_chain_matrix/umi_corrected_gene_matrix_builder_bestmatch.py"
)


def load_original():
    if not ORIGINAL.is_file():
        raise SystemExit(f"Original gene builder not found: {ORIGINAL}")
    spec = importlib.util.spec_from_file_location("original_gene_builder", ORIGINAL)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


base = load_original()


class TenXGeneMatrixBuilder(base.UMICorrectedMatrixBuilder):
    """Original builder with a native three-column 10x molecule-table loader."""

    def load_barcode_umi_assignments_chunked(
        self, chunk_size: int = 1_000_000
    ) -> None:
        print("\n=== LOADING DEDUP-KEYED 10x BARCODE+UMI ASSIGNMENTS ===")
        print(f"Processing in chunks of {chunk_size:,} molecules...")
        total_rows = 0

        try:
            for chunk_num, chunk in enumerate(
                pd.read_csv(
                    self.barcode_umi_file,
                    sep="\t",
                    usecols=["read_name", "cell_barcode", "umi"],
                    dtype=str,
                    chunksize=chunk_size,
                )
            ):
                if chunk_num == 0:
                    missing = [
                        col
                        for col in ("read_name", "cell_barcode", "umi")
                        if col not in chunk.columns
                    ]
                    if missing:
                        raise ValueError(f"Missing required columns: {missing}")

                # itertuples is materially faster and lighter than iterrows for
                # the ~36 million-row tables; the resulting lookup is identical.
                for read_name, cell_barcode, umi in chunk.itertuples(
                    index=False, name=None
                ):
                    self.read_to_barcode_umi[read_name] = (
                        cell_barcode,
                        umi,
                        None,  # original downstream code unpacks but never uses it
                    )
                    self.unique_cells.add(cell_barcode)

                total_rows += len(chunk)
                if chunk_num % 10 == 0:
                    print(
                        f"  Processed {total_rows:,} molecules, "
                        f"{len(self.unique_cells):,} unique cells"
                    )

            print("Barcode+UMI statistics:")
            print(
                f"  Total unique read-name assignments: "
                f"{len(self.read_to_barcode_umi):,}"
            )
            print(f"  Unique 16-nt cell barcodes: {len(self.unique_cells):,}")
            print("  UMI length: 12 nt (validated by pipeline preflight)")
        except Exception as exc:
            raise RuntimeError(
                f"Failed to load dedup-keyed 10x assignments: {exc}"
            ) from exc


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Build the established best-match gene matrix from a "
        "dedup-keyed 10x molecule table"
    )
    ap.add_argument("barcode_umi_file")
    ap.add_argument("bam_file")
    ap.add_argument("gtf_file")
    ap.add_argument("-o", "--output-prefix", required=True)
    ap.add_argument("--progress-interval", type=int, default=50_000)
    args = ap.parse_args()

    builder = TenXGeneMatrixBuilder(
        args.barcode_umi_file, args.bam_file, args.gtf_file
    )
    builder.gtf_parser.load_gtf_annotation(["exon"])
    builder.load_barcode_umi_assignments_chunked()
    builder.process_bam_and_build_molecules_streaming(args.progress_interval)
    matrix, genes, cells = builder.build_umi_corrected_matrix()
    builder.save_matrix(matrix, genes, cells, args.output_prefix)
    print("\nCOMPLETE: native dedup-keyed 10x gene matrix")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

