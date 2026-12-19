#!/usr/bin/env python3
"""Stream per-sample isoform×cell MatrixMarket files into one pooled matrix."""

from __future__ import annotations

import argparse
import csv
import shutil
from pathlib import Path

import numpy as np


def matrix_dims(path: Path) -> tuple[int, int, int, int]:
    with path.open() as fh:
        for n, line in enumerate(fh, 1):
            if not line.startswith("%"):
                r, c, z = map(int, line.split())
                return r, c, z, n
    raise ValueError(f"no MatrixMarket dimensions in {path}")


def read_ids(path: Path) -> list[str]:
    with path.open() as fh:
        return [x.rstrip("\n") for x in fh if x.strip()]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--sample-root", required=True)
    ap.add_argument("--canonical-cells", required=True)
    ap.add_argument("--merged-gtf", required=True)
    ap.add_argument("--output-prefix", required=True)
    args = ap.parse_args()

    with open(args.samples, newline="") as fh:
        sample_rows = list(csv.DictReader(fh, delimiter="\t"))
    samples = [r["sample"] for r in sample_rows]
    root, out = Path(args.sample_root), Path(args.output_prefix)
    out.parent.mkdir(parents=True, exist_ok=True)

    files = {}
    expressed: set[str] = set()
    total_nnz = 0
    for sample in samples:
        p = root / sample / f"{sample}_joint"
        f = {
            "prefix": p,
            "mtx": Path(f"{p}_umi_corrected_isoform_matrix.mtx"),
            "iso": Path(f"{p}_isoforms.txt"),
            "cells": Path(f"{p}_cells.txt"),
            "meta": Path(f"{p}_isoform_metadata.txt"),
            "reason": Path(f"{p}_isoform_reason_counts.tsv"),
            "assignment": Path(f"{p}_assignment_report.tsv"),
            "source": Path(f"{p}_source_assignment_report.tsv"),
        }
        for key, path in f.items():
            if path == p:
                continue
            # This report is emitted only for a catalogue containing more than
            # one source.  GENCODE-only strict matrices correctly omit it; a
            # pooled single-source report is synthesized below.
            if key == "source":
                continue
            if not path.is_file():
                raise SystemExit(f"missing {sample} output: {path}")
        iso = read_ids(f["iso"])
        dims = matrix_dims(f["mtx"])
        if dims[0] != len(iso):
            raise SystemExit(f"{sample}: matrix rows {dims[0]} != isoforms {len(iso)}")
        if dims[1] != sum(1 for _ in f["cells"].open()):
            raise SystemExit(f"{sample}: matrix/cell dimension mismatch")
        f["iso_ids"], f["dims"] = iso, dims
        files[sample] = f
        expressed.update(iso)
        total_nnz += dims[2]
        print(f"input {sample}: {dims[0]:,} isoforms × {dims[1]:,} cells; {dims[2]:,} nnz",
              flush=True)

    have_source_reports = [files[s]["source"].is_file() for s in samples]
    if any(have_source_reports) and not all(have_source_reports):
        missing = [s for s, present in zip(samples, have_source_reports) if not present]
        raise SystemExit("source-assignment reports exist for only some samples; "
                         f"missing for {missing}")
    pooled_source_reports = all(have_source_reports)

    ordered = []
    with open(args.merged_gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "transcript":
                continue
            attrs = fields[8]
            marker = 'transcript_id "'
            i = attrs.find(marker)
            if i < 0:
                continue
            j = attrs.find('"', i + len(marker))
            tx = attrs[i + len(marker):j]
            if tx in expressed:
                ordered.append(tx)
    if len(ordered) != len(expressed):
        missing = sorted(expressed - set(ordered))
        raise SystemExit(f"{len(missing)} expressed IDs absent from merged GTF: {missing[:3]}")
    row_of = {tx: i + 1 for i, tx in enumerate(ordered)}

    colmaps = {s: [] for s in samples}
    canonical = []
    with open(args.canonical_cells) as fh:
        for col, line in enumerate(fh, 1):
            cell = line.rstrip("\n")
            if not cell:
                continue
            sample, sep, barcode = cell.partition(":")
            if not sep or sample not in colmaps:
                raise SystemExit(f"unexpected canonical cell: {cell}")
            canonical.append(cell)
            colmaps[sample].append(col)
    colmaps = {s: np.asarray(v, dtype=np.int64) for s, v in colmaps.items()}
    for sample in samples:
        local = read_ids(files[sample]["cells"])
        expected = [canonical[c - 1].split(":", 1)[1] for c in colmaps[sample]]
        if local != expected:
            raise SystemExit(f"{sample}: local cells are not in canonical within-sample order")

    mtx_out = Path(f"{out}_umi_corrected_isoform_matrix.mtx")
    matrix_mass = 0
    with mtx_out.open("w") as dst:
        dst.write("%%MatrixMarket matrix coordinate integer general\n")
        dst.write("% pooled from per-sample joint-catalogue assignments\n")
        dst.write(f"{len(ordered)} {len(canonical)} {total_nnz}\n")
        written = 0
        for sample in samples:
            f = files[sample]
            local_rows = np.fromiter((row_of[x] for x in f["iso_ids"]), np.int64,
                                     count=len(f["iso_ids"]))
            cols = colmaps[sample]
            with f["mtx"].open() as src:
                for line in src:
                    if line.startswith("%"):
                        continue
                    break  # dimensions
                for line in src:
                    r, c, value = line.split()
                    dst.write(f"{local_rows[int(r)-1]} {cols[int(c)-1]} {value}\n")
                    written += 1
                    matrix_mass += int(value)
            print(f"merged {sample}: cumulative {written:,}/{total_nnz:,} nnz", flush=True)
        if written != total_nnz:
            raise SystemExit(f"wrote {written} entries; expected {total_nnz}")

    Path(f"{out}_isoforms.txt").write_text("\n".join(ordered) + "\n")
    shutil.copyfile(args.canonical_cells, f"{out}_cells.txt")

    # Static transcript metadata are identical because every sample used the
    # same catalogue.  Preserve the first row and sum the assignment-count
    # columns across samples.
    meta_first: list[str | None] = [None] * len(ordered)
    meta_sums: dict[str, np.ndarray] = {}
    meta_header: list[str] | None = None
    count_cols = ("reads_fsm", "reads_ism", "reads_mono", "reads_recovered")
    for sample in samples:
        with files[sample]["meta"].open() as fh:
            header = fh.readline().rstrip("\n").split("\t")
            if meta_header is None:
                meta_header = header
                meta_sums = {c: np.zeros(len(ordered), dtype=np.int64)
                             for c in count_cols if c in header}
            elif header != meta_header:
                raise SystemExit(f"{sample}: isoform metadata header differs")
            id_col = header.index("transcript_id")
            indices = {c: header.index(c) for c in meta_sums}
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                j = row_of[parts[id_col]] - 1
                if meta_first[j] is None:
                    meta_first[j] = line.rstrip("\n")
                for c, q in indices.items():
                    meta_sums[c][j] += int(parts[q] or 0)
    meta_out = Path(f"{out}_isoform_metadata.txt")
    assert meta_header is not None
    with meta_out.open("w") as dst:
        dst.write("\t".join(meta_header) + "\n")
        indices = {c: meta_header.index(c) for c in meta_sums}
        for j, line in enumerate(meta_first):
            if line is None:
                raise SystemExit(f"no metadata row for expressed isoform {ordered[j]}")
            parts = line.split("\t")
            for c, q in indices.items():
                parts[q] = str(meta_sums[c][j])
            dst.write("\t".join(parts) + "\n")

    reason_header: list[str] | None = None
    reason_sums: np.ndarray | None = None
    for sample in samples:
        with files[sample]["reason"].open() as fh:
            header = fh.readline().rstrip("\n").split("\t")
            if reason_header is None:
                reason_header = header
                reason_sums = np.zeros((len(ordered), len(header) - 1), dtype=np.int64)
            elif header != reason_header:
                raise SystemExit(f"{sample}: reason-count header differs")
            assert reason_sums is not None
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                j = row_of[parts[0]] - 1
                reason_sums[j] += np.asarray(parts[1:], dtype=np.int64)
    assert reason_header is not None and reason_sums is not None
    with Path(f"{out}_isoform_reason_counts.tsv").open("w") as dst:
        dst.write("\t".join(reason_header) + "\n")
        for tx, values in zip(ordered, reason_sums):
            dst.write(tx + "\t" + "\t".join(map(str, values)) + "\n")

    # Pool read-level assignment accounting. Samples are disjoint, so raw read
    # counts add exactly; percentages are recomputed from the pooled denominators
    # rather than averaged across samples.
    assignment_order: list[str] = []
    assignment_sections: dict[str, str] = {}
    assignment_reads: dict[str, int] = {}
    for sample in samples:
        with files[sample]["assignment"].open(newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                metric = row["metric"]
                if metric not in assignment_reads:
                    assignment_order.append(metric)
                    assignment_sections[metric] = row.get("section", "")
                    assignment_reads[metric] = 0
                assignment_reads[metric] += int(float(row["reads"]))
    admitted = assignment_reads.get("admitted", 0)
    with_barcode = admitted - assignment_reads.get("no_barcode", 0)
    assigned = assignment_reads.get("assigned", 0)
    with Path(f"{out}_assignment_report.tsv").open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(("metric", "section", "reads", "pct_of_admitted",
                         "pct_of_reads_with_barcode", "pct_of_assigned"))
        for metric in assignment_order:
            reads = assignment_reads[metric]
            writer.writerow((metric, assignment_sections[metric], reads,
                             100 * reads / admitted if admitted else 0,
                             100 * reads / with_barcode if with_barcode else 0,
                             100 * reads / assigned if assigned else 0))

    # Pool source-level counts and derive expressed-model/gene counts from the
    # final union, avoiding double-counting an isoform expressed in >1 sample.
    source_sums: dict[str, dict[str, int]] = {}
    additive = ("splice_match_reads", "best_match_reads", "other_recovery_reads",
                "assigned_reads", "umi_corrected_molecules")
    if pooled_source_reports:
        for sample in samples:
            with files[sample]["source"].open(newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    source = row["source"]
                    values = source_sums.setdefault(source, {k: 0 for k in additive})
                    for key in additive:
                        values[key] += int(float(row[key]))
    source_isoforms: dict[str, set[str]] = {s: set() for s in source_sums}
    source_genes: dict[str, set[str]] = {s: set() for s in source_sums}
    assert meta_header is not None
    src_col = meta_header.index("source")
    gene_col = meta_header.index("associated_gene")
    tx_col = meta_header.index("transcript_id")
    for line in meta_first:
        assert line is not None
        fields = line.split("\t")
        source = fields[src_col]
        source_isoforms.setdefault(source, set()).add(fields[tx_col])
        if fields[gene_col]:
            source_genes.setdefault(source, set()).add(fields[gene_col])
    if not pooled_source_reports:
        sources = sorted(source_isoforms)
        if len(sources) != 1:
            raise SystemExit("per-sample source reports are absent, but pooled metadata "
                             f"contains {len(sources)} sources: {sources}")
        source = sources[0]
        splice = assignment_reads.get("splice_match", 0)
        best = assignment_reads.get("best_match", 0)
        assigned = assignment_reads.get("assigned", 0)
        source_sums[source] = {
            "splice_match_reads": splice,
            "best_match_reads": best,
            "other_recovery_reads": max(0, assigned - splice - best),
            "assigned_reads": assigned,
            "umi_corrected_molecules": matrix_mass,
        }
    total_assigned = sum(v["assigned_reads"] for v in source_sums.values())
    total_molecules = sum(v["umi_corrected_molecules"] for v in source_sums.values())
    with Path(f"{out}_source_assignment_report.tsv").open("w", newline="") as fh:
        fields = ("source", *additive[:4], "pct_of_assigned_reads",
                  "umi_corrected_molecules", "pct_of_molecules",
                  "expressed_isoforms", "expressed_genes")
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for source in sorted(source_sums):
            values = source_sums[source]
            writer.writerow({
                "source": source,
                **{k: values[k] for k in additive[:4]},
                "pct_of_assigned_reads": (100 * values["assigned_reads"] / total_assigned
                                           if total_assigned else 0),
                "umi_corrected_molecules": values["umi_corrected_molecules"],
                "pct_of_molecules": (100 * values["umi_corrected_molecules"] /
                                     total_molecules if total_molecules else 0),
                "expressed_isoforms": len(source_isoforms.get(source, set())),
                "expressed_genes": len(source_genes.get(source, set())),
            })

    print(f"wrote {mtx_out}: {len(ordered):,} isoforms × {len(canonical):,} cells; "
          f"{total_nnz:,} nnz")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
