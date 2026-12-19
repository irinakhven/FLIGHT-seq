#!/usr/bin/env python3
"""Build a filtered minimap2 BED12 junction guide from STAR SJ.out.tab files.

STAR junction coordinates are 1-based and inclusive.  The emitted BED12 uses
one 1-bp exon block on each side of the intron, matching minimap2's documented
BED12 junction input convention.
"""

from __future__ import annotations

import argparse
import gc
import gzip
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path


MOTIF_NAMES = {
    0: "noncanonical",
    1: "GT/AG",
    2: "CT/AC",
    3: "GC/AG",
    4: "CT/GC",
    5: "AT/AC",
    6: "GT/AT",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sj",
        action="append",
        required=True,
        metavar="UNIT=PATH",
        help="STAR library unit name and SJ.out.tab path; repeat once per unit",
    )
    parser.add_argument(
        "--star-sjdb",
        required=True,
        help="STAR index sjdbList.out.tab, used to resolve annotated strand-0 junctions",
    )
    parser.add_argument(
        "--star-chr-names", required=True, help="STAR index chrName.txt"
    )
    parser.add_argument(
        "--star-chr-lengths", required=True, help="STAR index chrLength.txt"
    )
    parser.add_argument(
        "--target-header-bam",
        required=True,
        help="BAM aligned to the same minimap2 index, used for exact target names",
    )
    parser.add_argument("--out-bed", required=True)
    parser.add_argument("--out-support", required=True)
    parser.add_argument("--out-qc", required=True)
    parser.add_argument("--out-libraries", required=True)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def fail(message: str) -> "NoReturn":
    raise SystemExit(f"ERROR: {message}")


def parse_units(values: list[str]) -> list[tuple[str, Path]]:
    result: list[tuple[str, Path]] = []
    seen: set[str] = set()
    for value in values:
        if "=" not in value:
            fail(f"--sj must have UNIT=PATH form: {value}")
        name, raw_path = value.split("=", 1)
        if not name or not raw_path:
            fail(f"--sj must have UNIT=PATH form: {value}")
        if name in seen:
            fail(f"duplicate library unit name: {name}")
        path = Path(raw_path)
        if not path.is_file() or path.stat().st_size == 0:
            fail(f"missing or empty SJ table: {path}")
        seen.add(name)
        result.append((name, path))
    if not result:
        fail("no STAR library units supplied")
    return result


def accession(name: str) -> tuple[str, int] | None:
    match = re.search(r"((?:GL|KI)\d+)(?:\.|v)(\d+)", name)
    return (match.group(1), int(match.group(2))) if match else None


def read_target_header(bam: Path) -> list[tuple[str, int]]:
    if not bam.is_file() or bam.stat().st_size == 0:
        fail(f"missing target-header BAM: {bam}")
    proc = subprocess.run(
        ["samtools", "view", "-H", str(bam)],
        check=True,
        text=True,
        stdout=subprocess.PIPE,
    )
    targets: list[tuple[str, int]] = []
    for line in proc.stdout.splitlines():
        if not line.startswith("@SQ\t"):
            continue
        fields = dict(field.split(":", 1) for field in line.split("\t")[1:])
        targets.append((fields["SN"], int(fields["LN"])))
    if not targets:
        fail(f"no @SQ records in target-header BAM: {bam}")
    return targets


def make_contig_map(
    star_names_path: Path,
    star_lengths_path: Path,
    targets: list[tuple[str, int]],
) -> dict[str, str]:
    star_names = star_names_path.read_text().splitlines()
    star_lengths = [int(x) for x in star_lengths_path.read_text().splitlines()]
    if len(star_names) != len(star_lengths):
        fail("STAR chrName.txt and chrLength.txt have different row counts")

    target_lengths = dict(targets)
    by_accession: dict[tuple[str, int], list[str]] = defaultdict(list)
    by_length: dict[int, list[str]] = defaultdict(list)
    for target, length in targets:
        acc = accession(target)
        if acc:
            by_accession[acc].append(target)
        by_length[length].append(target)

    mapping: dict[str, str] = {}
    for source, length in zip(star_names, star_lengths):
        candidates: list[str] = []
        primary = "chrM" if source == "MT" else f"chr{source}"
        if primary in target_lengths and target_lengths[primary] == length:
            candidates = [primary]
        else:
            acc = accession(source)
            if acc:
                candidates = [x for x in by_accession[acc] if target_lengths[x] == length]
            if not candidates:
                candidates = by_length[length]
        candidates = sorted(set(candidates))
        if len(candidates) != 1:
            fail(
                f"cannot map STAR contig {source} (length {length}) uniquely to "
                f"minimap2 targets; candidates={candidates}"
            )
        mapping[source] = candidates[0]
    return mapping


def parse_sj_line(line: str, path: Path, line_number: int) -> tuple:
    fields = line.split()
    if len(fields) != 9:
        fail(f"{path}:{line_number}: expected 9 fields, observed {len(fields)}")
    chrom = fields[0]
    try:
        start, end, strand, motif, annotated, unique, multi, overhang = map(
            int, fields[1:]
        )
    except ValueError:
        fail(f"{path}:{line_number}: non-integer STAR field")
    if start < 2 or end < start:
        fail(f"{path}:{line_number}: invalid intron coordinates {start}-{end}")
    if strand not in (0, 1, 2) or motif not in MOTIF_NAMES or annotated not in (0, 1):
        fail(f"{path}:{line_number}: invalid strand, motif, or annotation code")
    if unique < 0 or multi < 0 or overhang < 0:
        fail(f"{path}:{line_number}: negative support field")
    return chrom, start, end, strand, motif, annotated, unique, multi, overhang


def classify(record: list[int]) -> str | None:
    motif_mask, annotated, library_mask, total_unique, _total_multi, max_oh, max_unit = record
    units = library_mask.bit_count()
    has_star_canonical_motif = bool(motif_mask & sum(1 << x for x in range(1, 7)))
    # Annotation status defines an exclusive branch: an annotated junction
    # must meet the annotated threshold and must not fall through to one of
    # the rules intended for unannotated junctions.
    if annotated:
        return "annotated" if max_unit >= 3 else None
    if has_star_canonical_motif and units >= 3 and total_unique >= 10 and max_oh >= 12:
        return "unannotated_canonical"
    if (
        not has_star_canonical_motif
        and units >= 4
        and total_unique > 50
        and max_oh >= 20
    ):
        return "noncanonical"
    return None


def main() -> None:
    args = parse_args()
    units = parse_units(args.sj)
    output_paths = [
        Path(args.out_bed),
        Path(args.out_support),
        Path(args.out_qc),
        Path(args.out_libraries),
    ]
    for output in output_paths:
        if output.exists() and not args.force:
            fail(f"output exists (use --force to replace): {output}")
        output.parent.mkdir(parents=True, exist_ok=True)

    targets = read_target_header(Path(args.target_header_bam))
    target_lengths = dict(targets)
    target_order = {name: i for i, (name, _length) in enumerate(targets)}
    contig_map = make_contig_map(
        Path(args.star_chr_names), Path(args.star_chr_lengths), targets
    )

    # key -> [motif_mask, annotated, library_mask, total_unique, total_multi,
    #         max_overhang, max_unique_in_one_unit]
    aggregate: dict[tuple[str, int, int, int], list[int]] = {}
    input_rows = 0
    for library_index, (library, path) in enumerate(units):
        print(f"Reading {library}: {path}", file=sys.stderr, flush=True)
        with path.open() as handle:
            for line_number, line in enumerate(handle, 1):
                if not line.strip():
                    continue
                input_rows += 1
                chrom, start, end, strand, motif, ann, uniq, multi, overhang = (
                    parse_sj_line(line, path, line_number)
                )
                key = (chrom, start, end, strand)
                record = aggregate.get(key)
                if record is None:
                    record = [0, 0, 0, 0, 0, 0, 0]
                    aggregate[key] = record
                record[0] |= 1 << motif
                record[1] |= ann
                if uniq > 0:
                    record[2] |= 1 << library_index
                record[3] += uniq
                record[4] += multi
                record[5] = max(record[5], overhang)
                record[6] = max(record[6], uniq)

    retained: dict[tuple[str, int, int, int], tuple[list[int], str]] = {}
    rejected = Counter()
    for key, record in aggregate.items():
        rule = classify(record)
        if rule is None:
            rejected["did_not_meet_filter"] += 1
        else:
            retained[key] = (record, rule)

    unique_keys_seen = len(aggregate)
    del aggregate
    gc.collect()

    # Resolve strand=0 annotated junctions from the exact annotation embedded
    # in the STAR index. Truly unannotated noncanonical junctions remain
    # unoriented and are represented in BED on both strands.
    zero_coords = {(c, s, e) for c, s, e, strand in retained if strand == 0}
    annotation_strands: dict[tuple[str, int, int], set[str]] = defaultdict(set)
    with Path(args.star_sjdb).open() as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.split()
            if len(fields) != 4:
                fail(f"{args.star_sjdb}:{line_number}: expected 4 fields")
            coord = (fields[0], int(fields[1]), int(fields[2]))
            if coord in zero_coords:
                annotation_strands[coord].add(fields[3])

    def bed_strands(key: tuple[str, int, int, int]) -> tuple[str, ...]:
        chrom, start, end, strand = key
        if strand == 1:
            return ("+",)
        if strand == 2:
            return ("-",)
        resolved = annotation_strands.get((chrom, start, end), set())
        if len(resolved) == 1:
            return (next(iter(resolved)),)
        return ("+", "-")

    def sort_key(item: tuple[tuple[str, int, int, int], tuple[list[int], str]]) -> tuple:
        (chrom, start, end, strand), _payload = item
        mapped = contig_map.get(chrom)
        if mapped is None:
            fail(f"junction uses STAR contig absent from mapping: {chrom}")
        return target_order[mapped], start, end, strand

    retained_rows = sorted(retained.items(), key=sort_key)
    row_index = {key: i for i, (key, _payload) in enumerate(retained_rows)}
    per_unit_unique = [[0] * len(units) for _ in retained_rows]
    for library_index, (library, path) in enumerate(units):
        print(f"Collecting retained evidence from {library}", file=sys.stderr, flush=True)
        with path.open() as handle:
            for line_number, line in enumerate(handle, 1):
                if not line.strip():
                    continue
                parsed = parse_sj_line(line, path, line_number)
                key = parsed[:4]
                index = row_index.get(key)
                if index is not None:
                    per_unit_unique[index][library_index] += parsed[6]

    temp_paths = [Path(f"{path}.tmp.{os.getpid()}") for path in output_paths]
    temp_bed, temp_support, temp_qc, temp_libraries = temp_paths
    rule_counts = Counter()
    motif_counts = Counter()
    bed_records = 0
    doubled_unoriented = 0
    annotation_resolved = 0

    try:
        with temp_bed.open("w") as bed_handle, gzip.open(
            temp_support, "wt", compresslevel=6
        ) as support_handle:
            support_header = [
                "chrom_star",
                "chrom_minimap2",
                "intron_start_1based",
                "intron_end_1based",
                "strand_star_code",
                "strand_in_bed",
                "star_motif_codes",
                "star_motif_names",
                "annotated_in_any_source",
                "filter_rule",
                "library_units_with_unique_reads",
                "total_unique_reads",
                "total_multimapping_reads",
                "maximum_STAR_overhang",
                "maximum_unique_reads_in_any_source",
            ] + [f"{name}_unique" for name, _path in units]
            support_handle.write("\t".join(support_header) + "\n")

            for row_number, ((key, (record, rule)), unit_values) in enumerate(
                zip(retained_rows, per_unit_unique), 1
            ):
                chrom, start, end, strand = key
                motif_mask, annotated, library_mask, total_unique, total_multi, max_oh, max_unit = record
                target_chrom = contig_map[chrom]
                strands = bed_strands(key)
                if strand == 0 and len(strands) == 1:
                    annotation_resolved += 1
                if len(strands) == 2:
                    doubled_unoriented += 1
                rule_counts[rule] += 1
                motif_codes = [x for x in range(7) if motif_mask & (1 << x)]
                for motif in motif_codes:
                    motif_counts[motif] += 1

                bed_start = start - 2
                bed_end = end + 1
                if bed_start < 0 or bed_end > target_lengths[target_chrom]:
                    fail(
                        f"junction outside target bounds: {target_chrom}:{start}-{end}"
                    )
                second_block_start = end - start + 2
                for orientation_index, orientation in enumerate(strands, 1):
                    suffix = "" if len(strands) == 1 else f"_{orientation_index}"
                    name = f"RETINA_JUNC_{row_number:09d}{suffix}"
                    fields = [
                        target_chrom,
                        str(bed_start),
                        str(bed_end),
                        name,
                        "0",
                        orientation,
                        str(bed_start),
                        str(bed_end),
                        "0",
                        "2",
                        "1,1",
                        f"0,{second_block_start}",
                    ]
                    bed_handle.write("\t".join(fields) + "\n")
                    bed_records += 1

                star_strand = "." if strand == 0 else ("+" if strand == 1 else "-")
                support_fields = [
                    chrom,
                    target_chrom,
                    str(start),
                    str(end),
                    str(strand),
                    ",".join(strand for strand in strands),
                    ",".join(map(str, motif_codes)),
                    ",".join(MOTIF_NAMES[x] for x in motif_codes),
                    str(int(bool(annotated))),
                    rule,
                    str(library_mask.bit_count()),
                    str(total_unique),
                    str(total_multi),
                    str(max_oh),
                    str(max_unit),
                ] + [str(x) for x in unit_values]
                support_handle.write("\t".join(support_fields) + "\n")

        with temp_libraries.open("w") as handle:
            handle.write("library_unit\tSJ_out_tab\n")
            for name, path in units:
                handle.write(f"{name}\t{path}\n")

        with temp_qc.open("w") as handle:
            handle.write("metric\tvalue\n")
            metrics = [
                ("library_units", len(units)),
                ("input_SJ_rows", input_rows),
                ("unique_junction_keys_seen", unique_keys_seen),
                ("retained_unique_junctions", len(retained_rows)),
                ("BED12_records", bed_records),
                ("retained_annotated", rule_counts["annotated"]),
                (
                    "retained_unannotated_canonical",
                    rule_counts["unannotated_canonical"],
                ),
                ("retained_noncanonical", rule_counts["noncanonical"]),
                ("strand0_resolved_from_STAR_annotation", annotation_resolved),
                ("strand0_emitted_on_both_strands", doubled_unoriented),
                ("rejected_unique_junctions", rejected["did_not_meet_filter"]),
                ("annotated_rule", "max_unique_in_any_source >= 3"),
                (
                    "unannotated_canonical_rule",
                    "STAR motif code 1-6; units >= 3; total_unique >= 10; max_overhang >= 12",
                ),
                (
                    "noncanonical_rule",
                    "STAR motif code 0 only; units > 3; total_unique > 50; max_overhang >= 20",
                ),
            ]
            for metric, value in metrics:
                handle.write(f"{metric}\t{value}\n")
            for motif in range(7):
                handle.write(
                    f"retained_with_motif_{motif}_{MOTIF_NAMES[motif]}\t{motif_counts[motif]}\n"
                )

        for temp, final in zip(temp_paths, output_paths):
            os.replace(temp, final)
    finally:
        for temp in temp_paths:
            if temp.exists():
                temp.unlink()

    print(f"Retained unique junctions: {len(retained_rows):,}")
    print(f"BED12 records: {bed_records:,}")
    print(f"BED12: {args.out_bed}")
    print(f"Support: {args.out_support}")
    print(f"QC: {args.out_qc}")


if __name__ == "__main__":
    main()
