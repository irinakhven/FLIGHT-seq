#!/usr/bin/env python3
"""Classify SIRV genomic alignments by agreement with the known Set 4 models.

The categories are hierarchical.  A read is first tested for an annotated
splice chain, then for compatible truncation, and finally for unannotated
junctions or junction combinations.  A short deletion is treated as an intron
only when it agrees with a truth junction; this handles the 20-bp SIRV708
micro-intron without turning arbitrary sequencing deletions into splice sites.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import pysam


ATTR_RE = re.compile(r'(\S+)\s+["\']?([^;"\']+)["\']?')


@dataclass(frozen=True)
class Model:
    identifier: str
    contig: str
    strand: str
    start: int
    end: int
    exons: tuple[tuple[int, int], ...]
    introns: tuple[tuple[int, int], ...]

    @property
    def end5(self) -> int:
        return self.end if self.strand == "-" else self.start

    @property
    def end3(self) -> int:
        return self.start if self.strand == "-" else self.end


def parse_attrs(text: str) -> dict[str, str]:
    result = {}
    for item in text.split(";"):
        match = ATTR_RE.fullmatch(item.strip())
        if match:
            result[match.group(1)] = match.group(2).strip()
    return result


def parse_truth(path: str) -> list[Model]:
    meta: dict[str, tuple[str, str, int, int]] = {}
    exons: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] not in {"transcript", "exon"}:
                continue
            attrs = parse_attrs(fields[8])
            tid = attrs.get("transcript_id") or attrs.get("ID")
            if not tid:
                continue
            start, end = int(fields[3]), int(fields[4])
            if fields[2] == "transcript":
                meta[tid] = (fields[0], fields[6], start, end)
            else:
                exons[tid].append((start, end))
    result = []
    for tid in sorted(set(meta) | set(exons)):
        coords = tuple(sorted(exons.get(tid, [])))
        if tid in meta:
            contig, strand, start, end = meta[tid]
        elif coords:
            contig, strand, start, end = "", ".", coords[0][0], coords[-1][1]
        else:
            continue
        if not coords:
            coords = ((start, end),)
        introns = tuple((a[1] + 1, b[0] - 1) for a, b in zip(coords, coords[1:]))
        result.append(Model(tid, contig, strand, start, end, coords, introns))
    return result


def close_junction(a: tuple[int, int], b: tuple[int, int], fuzzy: int) -> bool:
    return abs(a[0] - b[0]) <= fuzzy and abs(a[1] - b[1]) <= fuzzy


def read_introns(read: pysam.AlignedSegment, known: list[tuple[int, int]], fuzzy: int) -> tuple[tuple[int, int], ...]:
    refpos = read.reference_start + 1
    introns = []
    for op, length in read.cigartuples or []:
        if op in {0, 7, 8}:
            refpos += length
        elif op == 2:
            candidate = (refpos, refpos + length - 1)
            if any(close_junction(candidate, truth, fuzzy) for truth in known):
                introns.append(candidate)
            refpos += length
        elif op == 3:
            introns.append((refpos, refpos + length - 1))
            refpos += length
    return tuple(introns)


def chain_equal(observed: tuple[tuple[int, int], ...], expected: tuple[tuple[int, int], ...], fuzzy: int) -> bool:
    return len(observed) == len(expected) and all(close_junction(a, b, fuzzy) for a, b in zip(observed, expected))


def contiguous_subchain(observed: tuple[tuple[int, int], ...], expected: tuple[tuple[int, int], ...], fuzzy: int) -> bool:
    if not observed or len(observed) >= len(expected):
        return False
    width = len(observed)
    return any(chain_equal(observed, expected[i:i + width], fuzzy) for i in range(len(expected) - width + 1))


def aligned_bases(read: pysam.AlignedSegment) -> int:
    return sum(length for op, length in (read.cigartuples or []) if op in {0, 1, 7, 8})


def identity(read: pysam.AlignedSegment) -> float:
    matches = mismatches = insertions = deletions = 0
    for op, length in read.cigartuples or []:
        if op in {0, 7}:
            matches += length
        elif op == 8:
            mismatches += length
        elif op == 1:
            insertions += length
        elif op == 2:
            deletions += length
    if read.has_tag("NM") and not any(op == 8 for op, _ in (read.cigartuples or [])):
        nm = read.get_tag("NM")
        mismatches = max(0, nm - insertions - deletions)
        matches = max(0, matches - mismatches)
    denom = matches + mismatches + insertions + deletions
    return matches / denom if denom else 0.0


def classify(read: pysam.AlignedSegment, contig: str, models: list[Model], fuzzy: int) -> dict[str, object]:
    strand = "-" if read.is_reverse else "+"
    same = [m for m in models if m.contig == contig and m.strand == strand]
    known = [j for m in same for j in m.introns]
    introns = read_introns(read, known, fuzzy)
    start, end = read.reference_start + 1, read.reference_end

    chain_candidates = [m for m in same if chain_equal(introns, m.introns, fuzzy)]
    if chain_candidates:
        ranked = []
        for model in chain_candidates:
            end5 = end if strand == "-" else start
            end3 = start if strand == "-" else end
            d5, d3 = abs(end5 - model.end5), abs(end3 - model.end3)
            ranked.append((d5 + d3, max(d5, d3), model.identifier, model, d5, d3))
        _, _, _, best, d5, d3 = min(ranked)
        if d5 <= 50 and d3 <= 50:
            category = "exact_model_50bp"
        elif d5 <= 100 and d3 <= 100:
            category = "exact_model_100bp_only"
        else:
            category = "annotated_chain_end_discordant"
        return {"category": category, "best_truth": best.identifier, "d5": d5, "d3": d3,
                "n_introns": len(introns), "novel_junctions": 0}

    partial = []
    if introns:
        partial = [m for m in same if contiguous_subchain(introns, m.introns, fuzzy)
                   and start >= m.start - 100 and end <= m.end + 100]
    else:
        for model in same:
            if any(start >= exon_start - 100 and end <= exon_end + 100 for exon_start, exon_end in model.exons):
                partial.append(model)
    if partial:
        best = min(partial, key=lambda m: (abs(start - m.start) + abs(end - m.end), m.identifier))
        return {"category": "compatible_partial_structure", "best_truth": best.identifier,
                "d5": "", "d3": "", "n_introns": len(introns), "novel_junctions": 0}

    novel = sum(not any(close_junction(junction, truth, fuzzy) for truth in known) for junction in introns)
    if not same:
        category = "strand_incompatible"
    elif novel:
        category = "novel_junction_structure"
    else:
        category = "incompatible_known_junction_combo"
    return {"category": category, "best_truth": "", "d5": "", "d3": "",
            "n_introns": len(introns), "novel_junctions": novel}


def gate_memberships(cov: float, ident: float) -> list[str]:
    result = ["all_primary_sirv_alignments"]
    if ident >= 0.95:
        result.append("identity_0.95")
        for threshold in (0.80, 0.85, 0.90, 0.95):
            if cov >= threshold:
                result.append(f"coverage_{threshold:.2f}_identity_0.95")
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bam", required=True)
    parser.add_argument("--truth", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--fuzzy", type=int, default=5)
    args = parser.parse_args()

    models = parse_truth(args.truth)
    by_key: dict[tuple[str, str], list[Model]] = defaultdict(list)
    for model in models:
        by_key[(model.contig, model.strand)].append(model)

    prefix = Path(args.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    # rows are streamed to disk: 10x libraries carry millions of SIRV reads
    detail_fh = open(f"{prefix}.read_detail.tsv", "w", newline="")
    detail_writer = None
    summaries: dict[tuple[str, str, str], Counter] = defaultdict(Counter)
    target_counts: dict[tuple[str, str, str], Counter] = defaultdict(Counter)

    with pysam.AlignmentFile(args.bam, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            contig = bam.get_reference_name(read.reference_id)
            if not contig.startswith("SIRV"):
                continue
            strand = "-" if read.is_reverse else "+"
            qlen = read.query_length or 0
            cov = aligned_bases(read) / qlen if qlen else 0.0
            ident = identity(read)
            result = classify(read, contig, models, args.fuzzy)
            scope = "conventional" if re.fullmatch(r"SIRV[1-7]", contig) else "long"
            row = {
                "read_id": read.query_name, "contig": contig, "strand": strand,
                "start": read.reference_start + 1, "end": read.reference_end,
                "query_length": qlen, "aligned_query_bases": aligned_bases(read),
                "alignment_coverage": f"{cov:.6f}", "alignment_identity": f"{ident:.6f}",
                **result,
            }
            if detail_writer is None:
                detail_writer = csv.DictWriter(detail_fh, fieldnames=list(row), delimiter="\t")
                detail_writer.writeheader()
            detail_writer.writerow(row)
            for gate in gate_memberships(cov, ident):
                for current_scope in (scope, "all_sirv"):
                    key = (gate, current_scope, str(result["category"]))
                    summaries[key]["reads"] += 1
                    summaries[(gate, current_scope, "__total__")]["reads"] += 1
                    if result["best_truth"]:
                        target_counts[(gate, current_scope, str(result["best_truth"]))][str(result["category"])] += 1

    detail_fh.close()

    category_order = [
        "exact_model_50bp", "exact_model_100bp_only", "annotated_chain_end_discordant",
        "compatible_partial_structure", "incompatible_known_junction_combo",
        "novel_junction_structure", "strand_incompatible",
    ]
    gates = ["all_primary_sirv_alignments", "identity_0.95",
             "coverage_0.80_identity_0.95", "coverage_0.85_identity_0.95",
             "coverage_0.90_identity_0.95", "coverage_0.95_identity_0.95"]
    summary_rows = []
    for gate in gates:
        for scope in ("all_sirv", "conventional", "long"):
            total = summaries[(gate, scope, "__total__")]["reads"]
            for category in category_order:
                count = summaries[(gate, scope, category)]["reads"]
                summary_rows.append({"gate": gate, "scope": scope, "category": category,
                                     "reads": count, "percent": 100 * count / total if total else 0,
                                     "denominator": total})
    with open(f"{prefix}.summary.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    target_rows = []
    for (gate, scope, target), counts in sorted(target_counts.items()):
        target_rows.append({"gate": gate, "scope": scope, "truth_transcript": target,
                            **{category: counts[category] for category in category_order}})
    with open(f"{prefix}.target_summary.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(target_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(target_rows)


if __name__ == "__main__":
    main()
