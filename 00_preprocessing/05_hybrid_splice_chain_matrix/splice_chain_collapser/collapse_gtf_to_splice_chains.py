#!/usr/bin/env python3
"""Collapse transcript models that differ only at their outer ends.

Multi-exon models are grouped by chromosome, strand and complete intron chain.
Mono-exon models have an empty chain, so they are grouped only when their
genomic intervals overlap on the same chromosome and strand. All associated
gene labels are retained: identical genomic structures cannot be distinguished
by the reads merely because annotation assigned them to different genes.

The output is an ordinary GTF containing one representative transcript per
chain unit, plus auditable chain/member tables.  It can therefore be consumed
unchanged by ``isoform_matrix_builder_gencode.py``; UMI correction then occurs
at chain level rather than model level.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import pandas as pd


Exon = Tuple[int, int]  # zero-based, half-open
Chain = Tuple[Tuple[int, int], ...]


def parse_attrs(text: str) -> tuple[dict[str, str], list[str]]:
    attrs: dict[str, str] = {}
    tags: list[str] = []
    for raw in text.split(";"):
        raw = raw.strip()
        if not raw or " " not in raw:
            continue
        key, value = raw.split(None, 1)
        value = value.strip().strip('"')
        if key == "tag":
            tags.append(value)
        else:
            attrs[key] = value
    return attrs, tags


def fmt_attrs(attrs: dict[str, str], tags: Sequence[str]) -> str:
    preferred = [
        "gene_id", "transcript_id", "gene_name", "transcript_name",
        "gene_type", "transcript_type", "level", "transcript_support_level",
        "source", "structural_category", "novelty_class", "subcategory",
        "associated_transcript", "chain_id", "representative_transcript_id",
        "representative_source", "chain_member_count", "chain_sources",
        "chain_source_class",
    ]
    parts = []
    seen = set()
    for key in preferred + sorted(attrs):
        if key in seen or key not in attrs or attrs[key] == "":
            continue
        seen.add(key)
        value = str(attrs[key]).replace('"', "'")
        parts.append(f'{key} "{value}";')
    parts.extend(f'tag "{str(tag).replace(chr(34), chr(39))}";' for tag in tags)
    return " ".join(parts)


def intron_chain(exons: Sequence[Exon], strand: str) -> Chain:
    if len(exons) < 2:
        return ()
    chain = tuple((exons[i][1], exons[i + 1][0]) for i in range(len(exons) - 1))
    return chain[::-1] if strand == "-" else chain


def transcript_ends(exons: Sequence[Exon], strand: str) -> tuple[int, int]:
    return ((exons[0][0], exons[-1][1]) if strand == "+"
            else (exons[-1][1], exons[0][0]))


def gene_key(attrs: dict[str, str], tx: str) -> str:
    for key in ("gene_name", "associated_gene", "gene_id"):
        value = attrs.get(key, "").strip()
        if value and value.lower() not in {"na", "nan", "novel"}:
            return value
    # Unknown-gene models must not all collapse into one unit.
    return f"UNASSIGNED::{tx}"


def source_of(attrs: dict[str, str]) -> str:
    source = attrs.get("source", "").strip().lower()
    return source or "gencode"


@dataclass
class Model:
    tx: str
    chrom: str = ""
    strand: str = "+"
    attrs: dict[str, str] = field(default_factory=dict)
    tags: list[str] = field(default_factory=list)
    exons: list[Exon] = field(default_factory=list)

    @property
    def gene(self) -> str:
        return gene_key(self.attrs, self.tx)

    @property
    def source(self) -> str:
        return source_of(self.attrs)

    @property
    def chain(self) -> Chain:
        return intron_chain(self.exons, self.strand)


def load_gtf(path: str) -> tuple[dict[str, Model], list[str]]:
    models: dict[str, Model] = {}
    headers: list[str] = []
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                headers.append(line.rstrip("\n"))
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] not in {"transcript", "exon"}:
                continue
            attrs, tags = parse_attrs(fields[8])
            tx = attrs.get("transcript_id", "")
            if not tx:
                continue
            model = models.setdefault(tx, Model(tx=tx))
            model.chrom = fields[0]
            model.strand = fields[6] if fields[6] in {"+", "-"} else "+"
            if fields[2] == "transcript" or not model.attrs:
                model.attrs = attrs
                model.tags = tags
            if fields[2] == "exon":
                model.exons.append((int(fields[3]) - 1, int(fields[4])))
    bad = []
    for tx, model in models.items():
        model.exons.sort()
        if not model.exons:
            bad.append(tx)
    for tx in bad:
        del models[tx]
    return models, headers


def load_support(path: str | None) -> dict[str, float]:
    if not path:
        return {}
    if not os.path.isfile(path):
        raise FileNotFoundError(path)
    sep = "\t"
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            sep = "\t" if "\t" in line else ","
            break
    frame = pd.read_csv(path, sep=sep, comment="#")
    ids = frame.iloc[:, 0].astype(str)
    values = pd.to_numeric(frame.iloc[:, 1], errors="coerce").fillna(0.0)
    return dict(zip(ids, values))


def tag_rank(model: Model) -> int:
    tags = set(model.tags)
    if any(x == "MANE_Select" or x.startswith("MANE_Select") for x in tags):
        return 0
    if "Ensembl_canonical" in tags:
        return 1
    if "basic" in tags:
        return 2
    return 3


def numeric_rank(value: str, missing: int = 99) -> int:
    match = re.search(r"\d+", str(value or ""))
    return int(match.group()) if match else missing


def choose_representative(members: Sequence[Model], priority: dict[str, int],
                          support: dict[str, float]) -> Model:
    def count(tx: str) -> float:
        return support.get(tx, support.get(tx.split(".")[0], 0.0))
    return min(members, key=lambda m: (
        priority.get(m.source, len(priority) + 1), -count(m.tx), tag_rank(m),
        numeric_rank(m.attrs.get("transcript_support_level", "")),
        numeric_rank(m.attrs.get("level", "")), m.tx,
    ))


def mono_components(models: Sequence[Model]) -> Iterable[list[Model]]:
    ordered = sorted(models, key=lambda m: (m.exons[0][0], m.exons[-1][1], m.tx))
    current: list[Model] = []
    current_end = -1
    for model in ordered:
        start, end = model.exons[0][0], model.exons[-1][1]
        if current and start >= current_end:  # touching only at a boundary is not overlap
            yield current
            current = []
            current_end = -1
        current.append(model)
        current_end = max(current_end, end)
    if current:
        yield current


def stable_chain_id(kind: str, chrom: str, strand: str, gene: str,
                    signature: object) -> str:
    payload = json.dumps([kind, chrom, strand, gene, signature], separators=(",", ":"))
    digest = hashlib.sha1(payload.encode()).hexdigest()[:14]
    safe_gene = re.sub(r"[^A-Za-z0-9_.-]+", "_", gene)[:35].strip("_") or "gene"
    return f"{kind}_{safe_gene}_{digest}"


def build_groups(models: dict[str, Model]) -> list[tuple[str, list[Model]]]:
    spliced: dict[tuple, list[Model]] = defaultdict(list)
    mono: dict[tuple, list[Model]] = defaultdict(list)
    for model in models.values():
        if model.chain:
            spliced[(model.chrom, model.strand, model.chain)].append(model)
        else:
            mono[(model.chrom, model.strand)].append(model)
    groups: list[tuple[str, list[Model]]] = []
    for (chrom, strand, chain), members in spliced.items():
        genes = ",".join(sorted({m.gene for m in members}))
        cid = stable_chain_id("SC", chrom, strand, genes, chain)
        groups.append((cid, members))
    for (chrom, strand), candidates in mono.items():
        for members in mono_components(candidates):
            span = (min(m.exons[0][0] for m in members),
                    max(m.exons[-1][1] for m in members))
            genes = ",".join(sorted({m.gene for m in members}))
            cid = stable_chain_id("ME", chrom, strand, genes, span)
            groups.append((cid, members))
    groups.sort(key=lambda item: (item[1][0].chrom, item[1][0].exons[0][0], item[0]))
    return groups


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_gtf")
    parser.add_argument("-o", "--output-prefix", required=True)
    parser.add_argument("--source-priority", default="gencode",
                        help="comma-separated representative priority; for the joint "
                             "analysis use flightcollapse,gencode")
    parser.add_argument("--support", default=None,
                        help="optional two-column transcript/count file used within a source")
    args = parser.parse_args()

    t0 = time.time()
    out = Path(args.output_prefix)
    out.parent.mkdir(parents=True, exist_ok=True)
    priorities = [x.strip().lower() for x in args.source_priority.split(",") if x.strip()]
    priority = {source: i for i, source in enumerate(priorities)}
    print(f"Reading catalogue: {args.input_gtf}", flush=True)
    models, headers = load_gtf(args.input_gtf)
    support = load_support(args.support)
    groups = build_groups(models)
    print(f"Loaded {len(models):,} models; writing {len(groups):,} chain units", flush=True)

    members_path = Path(f"{out}_chain_members.tsv")
    meta_path = Path(f"{out}_chain_metadata.tsv")
    gtf_path = Path(f"{out}.gtf")
    counts = Counter()

    with gtf_path.open("w") as gtf, members_path.open("w") as member_fh, meta_path.open("w") as meta_fh:
        gtf.write("##description: transcript models collapsed to gene-aware splice-chain units\n")
        gtf.write(f"##input: {args.input_gtf}\n")
        gtf.write(f"##representative_source_priority: {','.join(priorities)}\n")
        member_fh.write("chain_id\tmember_transcript_id\trepresentative_transcript_id\tgene\tchrom\tstrand\t"
                        "member_source\trepresentative_source\ttss\ttts\texons\n")
        meta_fh.write("chain_id\trepresentative_transcript_id\tgene\tchrom\tstrand\tchain_type\t"
                      "genes\tmember_count\tsources\tsource_class\trepresentative_source\tmin_tss\tmax_tss\t"
                      "min_tts\tmax_tts\texons\tintrons\n")
        for chain_id, members in groups:
            rep = choose_representative(members, priority, support)
            sources = sorted({m.source for m in members})
            genes = sorted({m.gene for m in members})
            source_class = "shared" if len(sources) > 1 else sources[0]
            kind = "spliced_chain" if rep.chain else "monoexon_overlap"
            counts[kind] += 1
            counts[f"source::{source_class}"] += 1
            if len(members) > 1:
                counts["collapsed_units"] += 1
                counts["models_removed"] += len(members) - 1

            attrs = dict(rep.attrs)
            attrs["transcript_id"] = chain_id
            attrs["transcript_name"] = chain_id
            attrs["source"] = source_class
            attrs["chain_id"] = chain_id
            attrs["representative_transcript_id"] = rep.tx
            attrs["representative_source"] = rep.source
            attrs["chain_member_count"] = str(len(members))
            attrs["chain_sources"] = ",".join(sources)
            attrs["chain_source_class"] = source_class
            attrs["chain_genes"] = ",".join(genes)
            attr_text = fmt_attrs(attrs, rep.tags)
            # A monoexon has no structural chain and is represented by the union
            # of its overlapping members. Otherwise a read near the end of a
            # non-representative member could be rejected solely because of the
            # representative's arbitrary outer boundary.
            unit_exons = (rep.exons if rep.chain else
                          [(min(m.exons[0][0] for m in members),
                            max(m.exons[-1][1] for m in members))])
            start, end = unit_exons[0][0], unit_exons[-1][1]
            gtf.write(f"{rep.chrom}\tchaincollapse\ttranscript\t{start + 1}\t{end}\t.\t"
                      f"{rep.strand}\t.\t{attr_text}\n")
            for exon_number, (s, e) in enumerate(unit_exons, 1):
                exon_attrs = dict(attrs)
                exon_attrs["exon_number"] = str(exon_number)
                gtf.write(f"{rep.chrom}\tchaincollapse\texon\t{s + 1}\t{e}\t.\t"
                          f"{rep.strand}\t.\t{fmt_attrs(exon_attrs, rep.tags)}\n")

            member_ends = [transcript_ends(m.exons, m.strand) for m in members]
            meta_fh.write(
                f"{chain_id}\t{rep.tx}\t{rep.gene}\t{rep.chrom}\t{rep.strand}\t{kind}\t"
                f"{','.join(genes)}\t{len(members)}\t{','.join(sources)}\t{source_class}\t{rep.source}\t"
                f"{min(x[0] for x in member_ends)}\t{max(x[0] for x in member_ends)}\t"
                f"{min(x[1] for x in member_ends)}\t{max(x[1] for x in member_ends)}\t"
                f"{len(unit_exons)}\t{len(rep.chain)}\n")
            for model, (tss, tts) in zip(members, member_ends):
                member_fh.write(
                    f"{chain_id}\t{model.tx}\t{rep.tx}\t{model.gene}\t{model.chrom}\t{model.strand}\t"
                    f"{model.source}\t{rep.source}\t{tss}\t{tts}\t{len(model.exons)}\n")

    summary = Path(f"{out}_chain_collapse_summary.txt")
    with summary.open("w") as handle:
        handle.write("SPLICE-CHAIN CATALOGUE COLLAPSE\n")
        handle.write("================================\n\n")
        handle.write(f"Input GTF: {args.input_gtf}\n")
        handle.write(f"Input transcript models: {len(models):,}\n")
        handle.write(f"Output chain units: {len(groups):,}\n")
        handle.write(f"Models removed by collapsing: {counts['models_removed']:,}\n")
        handle.write(f"Multi-member chain units: {counts['collapsed_units']:,}\n")
        handle.write(f"Spliced-chain units: {counts['spliced_chain']:,}\n")
        handle.write(f"Monoexon-overlap units: {counts['monoexon_overlap']:,}\n")
        handle.write("\nUnits by source class:\n")
        for key in sorted(k for k in counts if k.startswith("source::")):
            handle.write(f"- {key.split('::', 1)[1]}: {counts[key]:,}\n")
        handle.write("\nRules:\n")
        handle.write("- multi-exon: chromosome + strand + complete intron chain\n")
        handle.write("- monoexon: overlapping intervals within chromosome + strand\n")
        handle.write("- all associated gene labels are retained in chain metadata\n")
        handle.write(f"- representative source priority: {','.join(priorities)}\n")
        handle.write("- shared-source units retain a source='shared' label; representative_source records priority\n")
        handle.write(f"\nElapsed: {(time.time() - t0):.1f} seconds\n")
    print(f"Written: {gtf_path}\n         {members_path}\n         {meta_path}\n         {summary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
