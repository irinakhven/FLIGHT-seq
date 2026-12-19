#!/usr/bin/env python3
"""Collapse normalized GTF models by 3' end while holding 5' tolerance fixed.

Models must have an identical intron chain.  Within each chain, the longest
remaining model is the representative; models whose 5' end is within the fixed
5' tolerance and whose 3' end is within the tested tolerance are absorbed.
Read support is summed into the representative.
"""

from __future__ import annotations

import argparse
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


ATTR_RE = re.compile(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"')


@dataclass
class Model:
    tid: str
    chrom: str
    strand: str
    lines: list[list[str]]
    exons: list[tuple[int, int]]
    support: int

    @property
    def start(self) -> int:
        return min(a for a, _ in self.exons)

    @property
    def end(self) -> int:
        return max(b for _, b in self.exons)

    @property
    def fivep(self) -> int:
        return self.end if self.strand == "-" else self.start

    @property
    def threep(self) -> int:
        return self.start if self.strand == "-" else self.end

    @property
    def length(self) -> int:
        return sum(b - a + 1 for a, b in self.exons)

    @property
    def chain(self) -> tuple[tuple[int, int], ...]:
        ordered = sorted(self.exons)
        return tuple((ordered[i][1] + 1, ordered[i + 1][0] - 1) for i in range(len(ordered) - 1))


def attrs(text: str) -> dict[str, str]:
    return dict(ATTR_RE.findall(text))


def replace_attr(text: str, key: str, value: str) -> str:
    pat = re.compile(rf'({re.escape(key)}\s+")[^"]*(")')
    if pat.search(text):
        return pat.sub(rf'\g<1>{value}\g<2>', text)
    return text.rstrip().rstrip(";") + f'; {key} "{value}";'


def load_gtf(path: Path) -> tuple[list[str], list[Model]]:
    headers: list[str] = []
    grouped: dict[str, list[list[str]]] = defaultdict(list)
    order: list[str] = []
    for raw in path.read_text().splitlines():
        if not raw or raw.startswith("#"):
            if raw:
                headers.append(raw)
            continue
        fields = raw.split("\t")
        if len(fields) != 9:
            continue
        tid = attrs(fields[8]).get("transcript_id")
        if not tid:
            continue
        if tid not in grouped:
            order.append(tid)
        grouped[tid].append(fields)
    models: list[Model] = []
    for tid in order:
        lines = grouped[tid]
        exons = [(int(f[3]), int(f[4])) for f in lines if f[2] == "exon"]
        if not exons:
            continue
        a = attrs(lines[0][8])
        try:
            support = int(float(a.get("n_reads", "0")))
        except ValueError:
            support = 0
        models.append(Model(tid, lines[0][0], lines[0][6], lines, exons, support))
    return headers, models


def collapse(models: list[Model], end3_tolerance: int, end5_tolerance: int) -> tuple[list[Model], dict[str, list[str]]]:
    by_chain: dict[tuple, list[Model]] = defaultdict(list)
    for model in models:
        by_chain[(model.chrom, model.strand, model.chain)].append(model)
    kept: list[Model] = []
    absorbed: dict[str, list[str]] = {}
    for chain_models in by_chain.values():
        remaining = sorted(chain_models, key=lambda m: (-m.length, -m.support, m.tid))
        while remaining:
            rep = remaining.pop(0)
            members = [rep]
            rest: list[Model] = []
            for model in remaining:
                if abs(model.fivep - rep.fivep) <= end5_tolerance and abs(model.threep - rep.threep) <= end3_tolerance:
                    members.append(model)
                else:
                    rest.append(model)
            remaining = rest
            rep.support = sum(m.support for m in members)
            absorbed[rep.tid] = [m.tid for m in members]
            kept.append(rep)
    kept.sort(key=lambda m: (m.chrom, m.start, m.end, m.strand, m.tid))
    return kept, absorbed


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("input_gtf", type=Path)
    ap.add_argument("output_gtf", type=Path)
    ap.add_argument("--end3", type=int, required=True)
    ap.add_argument("--end5", type=int, default=100)
    args = ap.parse_args()
    headers, models = load_gtf(args.input_gtf)
    kept, absorbed = collapse(models, args.end3, args.end5)
    args.output_gtf.parent.mkdir(parents=True, exist_ok=True)
    with args.output_gtf.open("w") as out:
        out.write(f"##posthoc-3p-collapse source={args.input_gtf} end3={args.end3} end5={args.end5}\n")
        for header in headers:
            out.write(header + "\n")
        for model in kept:
            member_ids = ",".join(absorbed[model.tid])
            for fields in model.lines:
                fields = fields.copy()
                fields[8] = replace_attr(fields[8], "n_reads", str(model.support))
                fields[8] = replace_attr(fields[8], "collapsed_members", member_ids)
                out.write("\t".join(fields) + "\n")
    print(f"input_models\t{len(models)}")
    print(f"output_models\t{len(kept)}")
    print(f"absorbed_models\t{len(models) - len(kept)}")


if __name__ == "__main__":
    main()
