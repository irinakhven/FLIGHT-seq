#!/usr/bin/env python3
"""Compare FlightCollapse novelty and three-sample reproducibility by aligner.

The per-sample novelty tables come from FlightCollapse ``*.models.tsv`` files.
The reproducibility tables come from the unchanged BD144 whole-genome matcher:
contig + strand + intron chain within 5 bp + 3' end within 100 bp, with the
5' end excluded.  The shell workflow creates the new JSON before invoking this
script; the version-matched pbmm2 JSON is supplied explicitly.
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path


SAMPLES = {
    "kin": "BD144_kin",
    "hm": "BD144_HM",
    "nd": "BD144_ND",
}
NATIVE_NOVEL = {"NIC", "NNC"}
SQANTI_NOVEL = {"novel_in_catalog", "novel_not_in_catalog"}


def models_path(root: Path, sample: str, prefix: str) -> Path:
    return root / "runs" / sample / "flightcollapse" / "full" / f"{prefix}.models.tsv"


def load_models(path: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"category", "structural_category", "n_reads", "n_molecules"}
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise SystemExit(f"{path}: missing columns {sorted(missing)}")
        for row in reader:
            try:
                support = int(float(row["n_reads"]))
            except (TypeError, ValueError):
                support = 0
            try:
                molecules = int(float(row["n_molecules"]))
            except (TypeError, ValueError):
                molecules = 0
            try:
                novel_sites = int(float(row.get("n_novel_splice_sites", "0") or 0))
            except (TypeError, ValueError):
                novel_sites = 0
            rows.append(
                {
                    "category": row["category"],
                    "structural_category": row["structural_category"],
                    "n_reads": support,
                    "n_molecules": molecules,
                    "novel_sites": novel_sites,
                }
            )
    return rows


def pct(num: int | float, den: int | float) -> float:
    return 100.0 * num / den if den else 0.0


def novelty_rows(old_root: Path, new_root: Path, thresholds: list[int]) -> list[dict[str, object]]:
    result: list[dict[str, object]] = []
    for alignment, root in (("pbmm2", old_root), ("minimap2_junction_guided", new_root)):
        for sample, prefix in SAMPLES.items():
            path = models_path(root, sample, prefix)
            if not path.is_file():
                raise SystemExit(f"missing FlightCollapse model table: {path}")
            models = load_models(path)
            for threshold in thresholds:
                kept = [m for m in models if int(m["n_reads"]) >= threshold]
                total = len(kept)
                total_reads = sum(int(m["n_reads"]) for m in kept)
                total_molecules = sum(int(m["n_molecules"]) for m in kept)
                native = [m for m in kept if m["category"] in NATIVE_NOVEL]
                sqanti = [m for m in kept if m["structural_category"] in SQANTI_NOVEL]
                novel_junction = [m for m in kept if int(m["novel_sites"]) > 0]
                result.append(
                    {
                        "alignment": alignment,
                        "sample": sample,
                        "min_reads": threshold,
                        "models": total,
                        "native_NIC_NNC_models": len(native),
                        "native_NIC_NNC_percent": pct(len(native), total),
                        "native_NIC_NNC_read_mass_percent": pct(
                            sum(int(m["n_reads"]) for m in native), total_reads
                        ),
                        "sqanti_NIC_NNC_models": len(sqanti),
                        "sqanti_NIC_NNC_percent": pct(len(sqanti), total),
                        "sqanti_NIC_NNC_read_mass_percent": pct(
                            sum(int(m["n_reads"]) for m in sqanti), total_reads
                        ),
                        "models_with_novel_splice_site": len(novel_junction),
                        "models_with_novel_splice_site_percent": pct(len(novel_junction), total),
                        "assigned_read_mass": total_reads,
                        "assigned_molecule_mass": total_molecules,
                    }
                )
    return result


def load_repro(path: Path) -> dict[str, object]:
    with path.open() as handle:
        data = json.load(handle)
    try:
        return data["callers"]["flightcollapse"]
    except KeyError as exc:
        raise SystemExit(f"{path}: no callers.flightcollapse entry") from exc


def repro_rows(old_json: Path, new_json: Path) -> list[dict[str, object]]:
    old = load_repro(old_json)
    new = load_repro(new_json)
    rows: list[dict[str, object]] = []
    common = sorted(
        set(old["by_threshold"]) & set(new["by_threshold"]), key=int
    )
    for threshold in common:
        pair: dict[str, dict[str, object]] = {}
        for alignment, entry in (("pbmm2", old), ("minimap2_junction_guided", new)):
            value = entry["by_threshold"][threshold]
            regions = value["regions"]
            at_least_two = sum(
                int(n) for members, n in regions.items() if len(members.split(",")) >= 2
            )
            pair[alignment] = {
                "structures": int(value["structures"]),
                "all_three": int(value["all_three"]),
                "pct_all_three": float(value["pct_all_three"]),
                "at_least_two": at_least_two,
                "pct_at_least_two": pct(at_least_two, int(value["structures"])),
            }
        for alignment in ("pbmm2", "minimap2_junction_guided"):
            cur = pair[alignment]
            other = pair["pbmm2"]
            rows.append(
                {
                    "alignment": alignment,
                    "min_reads": int(threshold),
                    **cur,
                    "delta_pct_all_three_vs_pbmm2": float(cur["pct_all_three"])
                    - float(other["pct_all_three"]),
                    "delta_pct_at_least_two_vs_pbmm2": float(cur["pct_at_least_two"])
                    - float(other["pct_at_least_two"]),
                }
            )
    return rows


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def by_key(rows: list[dict[str, object]], **wanted: object) -> dict[str, object]:
    for row in rows:
        if all(row.get(key) == value for key, value in wanted.items()):
            return row
    raise KeyError(wanted)


def write_report(
    path: Path,
    novelty: list[dict[str, object]],
    reproducibility: list[dict[str, object]],
    old_root: Path,
    new_root: Path,
) -> None:
    lines = [
        "# BD144 alignment-guidance effect on FlightCollapse calls",
        "",
        f"- pbmm2 comparator: `{old_root}`",
        f"- junction-guided minimap2: `{new_root}`",
        "- caller: FlightCollapse 0.4.6.dev0 with the same reference and evidence configuration",
        "",
        "## Novel isoform burden",
        "",
        "The primary definition is the SQANTI-compatible `novel_in_catalog` + "
        "`novel_not_in_catalog` fraction. FlightCollapse-native NIC + NNC and "
        "the fraction carrying a novel splice site are reported alongside it.",
        "",
        "| Minimum reads | Sample | pbmm2 SQANTI NIC+NNC | minimap2 SQANTI NIC+NNC | Change (percentage points) |",
        "|---:|---|---:|---:|---:|",
    ]
    for threshold in sorted({int(r["min_reads"]) for r in novelty}):
        for sample in SAMPLES:
            old = by_key(novelty, alignment="pbmm2", sample=sample, min_reads=threshold)
            new = by_key(
                novelty,
                alignment="minimap2_junction_guided",
                sample=sample,
                min_reads=threshold,
            )
            a = float(old["sqanti_NIC_NNC_percent"])
            b = float(new["sqanti_NIC_NNC_percent"])
            lines.append(f"| {threshold} | {sample} | {a:.2f}% | {b:.2f}% | {b-a:+.2f} |")

    lines += [
        "",
        "## Three-sample reproducibility",
        "",
        "Structures are matched by contig, strand, intron chain (±5 bp), and "
        "3′ end (±100 bp); the 5′ end is excluded.",
        "",
        "| Minimum reads | pbmm2 in all 3 | minimap2 in all 3 | Change (percentage points) | pbmm2 in ≥2 | minimap2 in ≥2 | Change (percentage points) |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for threshold in sorted({int(r["min_reads"]) for r in reproducibility}):
        old = by_key(reproducibility, alignment="pbmm2", min_reads=threshold)
        new = by_key(reproducibility, alignment="minimap2_junction_guided", min_reads=threshold)
        lines.append(
            f"| {threshold} | {float(old['pct_all_three']):.2f}% | "
            f"{float(new['pct_all_three']):.2f}% | "
            f"{float(new['delta_pct_all_three_vs_pbmm2']):+.2f} | "
            f"{float(old['pct_at_least_two']):.2f}% | "
            f"{float(new['pct_at_least_two']):.2f}% | "
            f"{float(new['delta_pct_at_least_two_vs_pbmm2']):+.2f} |"
        )

    lines += [
        "",
        "## Interpretation guardrail",
        "",
        "This is an alignment-pipeline comparison, not a guide-only causal "
        "experiment: pbmm2 and minimap2 differ in implementation and scoring. "
        "The short-read-consistency analysis of the BAMs should be used to "
        "support attribution to the junction guide.",
        "",
    ]
    path.write_text("\n".join(lines))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--old-root", required=True, type=Path)
    parser.add_argument("--new-root", required=True, type=Path)
    parser.add_argument("--old-json", required=True, type=Path)
    parser.add_argument("--new-json", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument(
        "--thresholds", type=int, nargs="+", default=[1, 2, 3, 5, 10, 20, 25, 100]
    )
    args = parser.parse_args()

    novelty = novelty_rows(args.old_root, args.new_root, sorted(set(args.thresholds)))
    reproducibility = repro_rows(args.old_json, args.new_json)
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.outdir / "novelty_by_sample_and_support.tsv", novelty)
    write_tsv(args.outdir / "reproducibility_by_support.tsv", reproducibility)
    write_report(
        args.outdir / "comparison_report.md",
        novelty,
        reproducibility,
        args.old_root,
        args.new_root,
    )
    print(args.outdir / "novelty_by_sample_and_support.tsv")
    print(args.outdir / "reproducibility_by_support.tsv")
    print(args.outdir / "comparison_report.md")


if __name__ == "__main__":
    main()
