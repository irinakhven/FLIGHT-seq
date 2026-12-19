#!/usr/bin/env python3
"""Relate expected SIRV transcript length to read-level structural fidelity."""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr


SEGMENT_RE = re.compile(r"^(.*)/(\d+)_(\d+)$")
CONVENTIONAL = {f"SIRV{i}" for i in range(1, 8)}
STRICT = {"incompatible_known_junction_combo", "novel_junction_structure", "strand_incompatible"}
CHAIN_END = {"exact_model_100bp_only", "annotated_chain_end_discordant"}


def segment_key(name: str) -> tuple[str, int, int]:
    match = SEGMENT_RE.match(name)
    if not match:
        return name, 0, 0
    return match.group(1), int(match.group(2)), int(match.group(3))


def best_assignment(name: str, choices: list[dict[str, str]]) -> dict[str, str] | None:
    _, start, end = segment_key(name)
    if not choices:
        return None
    return max(
        choices,
        key=lambda row: (
            max(0, min(end, int(row["seg_end"])) - max(start, int(row["seg_start"]))),
            -abs(start - int(row["seg_start"])) - abs(end - int(row["seg_end"])),
        ),
    )


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if not n:
        return 0.0, 0.0
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / den
    return 100 * (mid - half), 100 * (mid + half)


def length_bin(length: int) -> str:
    kb = length / 1000
    if kb < 0.5:
        return "0.2–0.5"
    if kb < 1.0:
        return "0.5–1"
    if kb < 1.5:
        return "1–1.5"
    if kb < 3.0:
        return "1.5–3"
    return f"{int(round(kb / 2) * 2)} kb"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--read-detail", required=True)
    parser.add_argument("--assignments", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--min-coverage", type=float, default=0.80)
    parser.add_argument("--min-identity", type=float, default=0.95)
    args = parser.parse_args()

    choices: dict[str, list[dict[str, str]]] = defaultdict(list)
    with open(args.assignments) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            base, start, end = segment_key(row["read_id"])
            row["seg_start"], row["seg_end"] = str(start), str(end)
            choices[base].append(row)

    counts: dict[str, Counter] = defaultdict(Counter)
    metadata: dict[str, dict[str, object]] = {}
    matched = unmatched = 0
    with open(args.read_detail) as handle:
        for read in csv.DictReader(handle, delimiter="\t"):
            if float(read["alignment_coverage"]) < args.min_coverage or float(read["alignment_identity"]) < args.min_identity:
                continue
            base, _, _ = segment_key(read["read_id"])
            assignment = best_assignment(read["read_id"], choices.get(base, []))
            if assignment is None:
                unmatched += 1
                continue
            matched += 1
            target = assignment["target"]
            category = read["category"]
            current = counts[target]
            current["reads"] += 1
            current["exact"] += category == "exact_model_50bp"
            current["chain_end"] += category in CHAIN_END
            current["partial"] += category == "compatible_partial_structure"
            current["strict"] += category in STRICT
            metadata[target] = {
                "target": target,
                "gene": assignment["gene"],
                "type": assignment["type"],
                "length_bp": int(assignment["target_length"]),
            }

    rows = []
    for target, counter in sorted(counts.items(), key=lambda item: metadata[item[0]]["length_bp"]):
        n = counter["reads"]
        broad = n - counter["exact"]
        broad_ci = wilson(broad, n)
        strict_ci = wilson(counter["strict"], n)
        rows.append({
            **metadata[target], "length_kb": metadata[target]["length_bp"] / 1000,
            "reads": n, "exact_reads": counter["exact"],
            "exact_percent": 100 * counter["exact"] / n,
            "chain_end_reads": counter["chain_end"], "chain_end_percent": 100 * counter["chain_end"] / n,
            "partial_reads": counter["partial"], "partial_percent": 100 * counter["partial"] / n,
            "strict_artifact_reads": counter["strict"], "strict_artifact_percent": 100 * counter["strict"] / n,
            "strict_ci_low": strict_ci[0], "strict_ci_high": strict_ci[1],
            "broad_nonfidelity_reads": broad, "broad_nonfidelity_percent": 100 * broad / n,
            "broad_ci_low": broad_ci[0], "broad_ci_high": broad_ci[1],
            "length_bin_kb": length_bin(int(metadata[target]["length_bp"])),
        })

    prefix = Path(args.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with open(f"{prefix}.by_target.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader(); writer.writerows(rows)

    bins: dict[str, Counter] = defaultdict(Counter)
    for row in rows:
        b = bins[row["length_bin_kb"]]
        for field in ("reads", "exact_reads", "chain_end_reads", "partial_reads", "strict_artifact_reads", "broad_nonfidelity_reads"):
            b[field] += int(row[field])
    order = ["0.2–0.5", "0.5–1", "1–1.5", "1.5–3", "4 kb", "6 kb", "8 kb", "10 kb", "12 kb"]
    bin_rows = []
    for label in order:
        b = bins[label]; n = b["reads"]
        if not n:
            continue
        bin_rows.append({"length_bin_kb": label, "reads": n,
                         "exact_percent": 100*b["exact_reads"]/n,
                         "chain_end_percent": 100*b["chain_end_reads"]/n,
                         "partial_percent": 100*b["partial_reads"]/n,
                         "strict_artifact_percent": 100*b["strict_artifact_reads"]/n})
    with open(f"{prefix}.by_length_bin.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(bin_rows[0]), delimiter="\t")
        writer.writeheader(); writer.writerows(bin_rows)

    stats_rows = []
    for scope, subset in (
        ("all", rows),
        ("conventional", [r for r in rows if r["gene"] in CONVENTIONAL]),
        ("long", [r for r in rows if r["gene"] not in CONVENTIONAL]),
    ):
        for outcome in ("broad_nonfidelity_percent", "strict_artifact_percent"):
            usable = [r for r in subset if r["reads"] >= 10]
            rho, pvalue = spearmanr([r["length_bp"] for r in usable], [r[outcome] for r in usable])
            stats_rows.append({"scope": scope, "outcome": outcome, "targets": len(usable),
                               "spearman_rho": rho, "pvalue": pvalue,
                               "matched_reads": matched, "unmatched_reads": unmatched})
    with open(f"{prefix}.stats.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(stats_rows[0]), delimiter="\t")
        writer.writeheader(); writer.writerows(stats_rows)

    colors = {"SIRV_isoform": "#1677B3", "long_SIRV": "#E57A1F"}
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), constrained_layout=True)
    outcomes = [("broad_nonfidelity_percent", "Not an exact full-length model (%)"),
                ("strict_artifact_percent", "Structurally discordant reads (%)")]
    for ax, (field, ylabel) in zip(axes, outcomes):
        for kind, label in (("SIRV_isoform", "Conventional isoforms"), ("long_SIRV", "Long SIRVs")):
            subset = [r for r in rows if r["type"] == kind]
            ax.scatter([r["length_kb"] for r in subset], [r[field] for r in subset],
                       s=[20 + 4*np.sqrt(r["reads"]) for r in subset], alpha=.68,
                       c=colors[kind], edgecolors="white", linewidths=.45, label=label)
        ax.set_xscale("log", base=2)
        ax.set_xlim(.16, 14)
        if field == "strict_artifact_percent":
            ax.set_ylim(-0.6, max(10, 1.18 * max(r[field] for r in rows)))
        else:
            ax.set_ylim(-2, 102)
        ax.set_xticks([.2, .5, 1, 2, 4, 6, 8, 12], ["0.2", "0.5", "1", "2", "4", "6", "8", "12"])
        ax.set_xlabel("Expected SIRV transcript length (kb)")
        ax.set_ylabel(ylabel)
        ax.grid(True, alpha=.22, linewidth=.7)
        rho = next(float(s["spearman_rho"]) for s in stats_rows if s["scope"] == "all" and s["outcome"] == field)
        p = next(float(s["pvalue"]) for s in stats_rows if s["scope"] == "all" and s["outcome"] == field)
        ax.text(.02, .97, f"Across targets: Spearman ρ={rho:.2f}, p={p:.2g}", transform=ax.transAxes,
                ha="left", va="top", fontsize=9.5)
    axes[0].set_title("A  End-to-end molecular fidelity", loc="left", weight="bold")
    axes[1].set_title("B  Novel/incompatible structure", loc="left", weight="bold")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(.5, 1.04))
    fig.suptitle("SIRV length dependence of apparent read artifacts\n0.80 alignment coverage / 0.95 identity", weight="bold", y=1.12)
    for ext in ("png", "pdf"):
        fig.savefig(f"{prefix}.{ext}", dpi=240, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
