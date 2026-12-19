#!/usr/bin/env python3
"""Verify, summarize, and plot the Pigeon classifications used in Figure 1d."""

import argparse
from collections import Counter
import csv
import os
from pathlib import Path
import re


CLASSES = (
    ("full-splice_match", "FSM", "#346da1", "white", "Full splice match"),
    ("incomplete-splice_match", "ISM", "#95c9e3", "#222222", "Incomplete splice match"),
    ("novel_in_catalog", "NIC", "#f1a127", "#222222", "Novel in catalog"),
    ("novel_not_in_catalog", "NNC", "#db4234", "white", "Novel not in catalog"),
    ("antisense", "Antisense", "#9a5db5", "white", "Antisense"),
    ("genic_intron", "Gen. intr.", "#c6b391", "#222222", "Genic intron"),
    ("genic", "Gen. gen.", "#54ad54", "#222222", "Genic genomic"),
    ("intergenic", "Intergenic", "#4aac9f", "#222222", "Intergenic"),
    ("other", "Other", "#9e9c9c", "#222222", "Other"),
)
CLASS_KEYS = {entry[0] for entry in CLASSES}
MANIFEST_FIELDS = (
    "analysis", "annotation", "pigeon", "sample", "label", "protocol", "week",
    "classification", "groups",
)
SOURCE_FIELDS = (
    *MANIFEST_FIELDS[:-2], "category", "category_label",
    "model_count", "model_total", "model_percent",
    "flnc_support_count", "flnc_support_total", "flnc_support_percent",
    "deduplicated_read_count", "deduplicated_read_total", "deduplicated_read_percent",
)


def read_counts(classification, groups):
    models, reads, molecules = Counter(), Counter(), Counter()
    retained = {}
    with classification.open() as handle:
        columns = handle.readline().rstrip("\r\n").split("\t")
        model_ix = columns.index("isoform")
        category_ix = columns.index("structural_category")
        support_ix = columns.index("fl_assoc")
        sample_ix = [i for i, col in enumerate(columns) if col.startswith("FL.")]
        if not sample_ix:
            raise ValueError(f"{classification} has no FL.<sample> column")
        for line in handle:
            row = line.rstrip("\r\n").split("\t")
            model, category, support = row[model_ix], row[category_ix], int(row[support_ix])
            if model in retained:
                raise ValueError(f"Duplicate model {model} in {classification}")
            if support < 1 or support != sum(int(row[i]) for i in sample_ix):
                raise ValueError(f"Inconsistent FL support for {model} in {classification}")
            if category not in CLASS_KEYS:
                category = "other"
            models[category] += 1
            reads[category] += support
            retained[model] = category

    with groups.open() as handle:
        for line in handle:
            model, members = line.rstrip("\r\n").split("\t", 1)
            category = retained.pop(model, None)
            if category is not None:
                if not members:
                    raise ValueError(f"Empty collapse group for {model} in {groups}")
                molecules[category] += members.count(",") + 1
    if retained:
        raise ValueError(f"{len(retained):,} retained models have no collapse group in {groups}")
    return models, reads, molecules


def verify_pigeon_summary(classification, models, reads):
    filename = classification.name.removesuffix(".filtered_lite_classification.txt")
    summary = classification.with_name(f"{filename}.filtered.summary.txt")
    expected = {"isoform": {}, "read": {}}
    section = None
    for line in summary.read_text().splitlines():
        if line.startswith("Classifications, by "):
            section = expected[line.split()[-1]]
        elif section is not None:
            match = re.fullmatch(r"(.+?)\s*:\s+(\d+) \([\d.]+%\)", line)
            if match:
                section[match[1]] = int(match[2])
            elif not line and section:
                section = None
    for measure, counts in [("isoform", models), ("read", reads)]:
        for category, _, _, _, name in CLASSES:
            if counts[category] != expected[measure].get(name):
                raise ValueError(f"{summary} disagrees with {classification} for {measure}, {name}")


def summarize(args):
    def input_path(value):
        token = "${FLIGHTSEQ_DATA}/"
        if value.startswith(token):
            return args.data_root / value.removeprefix(token)
        return args.manifest.parent / value

    rows = []
    with args.manifest.open(newline="") as handle:
        manifest = list(csv.DictReader(handle, delimiter="\t"))
    for entry in manifest:
        if any(field not in entry for field in MANIFEST_FIELDS):
            raise ValueError(f"Required columns in {args.manifest}: {', '.join(MANIFEST_FIELDS)}")
        classification = input_path(entry["classification"])
        groups = input_path(entry["groups"])
        models, reads, molecules = read_counts(classification, groups)
        verify_pigeon_summary(classification, models, reads)
        totals = tuple(sum(counts.values()) for counts in (models, reads, molecules))
        if min(totals) < 1:
            raise ValueError(f"No retained models or support for {classification}")
        print(entry["analysis"], entry["sample"], *totals, flush=True)
        for category, label, _, _, _ in CLASSES:
            row = [entry[field] for field in MANIFEST_FIELDS[:-2]]
            row.extend((category, label))
            for counts, total in zip((models, reads, molecules), totals):
                count = counts[category]
                row.extend((count, total, f"{100 * count / total:.8f}"))
            rows.append(row)
    if not rows:
        raise ValueError(f"No libraries in {args.manifest}")
    with args.table.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(SOURCE_FIELDS)
        writer.writerows(rows)


def plot(args):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    with args.table.open(newline="") as handle:
        all_rows = [
            row for row in csv.DictReader(handle, delimiter="\t")
            if row["analysis"] == args.analysis
        ]
    plt.rcParams.update({
        "font.family": "Liberation Sans",
        "font.size": 6.4,
        "pdf.fonttype": 42,
        "axes.linewidth": 0.5,
    })
    fig = plt.figure(figsize=(2.60, 2.20), facecolor="white")
    ax = fig.add_axes((0.145, 0.178, 0.595, 0.665))
    positions = [0, 1, 2.37, 3.37]
    read_label = "Reads" if args.measure == "flnc_support" else "Dedup.\nreads"

    for pair, sample in enumerate(args.samples):
        rows = {r["category"]: r for r in all_rows if r["sample"] == sample}
        if rows.keys() != CLASS_KEYS:
            raise ValueError(f"Expected all Pigeon categories for {args.analysis}, {sample}")
        left, right = positions[2 * pair:2 * pair + 2]
        meta = rows["full-splice_match"]
        ax.text((left + right) / 2, 112.6, meta["protocol"], ha="center",
                va="bottom", fontweight="bold", clip_on=False, fontsize=6.9)
        ax.text((left + right) / 2, 108.0, meta["label"], ha="center",
                va="bottom", color="#3a3a3a", clip_on=False)
        for position, measure in ((left, "model"), (right, args.measure)):
            total = int(meta[f"{measure}_total"])
            bottom = 0.0
            for category, _, color, ink, _ in CLASSES:
                percentage = 100 * int(rows[category][f"{measure}_count"]) / total
                if percentage == 0:
                    continue
                ax.bar(position, percentage, bottom=bottom, color=color, width=0.56,
                       edgecolor="white", linewidth=0.31, zorder=3)
                printed = f"{percentage:.1f}"
                if float(printed) >= 4.5:
                    ax.text(position, bottom + percentage / 2, printed, color=ink,
                            ha="center", va="center", fontsize=6.0, zorder=4)
                bottom += percentage
            precision = 2 if measure == "model" else 1
            total_label = f"{total / 1e6:.{precision}f} M" if total >= 1e6 else f"{total:,}"
            ax.text(position, 101.0, total_label, ha="center", va="bottom",
                    fontsize=6.4, color="#444444", clip_on=False)

    ax.set(xlim=(-0.62, 3.99), ylim=(0, 100), yticks=range(0, 101, 20),
           xticks=positions, xticklabels=["Transcript\nmodels", read_label] * 2,
           ylabel="Share of classified features (%)")
    ax.tick_params(axis="x", length=0, pad=2.5, labelsize=5.75)
    ax.tick_params(axis="y", length=2, width=0.5, pad=1.6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", linewidth=0.38, color="#d5d5d5", zorder=0)
    fig.legend(
        [Patch(facecolor=entry[2]) for entry in CLASSES], [entry[1] for entry in CLASSES],
        loc="upper left", bbox_to_anchor=(0.752, 0.845), title="SQANTI3\ncategory",
        frameon=False, handlelength=0.75, handletextpad=0.48, labelspacing=0.34,
        borderaxespad=0, borderpad=0, fontsize=6.2, title_fontsize=6.25,
    )
    fig.savefig(args.figure, metadata={"Title": f"Figure 1d, {args.analysis}"})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    counts = commands.add_parser("summarize", help="build a verified source-data table")
    counts.add_argument("manifest", type=Path)
    counts.add_argument("table", type=Path)
    counts.add_argument("--data-root", type=Path,
                        default=Path(os.environ.get("FLIGHTSEQ_DATA", Path(__file__).resolve().parents[2] / "data")),
                        help="directory substituted for ${FLIGHTSEQ_DATA} in the manifest")
    counts.set_defaults(run=summarize)
    figure = commands.add_parser("plot", help="draw paired model and support bars for two libraries")
    figure.add_argument("table", type=Path)
    figure.add_argument("figure", type=Path)
    figure.add_argument("--analysis", required=True)
    figure.add_argument("--measure", choices=["flnc_support", "deduplicated_read"],
                        default="deduplicated_read")
    figure.add_argument("--samples", nargs=2, default=["10x_FL", "BD176c"])
    figure.set_defaults(run=plot)
    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
