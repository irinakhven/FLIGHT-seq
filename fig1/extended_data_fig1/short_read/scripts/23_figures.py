"""Draw every panel as its own vector file (PDF and SVG, editable text) and write the plotted numbers to source_data/.

Sizes are final print sizes for a 180 mm wide figure. Fonts: Arial, 6 to 8 pt. Where Arial is not installed, Liberation Sans
(same metrics) is embedded in the PDFs; the SVGs keep text as text and name Arial first.
Method order and colours follow Suppl. Fig. 1C: FLIGHT-seq, 10x v4, 10x v3.1, FLASH-seq.
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from percell import qc_exact
from pipeline_config import CFG, METHODS, PKG

D = CFG["DATA"]
S = json.load(open(f"{D}/summary.json"))
FIG, SRC = f"{PKG}/figures", f"{PKG}/source_data"
INK, GRID = "#2c292a", "#e6e4db"
plt.rcParams.update({
    "font.family": ["Arial", "Liberation Sans"], "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5, "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK,
    "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "pdf.fonttype": 42, "svg.fonttype": "none",
    "savefig.transparent": True, "legend.frameon": False, "axes.titlepad": 4, "axes.axisbelow": True,
})
DEPTH = 5000          # raw reads per cell of the per-cell panels
MINFRAC = 0.25        # a depth is drawn for a method only if at least a quarter of its QC-passed cells reach it
COUNT = {"exon": "Exonic reads", "exonintron": "Exonic + intronic reads"}
LEN = {"len_lt1500": "< 1.5 kb", "len_1500_3000": "1.5 to 3 kb", "len_3000_5000": "3 to 5 kb", "len_gt5000": "> 5 kb"}
M = {m["id"]: m for m in METHODS}


def mm(x):
    return x / 25.4


def new(w, h, ncols=1, nrows=1, **kw):
    return plt.subplots(nrows, ncols, figsize=(mm(w), mm(h)), layout="constrained", **kw)


def save(fig, folder, name):
    for ext in ("pdf", "svg"):
        fig.savefig(f"{FIG}/{folder}/{name}.{ext}")
    plt.close(fig)
    print("figure", folder, name)


def table(name, df):
    df.write_csv(f"{SRC}/{name}.csv")


def ygrid(ax):
    ax.grid(axis="y", color=GRID, linewidth=0.5)


def kfmt(v, _=None):
    return f"{v / 1000:g}k" if v >= 1000 else f"{v:g}"


def thousands(ax):
    ax.yaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")


# ---------------------------------------------------------------- curves against raw reads per cell
def curve_points(block, metric, method):
    pts = []
    for d, v in S[block][method].items():
        if d == "0" or v["n"] < 50:
            continue
        q = v["q"][metric]
        pts.append(dict(method=M[method]["label"], raw_reads_per_cell=int(d), cells=v["n"], pct_of_qc_cells=round(100 * v["frac"], 1),
                        median=q[2], q25=q[1], q75=q[3], drawn=v["frac"] >= MINFRAC))
    return sorted(pts, key=lambda p: p["raw_reads_per_cell"])


def curve_axis(ax, block, metric, methods, hollow=True):
    rows = []
    for m in methods:
        pts = curve_points(block, metric, m); rows += pts
        pts = [p for p in pts if p["drawn"]]
        x, y = [p["raw_reads_per_cell"] for p in pts], [p["median"] for p in pts]
        ax.plot(x, y, color=M[m]["colour"], linewidth=1.1, zorder=2)
        for p in pts:
            few = hollow and p["pct_of_qc_cells"] < 50
            ax.plot(p["raw_reads_per_cell"], p["median"], "o", markersize=3.2, markeredgewidth=0.8, zorder=3,
                    markeredgecolor=M[m]["colour"], markerfacecolor="white" if few else M[m]["colour"])
    drawn = [r for r in rows if r["drawn"]]
    xmax = max(r["raw_reads_per_cell"] for r in drawn)
    ax.set_xscale("log"); ax.set_xlim(820, xmax * 1.22)
    ax.set_xticks([t for t in (1000, 2500, 5000, 10000, 20000, 50000, 100000, 250000) if t <= xmax])
    ax.xaxis.set_major_formatter(kfmt); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ygrid(ax)
    return rows


def ytop(axes, rows, pad=1.06):
    """one y range for a row of facets: 0 to just above the highest drawn point"""
    axes[0].set_ylim(0, pad * max(r["median"] for r in rows if r["drawn"]))


def method_legend(fig, methods, extra=(), **kw):
    h = [Line2D([], [], color=M[m]["colour"], marker="o", markersize=3.2, linewidth=1.1, label=f"{M[m]['label']} ({M[m]['sample']})") for m in methods]
    fig.legend(handles=h + list(extra), loc="outside upper center", ncols=len(h) + len(extra), handlelength=1.6, columnspacing=1.2, handletextpad=0.5, **kw)


def genes_vs_reads(block, folder, name, xlabel, hollow):
    fig, axes = new(122, 58, ncols=2, sharey=True)
    rows = []
    for ax, (key, title) in zip(axes, COUNT.items()):
        r = curve_axis(ax, block, f"genes_{key}", [m["id"] for m in METHODS], hollow)
        rows += [dict(counting=title, **x) for x in r]
        ax.set_title(title); ax.set_xlabel(xlabel)
    axes[0].set_ylabel("Genes per cell (median)"); ytop(axes, rows); thousands(axes[0])
    if hollow:
        axes[1].legend(handles=[Line2D([], [], color="#7f7d7e", marker="o", markersize=3.2, markerfacecolor="white", markeredgewidth=0.8, linewidth=0,
                                       label="fewer than half of\nthe cells reach this depth")], loc="lower right", handletextpad=0.2, borderaxespad=0.2)
    method_legend(fig, [m["id"] for m in METHODS])
    save(fig, folder, name); table(name, pl.DataFrame(rows))


# ---------------------------------------------------------------- violins at a fixed number of raw reads
def violin_axis(ax, values, methods, counts=True, fmt="{:,.0f}"):
    """values: {method id: array}. Violin over the 0.5th to 99.5th percentile, box = quartiles, whiskers = 5th and 95th."""
    for i, m in enumerate(methods):
        v = np.asarray(values[m], dtype=float); c = M[m]["colour"]
        lo, hi = np.percentile(v, [0.5, 99.5])
        parts = ax.violinplot([v[(v >= lo) & (v <= hi)]], positions=[i], widths=0.82, showextrema=False)
        for b in parts["bodies"]:
            b.set_facecolor(c); b.set_alpha(0.32); b.set_edgecolor("none")
        ax.boxplot([v], positions=[i], widths=0.24, whis=(5, 95), showfliers=False, patch_artist=True,
                   boxprops=dict(facecolor="white", edgecolor=c, linewidth=0.9), whiskerprops=dict(color=c, linewidth=0.9),
                   capprops=dict(color=c, linewidth=0.9), medianprops=dict(color=INK, linewidth=1.1))
        ax.annotate(fmt.format(np.median(v)), (i, np.percentile(v, 99.5)), xytext=(0, 2.5), textcoords="offset points", ha="center", va="bottom", fontsize=6)
    ax.set_xticks(range(len(methods)))
    ax.set_xlim(-0.6, len(methods) - 0.4); ygrid(ax)
    return max(np.percentile(np.asarray(values[m], dtype=float), 99.5) for m in methods)


def tick_labels(ax, methods, n, frac=None):
    lab = []
    for m in methods:
        t = f"{M[m]['label']}\n{M[m]['sample']}\n{n[m]:,}"
        lab.append(t + (f"\n({frac[m]:.0f}%)" if frac else ""))
    ax.set_xticklabels(lab)


def percell(depth):
    return {m["id"]: qc_exact(m, depth) for m in METHODS}


def genes_violins(depth, folder, name):
    cells = percell(depth); ids = [m["id"] for m in METHODS]
    n = {m: cells[m].height for m in ids}; frac = {m: 100 * S["exact"][m][str(depth)]["frac"] for m in ids}
    fig, axes = new(118, 62, ncols=2, sharey=True)
    top = 0
    for ax, (key, title) in zip(axes, COUNT.items()):
        top = max(top, violin_axis(ax, {m: cells[m][f"genes_{key}"].to_numpy() for m in ids}, ids))
        tick_labels(ax, ids, n, frac); ax.set_title(title)
    axes[0].set_ylabel(f"Genes per cell at {depth:,} raw reads"); axes[0].set_ylim(0, 1.12 * top); thousands(axes[0])
    save(fig, folder, name)
    table(name, pl.concat([cells[m].select(pl.lit(M[m]["label"]).alias("method"), "lib", "cell", pl.lit(depth).alias("raw_reads"), "genes_exon", "genes_exonintron") for m in ids]))


def single_violin(metric, ylabel, folder, name, depth=DEPTH, fmt="{:.1f}%"):
    cells = percell(depth); ids = [m["id"] for m in METHODS]
    fig, ax = new(60, 62)
    top = violin_axis(ax, {m: cells[m][metric].to_numpy() for m in ids}, ids, fmt=fmt)
    tick_labels(ax, ids, {m: cells[m].height for m in ids}); ax.set_ylabel(ylabel); ax.set_ylim(0, 1.12 * top)
    save(fig, folder, name)
    table(name, pl.concat([cells[m].select(pl.lit(M[m]["label"]).alias("method"), "lib", "cell", pl.lit(depth).alias("raw_reads"), metric) for m in ids]))


def umis_and_duplicates():
    ids = ["flight", "tenx_v4", "tenx_v3"]     # FLASH-seq has no 3' UMI
    cells = {m: qc_exact(M[m], DEPTH) for m in ids}
    fig, axes = new(118, 62, ncols=2, width_ratios=[1, 1.15])
    top = violin_axis(axes[0], {m: cells[m]["umis_exonintron"].to_numpy() for m in ids}, ids)
    tick_labels(axes[0], ids, {m: cells[m].height for m in ids})
    axes[0].set_ylabel(f"UMIs per cell at {DEPTH:,} raw reads"); axes[0].set_ylim(0, 1.12 * top); thousands(axes[0]); axes[0].set_title("Molecules detected")
    rows = curve_axis(axes[1], "exact", "dup_exonintron", ids); ytop(axes[1:], rows, 1.1)
    axes[1].set_ylabel("Duplicate reads (% of gene-assigned reads)"); axes[1].set_xlabel("Raw reads per cell"); axes[1].set_title("PCR duplicates")
    axes[1].legend(handles=[Line2D([], [], color=M[m]["colour"], marker="o", markersize=3.2, linewidth=1.1, label=M[m]["label"]) for m in ids], loc="upper left", handlelength=1.6)
    save(fig, "main", "SF1C_3_umis_and_duplicates")
    table("SF1C_3a_umis_per_cell", pl.concat([cells[m].select(pl.lit(M[m]["label"]).alias("method"), "lib", "cell", pl.lit(DEPTH).alias("raw_reads"), "umis_exon", "umis_exonintron") for m in ids]))
    table("SF1C_3b_duplicate_share", pl.DataFrame(rows))


# ---------------------------------------------------------------- where the reads of a cell go
FATE = [("exonic_pct", "Exons of one gene", "#4a4a49", "white"), ("intronic_pct", "Introns of one gene", "#5b4fab", "white"),
        ("ambiguous_pct", "Several genes", "#dc9f14", INK), ("nogene_pct", "No gene (intergenic or antisense)", "#c82240", "white"),
        ("multi_pct", "Multi-mapped", "#b4b2a9", INK), ("unmapped_pct", "Unmapped", "#e6e4db", INK)]


def read_fate():
    ids = [m["id"] for m in METHODS]
    fig, ax = new(120, 46)
    rows = []
    for i, m in enumerate(ids):
        share = S["exact"][m][str(DEPTH)]["share"]; left = 0   # share of all raw reads of the cells; adds up to 100
        for k, label, colour, ink in FATE:
            w = share[k]
            ax.barh(i, w, left=left, height=0.62, color=colour, edgecolor="white", linewidth=0.6)
            if w >= 5:
                ax.text(left + w / 2, i, f"{w:.0f}%", ha="center", va="center", fontsize=6, color=ink)
            rows.append(dict(method=M[m]["label"], category=label, pct_of_raw_reads=round(w, 2)))
            left += w
    ax.set_yticks(range(len(ids))); ax.set_yticklabels([f"{M[m]['label']} ({M[m]['sample']})" for m in ids]); ax.invert_yaxis()
    ax.set_xlim(0, 100); ax.set_xlabel(f"Raw reads (%), cells cut to {DEPTH:,} reads"); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    fig.legend(handles=[Patch(facecolor=c, label=l) for _, l, c, _ in FATE], loc="outside upper center", ncols=3, handlelength=1, handleheight=0.9, columnspacing=1.2)
    save(fig, "main", "SF1C_4_read_fate"); table("SF1C_4_read_fate", pl.DataFrame(rows))


# ---------------------------------------------------------------- read position along transcripts, by transcript length
def gb_curve(method, which, b):
    return np.mean([S["genebody"][lib][which][b] for lib in M[method]["libs"]], axis=0)


def coverage(series, folder, name):
    """series: list of (label, method id, which, line style)"""
    fig, axes = new(180, 52, ncols=4, sharey=True)
    x = np.arange(1, 101); rows = []
    for ax, (b, title) in zip(axes, LEN.items()):
        for label, m, which, ls in series:
            y = gb_curve(m, which, b)
            ax.plot(x, y, color=M[m]["colour"], linewidth=1.1, linestyle=ls)
            rows += [dict(series=label, transcript_length=title, transcripts=S["genebody_n"][b], position_pct=int(i), relative_coverage=round(float(v), 4)) for i, v in zip(x, y)]
        ax.set_title(f"{title} (n = {S['genebody_n'][b]:,})"); ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100]); ax.set_xticklabels(["5'", "50%", "3'"])
        ax.axhline(1, color="#888881", linewidth=0.5, linestyle=(0, (2, 2)), zorder=1); ygrid(ax)
    axes[0].set_ylabel("Coverage relative to\nthe transcript average"); axes[0].set_ylim(bottom=0)
    fig.supxlabel("Position along the canonical transcript", fontsize=7)
    fig.legend(handles=[Line2D([], [], color=M[m]["colour"], linewidth=1.1, linestyle=ls, label=label) for label, m, _, ls in series],
               loc="outside upper center", ncols=len(series), handlelength=2.2, columnspacing=1.4)
    save(fig, folder, name); table(name, pl.DataFrame(rows))


# ---------------------------------------------------------------- cell classes
CLASSES = [("Photoreceptors", "Photoreceptors", "#3d5a80"), ("Bipolar", "Bipolar cells", "#98c1d9"), ("Muller glia / progenitors", "Müller glia, progenitors", "#81b29a"),
           ("Amacrine / horizontal", "Amacrine, horizontal cells", "#f2cc8f"), ("Other", "Other", "#c9c7bd")]


def cell_classes():
    ids = [m["id"] for m in METHODS]
    fig, axes = new(160, 56, ncols=2, width_ratios=[1, 1.05])
    ax = axes[0]; rows = []
    for i, m in enumerate(ids):
        comp = S["celltype"][m]["broad_composition"]; tot = sum(comp.values()); left = 0
        for key, label, colour in CLASSES:
            w = 100 * comp.get(key, 0) / tot
            ax.barh(i, w, left=left, height=0.62, color=colour, edgecolor="white", linewidth=0.6)
            if w >= 7:
                ax.text(left + w / 2, i, f"{w:.0f}%", ha="center", va="center", fontsize=6, color="white" if key == "Photoreceptors" else INK)
            rows.append(dict(method=M[m]["label"], cell_class=label, cells=comp.get(key, 0), pct_of_qc_cells=round(w, 2)))
            left += w
    ax.set_yticks(range(len(ids))); ax.set_yticklabels([M[m]["label"] for m in ids]); ax.invert_yaxis(); ax.set_xlim(0, 100)
    ax.set_xlabel("QC-passed cells (%)"); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0); ax.set_title("Cell class composition")
    ax.legend(handles=[Patch(facecolor=c, label=l) for _, l, c in CLASSES], loc="upper center", bbox_to_anchor=(0.5, -0.3), ncols=2, handlelength=1, handleheight=0.9, columnspacing=1.2)
    ax = axes[1]; rows2 = []
    shown = [c for c in CLASSES if c[0] != "Other"]
    for j, (key, label, _) in enumerate(shown):
        for k, m in enumerate(ids):
            v = S["celltype"][m]["by_broad"].get(key, {}).get(str(DEPTH))
            if v:
                ax.plot(j + (k - 1.5) * 0.17, v["genes_exonintron"], "o", color=M[m]["colour"], markersize=4)
                rows2.append(dict(method=M[m]["label"], cell_class=label, cells=v["n"], median_genes_exon=v["genes_exon"], median_genes_exonintron=v["genes_exonintron"]))
    ax.set_xticks(range(len(shown))); ax.set_xticklabels([l.replace(", ", ",\n") for _, l, _ in shown]); ax.set_xlim(-0.5, len(shown) - 0.5)
    ax.set_ylabel(f"Genes per cell at {DEPTH:,} raw reads\n(median, exonic + intronic)"); ax.set_ylim(0, 1.1 * max(r["median_genes_exonintron"] for r in rows2)); thousands(ax)
    ygrid(ax); ax.set_title("Genes detected within a class")
    ax.legend(handles=[Line2D([], [], color=M[m]["colour"], marker="o", markersize=4, linewidth=0, label=M[m]["label"]) for m in ids], loc="lower right", ncols=2, columnspacing=1, handletextpad=0.3)
    save(fig, "extended", "ext_4_cell_classes")
    table("ext_4a_cell_class_composition", pl.DataFrame(rows)); table("ext_4b_genes_by_cell_class", pl.DataFrame(rows2))


def umis_vs_reads():
    ids = ["flight", "tenx_v4", "tenx_v3"]
    fig, axes = new(122, 58, ncols=2, sharey=True); rows = []
    for ax, (key, title) in zip(axes, COUNT.items()):
        rows += [dict(counting=title, **x) for x in curve_axis(ax, "exact", f"umis_{key}", ids)]
        ax.set_title(title); ax.set_xlabel("Raw reads per cell")
    axes[0].set_ylabel("UMIs per cell (median)"); ytop(axes, rows); thousands(axes[0])
    method_legend(fig, ids)
    save(fig, "extended", "ext_2_umis_vs_raw_reads"); table("ext_2_umis_vs_raw_reads", pl.DataFrame(rows))


if __name__ == "__main__":
    for d in (f"{FIG}/main", f"{FIG}/extended", SRC):
        os.makedirs(d, exist_ok=True)
    allm = [(f"{m['label']} ({m['sample']})", m["id"], "all", "-") for m in METHODS]
    genes_vs_reads("exact", "main", "SF1C_1_genes_vs_raw_reads", "Raw reads per cell", True)
    genes_violins(DEPTH, "main", "SF1C_2_genes_at_5000_raw_reads")
    umis_and_duplicates()
    read_fate()
    single_violin("mito_pct", f"Mitochondrial reads at {DEPTH:,} raw reads\n(% of exonic reads)", "main", "SF1C_5_mitochondrial_share")
    coverage(allm, "main", "SF1C_6_coverage_by_transcript_length")
    genes_vs_reads("mean", "extended", "ext_1_genes_vs_mean_raw_reads", "Mean raw reads per cell (all cells kept)", False)
    umis_vs_reads()
    genes_violins(10000, "extended", "ext_3_genes_at_10000_raw_reads")
    cell_classes()
    single_violin("ribo_pct", f"Ribosomal protein reads at {DEPTH:,} raw reads\n(% of exonic reads)", "extended", "ext_5_ribosomal_share")
    coverage([("FLASH-seq, all reads", "flash", "all", "-"), ("FLASH-seq, internal reads", "flash", "internal", (0, (4, 1.5))), ("FLASH-seq, 5' UMI reads", "flash", "umi", (0, (1, 1.2)))],
             "extended", "ext_6_flash_internal_vs_umi_coverage")
