#!/usr/bin/env python3
"""
fig_protocol_comparison_v2.py
=============================

FLIGHT-seq vs 10x long reads, isoform assignability against GENCODE v49, with
the libraries ranked by read length.

Main figure (selected cell libraries, nuclei excluded)
  a  Composition of ALL admitted reads per library, libraries ranked by mean
     read length within each protocol; the read-length strip on the right shares
     the rows. Hero segment = splice chain identical to exactly one GENCODE
     isoform; dark grey = intronic single-exon reads (no isoform information).
  b  Exactly ONE GENCODE isoform left, by number of GENCODE isoforms in the gene
     (all cell libraries; thin = library, bold = protocol median).
  c  Intronic single-exon reads per library (same libraries/order as a).
  d  Complete, unique molecules vs mean read length (all cell libraries).
Supplementary figure (every library, nuclei included and marked)
  a  Composition + read-length strip for all libraries.
  b  Complete, unique molecules vs mean read length, nuclei as open markers.

Read length = mean query length (incl. soft clips) of the admitted, UMI-deduplicated
molecules, counted by read_chain_ambiguity_scan.py on exactly the reads scored, so
length and assignability come from the same molecules. The unaligned fltnc mean
from sread_length_diagnostics is added to the source data where available.

Inputs (written by the v2 scans/summaries)
  summary_chain_v2/read_chain_ambiguity_chain_headline.tsv
  summary_chain_v2/read_chain_ambiguity_mono_headline.tsv
  summary_disc_v2/read_disc_junction_by_gclass.tsv
  results_chain_v2/<sample>/<sample>.chain_accounting.tsv   (read length)
  sread_length_diagnostics/sread_diagnostics_summary.tsv     (optional)
Sample groups / runs / material come from read_ambiguity_scan.CONFIG["samples"].

Outputs: <out_prefix>.{png,pdf,svg}, <out_prefix>_supplementary.{png,pdf,svg},
         <out_prefix>_source_data.tsv (all libraries)

CONFIG-driven, no argparse:  python fig_protocol_comparison_v2.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import read_ambiguity_scan as _RAS


# =============================================================================
BASE = f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity"
CONFIG = {
    "chain_headline": f"{BASE}/summary_chain_v2/read_chain_ambiguity_chain_headline.tsv",
    "mono_headline":  f"{BASE}/summary_chain_v2/read_chain_ambiguity_mono_headline.tsv",
    "disc_by_gclass": f"{BASE}/summary_disc_v2/read_disc_junction_by_gclass.tsv",
    "chain_results":  f"{BASE}/results_chain_v2",
    "sread_diag":     f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/sread_length_diagnostics/sread_diagnostics_summary.tsv",
    "out_prefix":     f"{BASE}/figures/fig_protocol_comparison_v2",

    # libraries shown in the main figure (panels a, c); order is set by read length
    "main_samples": {
        "FLIGHT-seq": ["BD67", "BD46", "BD176c", "BD117c", "BD69", "BD182c", "BD201c", "BD208a"],
        "10x": ["10x_SC", "Lib1450", "Lib1472"],
    },
    "main_groups": ["FLIGHT-seq", "10x"],            # protocols in the main figure (cells)
    "supp_groups": ["FLIGHT-seq", "10x", "FLIGHT-seq nuclei", "10x nuclei"],
    # supplementary row blocks: (bracket label, groups it contains)
    "supp_blocks": [("FLIGHT-seq", ["FLIGHT-seq"]), ("10x", ["10x"]),
                    ("nuclei", ["FLIGHT-seq nuclei", "10x nuclei"])],
    "length_metric": "query",                        # "query" (incl. soft clips) | "aligned"
    "sort_longest_first": True,                      # within each protocol block
    "show_run": True,                                # run tag next to the sample name
    "bracket_x": -.2, "supp_bracket_x": -.36,         # protocol bracket position (axes fraction)
    "display_names": {"BD45_FS_ctrl": "BD45", "BD180c_ribo": "BD180c (ribo)"},

    "group_colors": {"FLIGHT-seq": "#2a78d6", "10x": "#eb6834",
                     "FLIGHT-seq nuclei": "#2a78d6", "10x nuclei": "#eb6834"},
    "group_labels": {"FLIGHT-seq": "FLIGHT-seq", "10x": "10x",
                     "FLIGHT-seq nuclei": "FLIGHT-seq\nnuclei", "10x nuclei": "10x\nnuclei"},
    "dpi": 300,
    "font": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
}
# =============================================================================

INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"
LEN_COLOR = "#8f8d86"
COMP = [
    ("unique",    "Complete chain · exactly 1 GENCODE isoform", "#184f95"),
    ("multi",     "Complete chain · 2+ GENCODE isoforms",        "#6da7ec"),
    ("trunc",     "Truncated chain (inside longer isoforms)",    "#eda100"),
    ("novel",     "Splice chain not in GENCODE",                 "#1baf7a"),
    ("mono_exon", "Single-exon · within an exon",                "#cfccc3"),
    ("mono_ig",   "Single-exon · intergenic",                    "#a3a198"),
    ("mono_intr", "Single-exon · intronic (no isoform information)", "#5f5e5a"),
]
GCLASS = ["2", "3-4", "5-9", "10-19", "20+"]


# ----------------------------------------------------------------------------
# data
# ----------------------------------------------------------------------------
def read_length(acc_path, metric):
    a = pd.read_csv(acc_path, sep="\t").set_index("key")["count"]
    n = float(a.get("admitted", 0))
    if n == 0 or "len_sum_query" not in a.index:
        return np.nan, np.nan, np.nan
    mean = float(a["len_sum_query" if metric == "query" else "len_sum_aligned"]) / n
    bins = a[[k for k in a.index if k.startswith("qlen_bin100_")]]
    bins.index = [int(k.rsplit("_", 1)[1]) for k in bins.index]
    bins = bins.sort_index()
    cum = bins.cumsum() / bins.sum()
    median = (cum.index[(cum >= .5).argmax()] + .5) * 100
    ge3k = bins[bins.index >= 30].sum() / bins.sum()
    return mean, median, ge3k


def load(cfg):
    roster = {s["sample"]: s for s in _RAS.CONFIG["samples"]}
    ch = pd.read_csv(cfg["chain_headline"], sep="\t").set_index("sample")
    mh = pd.read_csv(cfg["mono_headline"], sep="\t").set_index("sample")
    diag = None
    if cfg.get("sread_diag") and Path(cfg["sread_diag"]).exists():
        diag = pd.read_csv(cfg["sread_diag"], sep="\t")
        diag["sample"] = diag["sample"].astype(str)
        diag = diag.set_index("sample")
    rows = []
    for s, meta in roster.items():
        if s not in ch.index or s not in mh.index:
            print(f"  [skip] {s}: not in the v2 summary tables")
            continue
        c, m = ch.loc[s], mh.loc[s]
        fs = c.frac_spliced_of_admitted
        fm = 1 - fs
        e0, n0 = c["exact_GENCODE__0"], c["contained_GENCODE__0"]
        in_exon = m["loc_mono-exonic model"] + m["loc_3'-terminal exon"] + m["loc_other exon"]
        acc = Path(cfg["chain_results"]) / s / f"{s}.chain_accounting.tsv"
        mean, med, ge3k = read_length(acc, cfg["length_metric"]) if acc.exists() else (np.nan,) * 3
        rows.append({
            "sample": s, "group": meta["group"], "run": meta.get("run", ""),
            "material": meta.get("material", "cells"),
            "admitted": int(c.spliced_reads + c.mono_reads),
            "read_len_mean": mean, "read_len_median": med, "frac_reads_ge_3kb": ge3k,
            "unaligned_fltnc_mean": (float(diag.loc[s, "unaln_mean"])
                                     if diag is not None and s in diag.index else np.nan),
            "unique": fs * c["exact_GENCODE__1"],
            "multi": fs * sum(c[f"exact_GENCODE__{b}"] for b in ("2", "3", "4", "5+")),
            "trunc": fs * (e0 - n0), "novel": fs * n0,
            "mono_exon": fm * in_exon, "mono_ig": fm * m["loc_intergenic"],
            "mono_intr": fm * m["loc_intronic"],
        })
    comp = pd.DataFrame(rows)
    gc = pd.read_csv(cfg["disc_by_gclass"], sep="\t")
    gc = gc[gc.gclass_gencode.isin(GCLASS)][["sample", "bin_idx", "gclass_gencode",
                                              "one_consistent_chain_of_multi"]]
    gc["sample"] = gc["sample"].astype(str)
    gc = gc[gc["sample"].isin(comp["sample"])]
    gc["group"] = gc["sample"].map(dict(zip(comp["sample"], comp["group"])))
    return comp, gc


def ordered_blocks(comp, block_defs, cfg, selection=None):
    """[(label, [samples...])] with samples ranked by read length inside each block.
    block_defs: [(label, [groups])]; selection: {group: [samples]} or None (= all)."""
    out = []
    for label, groups in block_defs:
        d = comp[comp.group.isin(groups)]
        if selection is not None:
            keep = [x for g in groups for x in selection.get(g, [])]
            missing = [x for x in keep if x not in set(d["sample"])]
            if missing:
                print(f"  [warn] {label}: selected but missing: {missing}")
            d = d[d["sample"].isin(keep)]
        if d.empty:
            continue
        d = d.sort_values("read_len_mean", ascending=not cfg["sort_longest_first"],
                          na_position="last")
        out.append((label, list(d["sample"])))
    return out


# ----------------------------------------------------------------------------
# drawing
# ----------------------------------------------------------------------------
def style(cfg):
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": cfg["font"],
        "font.size": 9, "axes.edgecolor": AXIS, "axes.linewidth": .8,
        "axes.labelcolor": INK2, "axes.labelsize": 9, "xtick.color": MUTED, "ytick.color": MUTED,
        "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "xtick.major.size": 0, "ytick.major.size": 0,
        "axes.spines.top": False, "axes.spines.right": False,
        "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
        "svg.fonttype": "none", "pdf.fonttype": 42,
    })


def pct(ax, axis="x", step=None):
    a = ax.xaxis if axis == "x" else ax.yaxis
    if step:
        a.set_major_locator(matplotlib.ticker.MultipleLocator(step))
    a.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))


def label_of(s, comp, cfg):
    r = comp.set_index("sample").loc[s]
    name = cfg["display_names"].get(s, s)
    if r["group"].endswith("nuclei"):
        name += f" ({r['group'].replace(' nuclei', '')})"
    run = r["run"]
    return f"{name}  ·  {run}" if (cfg["show_run"] and run) else name


def panel_composition(ax, axL, comp, blocks, cfg, title_groups):
    gap = .7
    ys, labels, y, ypos = [], [], 0.0, {}
    for g, samples in blocks:
        for s in samples:
            ypos[s] = y
            ys.append(y)
            labels.append(label_of(s, comp, cfg))
            y -= 1
        y -= gap
    h, sep = .68, .0025
    C = comp.set_index("sample")
    for s, yy in ypos.items():
        r = C.loc[s]
        x = 0.0
        for k, _, col in COMP:
            w = r[k]
            if w - sep > 0:
                ax.add_patch(plt.Rectangle((x, yy - h / 2), w - sep, h, fc=col, ec="none"))
            x += w
        ax.text(r["unique"] / 2, yy, f"{r['unique']:.0%}", ha="center", va="center",
                fontsize=8, color="white", fontweight="bold")
        if r["mono_intr"] >= .06:
            ax.text(1 - r["mono_intr"] / 2, yy, f"{r['mono_intr']:.0%}", ha="center",
                    va="center", fontsize=8, color="white", fontweight="bold")
        # read-length strip
        L = r["read_len_mean"]
        if np.isfinite(L):
            axL.barh(yy, L / 1000, height=h * .55, color=LEN_COLOR, ec="none")
            axL.text(L / 1000 + .06, yy, f"{L / 1000:.2f}", va="center", fontsize=7.5, color=INK2)
    for a in (ax, axL):
        a.set_ylim(min(ys) - .7, max(ys) + .7)
        a.spines["left"].set_visible(False)
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, color=INK2, fontsize=8)
    axL.set_yticks([])
    ax.set_xlim(0, 1)
    pct(ax, "x", .2)
    ax.set_xlabel("share of all admitted reads")
    lmax = np.nanmax([comp.set_index("sample").loc[s, "read_len_mean"] for s in ypos]) / 1000
    axL.set_xlim(0, lmax * 1.32)
    axL.set_xticks([t for t in (1, 2, 3, 4) if t < lmax * 1.32])
    axL.set_xlabel("mean read\nlength (kb)")
    axL.grid(axis="x", color=GRID, lw=.6)
    axL.set_axisbelow(True)
    # protocol brackets
    bx = cfg.get("bracket_x", -.2)
    for g, samples in blocks:
        yy = [ypos[s] for s in samples]
        ax.plot([bx, bx], [min(yy) - .35, max(yy) + .35], transform=ax.get_yaxis_transform(),
                color=cfg["group_colors"].get(g, MUTED), lw=3, solid_capstyle="round",
                clip_on=False)
        ax.annotate(cfg["group_labels"].get(g, g).replace("\n", " "),
                    xy=(bx - .012, (max(yy) + min(yy)) / 2),
                    xycoords=("axes fraction", "data"), ha="right", va="center", fontsize=9,
                    color=INK, fontweight="bold", rotation=90 if len(samples) >= 2 else 0)
    # title from all cell libraries of each protocol (not only the ones drawn)
    parts = []
    vals = {}
    for g in title_groups:
        v = comp.loc[comp.group == g, "unique"]
        if len(v):
            vals[g] = v
            parts.append(f"{g} {v.min():.0%}–{v.max():.0%}" if len(v) > 1 else f"{g} {v.iloc[0]:.0%}")
    if len(vals) >= 2:
        g0, g1 = list(vals)[:2]
        fold = vals[g0].mean() / vals[g1].mean()
        ax.set_title(f"Complete, unique molecules: {' vs '.join(parts)} of all reads "
                     f"({fold:.1f}×; all cell libraries)", loc="left", fontsize=10.5,
                     color=INK, pad=10)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="none") for _, _, c in COMP]
    ax.legend(handles, [l for _, l, _ in COMP], ncol=4, frameon=False, fontsize=7.6,
              loc="upper left", bbox_to_anchor=(-.02, -.11), handlelength=1.1,
              handleheight=1.1, columnspacing=1.2, labelcolor=INK2)
    return ypos


def panel_complexity(ax, gc, groups, cfg):
    x = np.arange(len(GCLASS))
    med = {}
    for g in groups:
        d = gc[gc.group == g]
        if d.empty:
            continue
        piv = d.pivot_table(index="bin_idx", columns="sample",
                            values="one_consistent_chain_of_multi").reindex(range(len(GCLASS)))
        col = cfg["group_colors"][g]
        for s in piv.columns:
            ax.plot(x, piv[s], color=col, lw=.8, alpha=.3, solid_capstyle="round")
        m = piv.median(axis=1)
        med[g] = m
        ax.plot(x, m, color=col, lw=2.2, zorder=3)
        ax.scatter(x, m, s=34, color=col, edgecolor=SURF, linewidth=1.6, zorder=4)
        ax.annotate(f"{g}  {m.iloc[-1]:.0%}", (x[-1], m.iloc[-1]),
                    xytext=(9, 0), textcoords="offset points", va="center", fontsize=8, color=INK)
    if len(med) >= 2:
        a, b = list(med.values())[:2]
        ax.fill_between(x, b, a, where=a >= b, color=cfg["group_colors"][list(med)[0]],
                        alpha=.10, lw=0, zorder=1)
        d = (a.iloc[-1] - b.iloc[-1]) * 100
        xm = x[-1] - .45
        ym = (np.interp(xm, x, a.values) + np.interp(xm, x, b.values)) / 2
        ax.annotate(f"{d:+.0f} pts\nat 20+", (xm, ym), ha="center", va="center", fontsize=8,
                    color=INK2, fontweight="bold", linespacing=1.1)
    ax.set_xticks(x)
    ax.set_xticklabels(GCLASS)
    ax.set_xlim(-.3, len(GCLASS) - .3)
    lo = np.nanmin(gc.one_consistent_chain_of_multi) if len(gc) else .3
    ax.set_ylim(max(0, np.floor(lo * 10) / 10 - .05), 1.0)
    pct(ax, "y")
    ax.grid(axis="y", color=GRID, lw=.8)
    ax.set_axisbelow(True)
    ax.set_xlabel("GENCODE isoforms in the gene")
    ax.set_ylabel("spliced reads with exactly ONE\ncompatible GENCODE isoform")
    ax.set_title("The gap widens where\nisoforms matter most", loc="left", fontsize=10.5,
                 color=INK, pad=10)


def panel_wasted(ax, comp, blocks, cfg):
    C = comp.set_index("sample")
    x, ticks, labs = 0.0, [], []
    spans = {}
    for g, samples in blocks:
        x0 = x
        for s in samples:
            ax.bar(x, C.loc[s, "mono_intr"], width=.66,
                   color=cfg["group_colors"].get(C.loc[s, "group"], MUTED), ec="none")
            ticks.append(x)
            labs.append(cfg["display_names"].get(s, s))
            x += 1
        spans[g] = (x0, x - 1)
        x += .6
    ax.set_xticks(ticks)
    ax.set_xticklabels(labs, rotation=60, ha="right", fontsize=7.5)
    pct(ax, "y", .05)
    ax.grid(axis="y", color=GRID, lw=.8)
    ax.set_axisbelow(True)
    ax.set_ylabel("intronic single-exon reads\n(share of all reads)")
    shown = [s for _, ss in blocks for s in ss]
    ymax = C.loc[shown, "mono_intr"].max()
    ax.set_ylim(0, ymax * 1.3)
    means = {}
    for g, samples in blocks:
        v = C.loc[samples, "mono_intr"]
        means[g] = v.mean()
        x0, x1 = spans[g]
        top = v.max()
        ax.plot([x0 - .3, x1 + .3], [top + ymax * .06] * 2, color=AXIS, lw=.8)
        txt = f"{v.min():.1%}–{v.max():.1%}" if len(v) > 1 else f"{v.iloc[0]:.1%}"
        ax.text((x0 + x1) / 2, top + ymax * .09, txt, ha="center", va="bottom", fontsize=8, color=INK)
    if len(means) >= 2:
        g0, g1 = list(means)[:2]
        ax.set_title(f"Wasted reads: {means[g1] / means[g0]:.0f}× more intronic\n"
                     f"single-exon reads in {g1}", loc="left", fontsize=10.5, color=INK, pad=10)


def panel_length_scatter(ax, comp, groups, cfg, annotate=None):
    for g in groups:
        d = comp[(comp.group == g) & np.isfinite(comp.read_len_mean)]
        if d.empty:
            continue
        col = cfg["group_colors"][g]
        nuclei = g.endswith("nuclei")
        lab = cfg["group_labels"].get(g, g).replace("\n", " ") + f" (n={len(d)})"
        if not nuclei and len(d) >= 3:
            b, a = np.polyfit(d.read_len_mean / 1000, d["unique"], 1)
            xx = np.linspace(d.read_len_mean.min(), d.read_len_mean.max(), 20) / 1000
            ax.plot(xx, a + b * xx, color=col, lw=1.4, alpha=.6, zorder=2)
            r = np.corrcoef(d.read_len_mean, d["unique"])[0, 1]
            lab += f", r = {r:.2f}"
        ax.scatter(d.read_len_mean / 1000, d["unique"], s=46,
                   facecolor=SURF if nuclei else col, edgecolor=col if nuclei else SURF,
                   linewidth=1.6, zorder=3, label=lab)
        for _, rr in d.iterrows():
            if annotate is None or rr["sample"] in annotate:
                ax.annotate(cfg["display_names"].get(rr["sample"], rr["sample"]),
                            (rr["read_len_mean"] / 1000, rr["unique"]), xytext=(4, 4),
                            textcoords="offset points", fontsize=6.5, color=MUTED)
    pct(ax, "y")
    ax.grid(color=GRID, lw=.8)
    ax.set_axisbelow(True)
    ax.set_xlabel("mean read length (kb)")
    ax.set_ylabel("complete, unique molecules\n(share of all reads)")
    ax.set_title("Read length vs complete,\nunique molecules", loc="left", fontsize=10.5,
                 color=INK, pad=10)
    ax.legend(frameon=False, fontsize=7.3, loc="center right", labelcolor=INK2,
              handletextpad=.3, borderaxespad=.2)


# ----------------------------------------------------------------------------
def save(fig, prefix, cfg):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{prefix}.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)


def main():
    cfg = CONFIG
    style(cfg)
    comp, gc = load(cfg)
    out = Path(cfg["out_prefix"])
    out.parent.mkdir(parents=True, exist_ok=True)
    main_groups = cfg["main_groups"]
    cells = comp[comp.group.isin(main_groups)]

    # ---------------- main figure ----------------
    blocks = ordered_blocks(comp, [(g, [g]) for g in main_groups], cfg, cfg["main_samples"])
    n_rows = sum(len(s) for _, s in blocks)
    fig = plt.figure(figsize=(12.5, 6.2 + .28 * n_rows))
    gs = fig.add_gridspec(2, 3, height_ratios=[.34 * n_rows + 1.2, 4.2],
                          hspace=.62, wspace=.55)
    gtop = gs[0, :].subgridspec(1, 2, width_ratios=[6.2, 1], wspace=.06)
    axA, axL = fig.add_subplot(gtop[0, 0]), fig.add_subplot(gtop[0, 1])
    axB, axC, axD = (fig.add_subplot(gs[1, i]) for i in range(3))
    panel_composition(axA, axL, comp, blocks, cfg, main_groups)
    panel_complexity(axB, gc[gc.group.isin(main_groups)], main_groups, cfg)
    panel_wasted(axC, comp, blocks, cfg)
    panel_length_scatter(axD, cells, main_groups, cfg, annotate=set())
    for ax, lab, dx, dy in ((axA, "a", -.25, 1.03), (axB, "b", -.3, 1.12),
                            (axC, "c", -.3, 1.12), (axD, "d", -.3, 1.12)):
        ax.text(dx, dy, lab, transform=ax.transAxes, fontsize=14, fontweight="bold",
                color=INK, va="bottom")
    n = cells.groupby("group").size()
    fig.text(.01, -.005, "All reads scored against GENCODE v49 (primary chromosomes); "
             "UMI-deduplicated molecules; splice chains compared exactly after 5-bp site "
             "snapping. Cell libraries only: " + ", ".join(f"{g} n={n.get(g, 0)}" for g in main_groups)
             + ". Read length = mean query length of the scored molecules.",
             fontsize=7, color=MUTED)
    save(fig, out, cfg)

    # ---------------- supplementary figure ----------------
    sblocks = ordered_blocks(comp, cfg["supp_blocks"], cfg)
    n_rows = sum(len(s) for _, s in sblocks)
    fig = plt.figure(figsize=(12.5, 2.5 + .3 * n_rows))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.6, 1], wspace=.32)
    gl = gs[0, 0].subgridspec(1, 2, width_ratios=[6.2, 1], wspace=.06)
    axA, axL = fig.add_subplot(gl[0, 0]), fig.add_subplot(gl[0, 1])
    axD = fig.add_subplot(gs[0, 1])
    panel_composition(axA, axL, comp, sblocks, dict(cfg, bracket_x=cfg["supp_bracket_x"]),
                      main_groups)
    axA.set_title("All libraries, ranked by read length within each group "
                  "(nuclei shown separately)", loc="left", fontsize=10.5, color=INK, pad=10)
    panel_length_scatter(axD, comp, cfg["supp_groups"], cfg,
                         annotate=set(comp.loc[~comp.group.eq("FLIGHT-seq"), "sample"]))
    axD.set_title("Read length vs complete, unique molecules\n(open = nuclei)", loc="left",
                  fontsize=10.5, color=INK, pad=10)
    pos = axD.get_position()
    axD.set_position([pos.x0, pos.y0 + pos.height * .35, pos.width, pos.height * .65])
    for ax, lab, dx, dy in ((axA, "a", -.44, 1.01), (axD, "b", -.3, 1.08)):
        ax.text(dx, dy, lab, transform=ax.transAxes, fontsize=14, fontweight="bold",
                color=INK, va="bottom")
    save(fig, f"{out}_supplementary", cfg)

    # ---------------- source data ----------------
    src = comp.copy()
    src["in_main_figure"] = src["sample"].isin({s for _, ss in blocks for s in ss})
    src = src.rename(columns={k: l for k, l, _ in COMP})
    gcw = gc.pivot_table(index="sample", columns="gclass_gencode",
                         values="one_consistent_chain_of_multi").reindex(columns=GCLASS)
    gcw.columns = [f"one_isoform_left · {c} isoforms" for c in GCLASS]
    src = src.merge(gcw, left_on="sample", right_index=True, how="left")
    src.to_csv(f"{out}_source_data.tsv", sep="\t", index=False, float_format="%.4f")
    with pd.option_context("display.width", 220, "display.max_columns", 30,
                           "display.float_format", "{:.3f}".format):
        print(comp.sort_values(["group", "read_len_mean"])[
            ["sample", "group", "run", "read_len_mean", "unaligned_fltnc_mean", "unique",
             "mono_intr"]].to_string(index=False))
    print(f"\n  {out}.png/.pdf/.svg\n  {out}_supplementary.png/.pdf/.svg\n  {out}_source_data.tsv")


if __name__ == "__main__":
    main()
