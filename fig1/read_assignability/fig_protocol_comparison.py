#!/usr/bin/env python3
"""
fig_protocol_comparison.py
==========================

Main-figure panels: FLIGHT-seq vs 10x long reads, isoform assignability against
the SAME reference (GENCODE v49) for both protocols.

  A  What every read is: per-sample composition of ALL admitted reads.
     Hero segment = reads whose splice chain is identical to exactly one GENCODE
     isoform (complete, unique molecules). Dark grey = single-exon reads lying in
     an intron (carry no isoform information).
  B  Complex genes: share of reads for which exactly ONE GENCODE isoform remains
     compatible with all the read's junctions, by number of GENCODE isoforms
     (distinct splice chains) in the gene.
  C  Wasted reads: intronic single-exon reads as a share of all reads.

Inputs are the summary tables already on disk:
  summary_chain/read_chain_ambiguity_chain_headline.tsv
  summary_chain/read_chain_ambiguity_mono_headline.tsv
  summary_disc/read_disc_junction_by_gclass.tsv

Outputs: <out_prefix>.png / .pdf / .svg and <out_prefix>_source_data.tsv

CONFIG-driven, no argparse:  python fig_protocol_comparison.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

from pathlib import Path

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch


# =============================================================================
BASE = f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity"
CONFIG = {
    "chain_headline": f"{BASE}/summary_chain/read_chain_ambiguity_chain_headline.tsv",
    "mono_headline":  f"{BASE}/summary_chain/read_chain_ambiguity_mono_headline.tsv",
    "disc_by_gclass": f"{BASE}/summary_disc/read_disc_junction_by_gclass.tsv",
    "out_prefix": os.environ.get("FIG1EF_OUT", "fig1ef_assignability"),

    "groups": {"FLIGHT-seq": ["BD14", "BD166b", "BD174a", "BD176c", "BD178b",
                              "BD45_FS_ctrl", "BD46", "BD67", "BD70"],
               "10x": ["10x_SC", "10x_FL"]},
    "display_names": {},                 # e.g. {"BD45_FS_ctrl": "BD45"}
    "group_colors": {"FLIGHT-seq": "#2a78d6", "10x": "#eb6834"},
    "dpi": 300,
    "font": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
}
# =============================================================================

INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#ffffff"

# composition of all admitted reads, left -> right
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


def load(cfg):
    ch = pd.read_csv(cfg["chain_headline"], sep="\t").set_index("sample")
    mh = pd.read_csv(cfg["mono_headline"], sep="\t").set_index("sample")
    bg = pd.read_csv(cfg["disc_by_gclass"], sep="\t")
    rows = []
    for g, samples in cfg["groups"].items():
        for s in samples:
            if s not in ch.index or s not in mh.index:
                print(f"  [skip] {s}: missing in summary tables")
                continue
            c, m = ch.loc[s], mh.loc[s]
            fs = c.frac_spliced_of_admitted
            fm = 1 - fs
            e0 = c["exact_GENCODE__0"]
            n0 = c["contained_GENCODE__0"]              # no GENCODE chain contains it
            multi = sum(c[f"exact_GENCODE__{b}"] for b in ("2", "3", "4", "5+"))
            in_exon = m["loc_mono-exonic model"] + m["loc_3'-terminal exon"] + m["loc_other exon"]
            rows.append({
                "sample": s, "group": g, "admitted": int(c.spliced_reads + c.mono_reads),
                "unique": fs * c["exact_GENCODE__1"], "multi": fs * multi,
                "trunc": fs * (e0 - n0), "novel": fs * n0,
                "mono_exon": fm * in_exon, "mono_ig": fm * m["loc_intergenic"],
                "mono_intr": fm * m["loc_intronic"],
            })
    comp = pd.DataFrame(rows)
    gc = bg[bg.gclass_gencode.isin(GCLASS)][["sample", "gclass_gencode", "bin_idx",
                                              "one_consistent_chain_of_multi", "n_reads"]]
    grp = {s: g for g, ss in cfg["groups"].items() for s in ss}
    gc = gc[gc["sample"].isin(grp)].assign(group=lambda d: d["sample"].map(grp))
    return comp, gc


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


def rbar(ax, x0, y, w, h, color, round_right=False):
    """Horizontal segment; the outermost right end gets a 4px-ish rounded cap."""
    if w <= 0:
        return
    if round_right and w > .01:
        r = min(.006, w / 2)
        ax.add_patch(FancyBboxPatch((x0, y - h / 2), w - r, h, boxstyle="square,pad=0",
                                    fc=color, ec="none"))
        ax.add_patch(FancyBboxPatch((x0 + w - 2 * r, y - h / 2), 2 * r, h,
                                    boxstyle=f"round,pad=0,rounding_size={r}",
                                    fc=color, ec="none", mutation_aspect=h / r / 2))
    else:
        ax.add_patch(plt.Rectangle((x0, y - h / 2), w, h, fc=color, ec="none"))


# ----------------------------------------------------------------------------
def panel_composition(ax, comp, cfg):
    dn = cfg["display_names"]
    gap = .6                                   # vertical gap between protocol blocks
    ys, labels, y = [], [], 0.0
    order = []
    for g in cfg["groups"]:
        d = comp[comp.group == g]
        for s in d["sample"]:
            order.append(s)
            ys.append(y)
            labels.append(dn.get(s, s))
            y -= 1
        y -= gap
    ypos = dict(zip(order, ys))
    h = .66
    sep = .0025                                # 2px-ish surface gap between segments
    for _, r in comp.iterrows():
        x = 0.0
        yy = ypos[r["sample"]]
        for i, (k, _, col) in enumerate(COMP):
            w = r[k]
            rbar(ax, x, yy, max(w - sep, 0), h, col, round_right=(i == len(COMP) - 1))
            x += w
        # direct labels: hero segment and the intronic block only
        ax.text(r["unique"] / 2, yy, f"{r['unique']:.0%}", ha="center", va="center",
                fontsize=8, color="white", fontweight="bold")
        if r["mono_intr"] >= .06:
            ax.text(1 - r["mono_intr"] / 2, yy, f"{r['mono_intr']:.0%}", ha="center",
                    va="center", fontsize=8, color="white", fontweight="bold")
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, color=INK2)
    ax.set_xlim(0, 1)
    ax.set_ylim(min(ys) - .7, max(ys) + .7)
    ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.set_xticks(np.linspace(0, 1, 6))
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("share of all admitted reads")
    # protocol labels on the far left + group ranges of the hero value
    for g in cfg["groups"]:
        d = comp[comp.group == g]
        if d.empty:
            continue
        yy = [ypos[s] for s in d["sample"]]
        ymid = (max(yy) + min(yy)) / 2
        ax.annotate(g, xy=(-0.135, ymid), xycoords=("axes fraction", "data"), ha="right",
                    va="center", fontsize=9.5, color=INK, fontweight="bold", rotation=90)
        ax.plot([-0.125, -0.125], [min(yy) - .35, max(yy) + .35], transform=ax.get_yaxis_transform(),
                color=cfg["group_colors"][g], lw=3, solid_capstyle="round", clip_on=False)
    lo = {g: comp.loc[comp.group == g, "unique"] for g in cfg["groups"]}
    fl, tx = lo.get("FLIGHT-seq"), lo.get("10x")
    if fl is not None and tx is not None and len(fl) and len(tx):
        fold = fl.mean() / tx.mean()
        rng = lambda v: (f"{v.min():.0%}–{v.max():.0%}" if v.max() - v.min() >= .005
                         else f"{v.mean():.0%}")
        ax.set_title(f"Complete, unique molecules: FLIGHT-seq {rng(fl)} vs 10x {rng(tx)} "
                     f"of all reads ({fold:.1f}×)", loc="left", fontsize=11, color=INK, pad=10)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="none") for _, _, c in COMP]
    ax.legend(handles, [l for _, l, _ in COMP], ncol=4, frameon=False, fontsize=7.8,
              loc="upper left", bbox_to_anchor=(0, -0.13), handlelength=1.1, handleheight=1.1,
              columnspacing=1.4, labelcolor=INK2, borderaxespad=0.2)


def panel_complexity(ax, gc, cfg):
    x = np.arange(len(GCLASS))
    med = {}
    for g in cfg["groups"]:
        d = gc[gc.group == g]
        if d.empty:
            continue
        piv = d.pivot_table(index="bin_idx", columns="sample",
                            values="one_consistent_chain_of_multi").reindex(range(len(GCLASS)))
        col = cfg["group_colors"][g]
        for s in piv.columns:
            ax.plot(x, piv[s], color=col, lw=.8, alpha=.35, solid_capstyle="round")
        m = piv.median(axis=1)
        med[g] = m
        ax.plot(x, m, color=col, lw=2.2, solid_capstyle="round", solid_joinstyle="round",
                zorder=3)
        ax.scatter(x, m, s=34, color=col, edgecolor=SURF, linewidth=1.6, zorder=4)
        ax.annotate(f"{g}  {m.iloc[-1]:.0%}", (x[-1], m.iloc[-1]), xytext=(9, 0),
                    textcoords="offset points", va="center", fontsize=8.5, color=INK)
    if "FLIGHT-seq" in med and "10x" in med:
        a, b = med["FLIGHT-seq"], med["10x"]
        ax.fill_between(x, b, a, where=a >= b, color=cfg["group_colors"]["FLIGHT-seq"],
                        alpha=.10, lw=0, zorder=1)
        d = (a.iloc[-1] - b.iloc[-1]) * 100
        xm = x[-1] - .45
        ym = (np.interp(xm, x, a.values) + np.interp(xm, x, b.values)) / 2
        ax.annotate(f"+{d:.0f} pts\nat 20+", (xm, ym), ha="center", va="center", fontsize=8,
                    color=INK2, fontweight="bold", linespacing=1.1)
    ax.set_xticks(x)
    ax.set_xticklabels(GCLASS)
    ax.set_xlim(-.3, len(GCLASS) - .3)
    lo = np.nanmin(gc.one_consistent_chain_of_multi) if len(gc) else .3
    ax.set_ylim(max(0, np.floor(lo * 10) / 10 - .05), 1.0)
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.grid(axis="y", color=GRID, lw=.8)
    ax.set_axisbelow(True)
    ax.set_xlabel("GENCODE isoforms (distinct splice chains) in the gene")
    ax.set_ylabel("spliced reads with exactly ONE\ncompatible GENCODE isoform")
    ax.set_title("The gap widens where\nisoforms matter most", loc="left", fontsize=11,
                 color=INK, pad=10)


def panel_wasted(ax, comp, cfg):
    dn = cfg["display_names"]
    xs, x, ticks, labs = [], 0.0, [], []
    for g in cfg["groups"]:
        d = comp[comp.group == g]
        for _, r in d.iterrows():
            ax.bar(x, r["mono_intr"], width=.66, color=cfg["group_colors"][g], ec="none")
            ticks.append(x)
            labs.append(dn.get(r["sample"], r["sample"]))
            x += 1
        x += .6
    ax.set_xticks(ticks)
    ax.set_xticklabels(labs, rotation=60, ha="right", fontsize=7.5)
    ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.05))
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.grid(axis="y", color=GRID, lw=.8)
    ax.set_axisbelow(True)
    ax.set_ylabel("intronic single-exon reads\n(share of all reads)")
    ymax = comp.mono_intr.max()
    ax.set_ylim(0, ymax * 1.28)
    means = comp.groupby("group").mono_intr.mean()
    for g in cfg["groups"]:
        d = comp[comp.group == g]
        if d.empty:
            continue
        i0 = [i for i, s in enumerate(comp["sample"]) if s in set(d["sample"])]
        xpos = [ticks[i] for i in i0]
        top = d.mono_intr.max()
        ax.plot([min(xpos) - .3, max(xpos) + .3], [top + ymax * .06] * 2, color=AXIS, lw=.8)
        v = d.mono_intr
        txt = f"{v.min():.1%}–{v.max():.1%}" if len(v) > 1 else f"{v.iloc[0]:.1%}"
        ax.text(np.mean(xpos), top + ymax * .09, txt, ha="center", va="bottom", fontsize=8.5,
                color=INK)
    if "FLIGHT-seq" in means and "10x" in means:
        ax.set_title(f"Wasted reads: {means['10x'] / means['FLIGHT-seq']:.0f}× more intronic\n"
                     f"single-exon reads in 10x", loc="left", fontsize=11, color=INK, pad=10)


def main():
    cfg = CONFIG
    style(cfg)
    comp, gc = load(cfg)
    out = Path(cfg["out_prefix"])
    out.parent.mkdir(parents=True, exist_ok=True)

    fig = plt.figure(figsize=(11, 10.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], width_ratios=[1.35, 1],
                          hspace=.55, wspace=.3)
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])
    panel_composition(axA, comp, cfg)
    panel_complexity(axB, gc, cfg)
    panel_wasted(axC, comp, cfg)
    for ax, lab in ((axA, "a"), (axB, "b"), (axC, "c")):
        ax.text(-0.16 if ax is axA else -0.2, 1.04 if ax is axA else 1.1, lab,
                transform=ax.transAxes, fontsize=14, fontweight="bold", color=INK, va="bottom")
    fig.text(.01, .005, "All reads scored against GENCODE v49 (primary chromosomes); "
             "splice chains compared exactly after 5-bp site snapping. "
             "FLIGHT-seq n=9, 10x n=2 libraries.", fontsize=7.2, color=MUTED)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{out}.{ext}", dpi=cfg["dpi"], bbox_inches="tight")
    plt.close(fig)

    src = comp.copy()
    src.columns = ["sample", "group", "admitted"] + [l for _, l, _ in COMP]
    gcw = gc.pivot_table(index="sample", columns="gclass_gencode",
                         values="one_consistent_chain_of_multi")[GCLASS]
    gcw.columns = [f"one_isoform_left · {c} isoforms" for c in GCLASS]
    src.merge(gcw, left_on="sample", right_index=True, how="left") \
       .to_csv(f"{out}_source_data.tsv", sep="\t", index=False, float_format="%.4f")
    with pd.option_context("display.width", 200, "display.float_format", "{:.3f}".format):
        print(comp.to_string(index=False))
    print(f"\n  {out}.png / .pdf / .svg\n  {out}_source_data.tsv")


if __name__ == "__main__":
    main()
