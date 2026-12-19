#!/usr/bin/env python3
"""
Extended Data Fig. 4, panels h, k, l (lettering of EDFig4_atlas_construction_180mm.pdf) -- the code that drew them.

  h  Read assignment by catalogue: share of all reads in each read category, GENCODE v49 (G) vs hybrid (H), per
     library group; purple = % of reads whose exact chain exists only in FlightCollapse      (panel c in the 9 Dec v2)
  k  Read length: one-chain-unit share by aligned read length, FLIGHT-seq vs 10x, hybrid vs GENCODE (panel d in v2)
  l  Per library: one-chain-unit share per library for GENCODE, FlightCollapse (FC) and hybrid    (panel e in v2)

The read classification itself is done upstream by read_catalogue_compare_scan.py (BAM pass, every read scored
against GENCODE v49, the pooled FlightCollapse catalogue and the hybrid catalogue) and read_catalogue_compare_summary.py
(per-library tables). Copies of both are in ../../fig1/read_assignability/. This script starts from their three summary tables.

From the reviewer folder run python run.py ed4-reads --out ../results/ed4-reads.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent

# ----------------------------------------------------------------------------------------------- CONFIG
CONFIG = {
    "summary_dir": Path(os.environ.get("FLIGHTSEQ_DATA", HERE.parents[1] / "data")) / "figure3/ED4",   # catcmp_composition.tsv, catcmp_by_length.tsv, catcmp_rescue.tsv
    "out_dir": Path(os.getenv("ED4_OUT", ".")),
    # groups shown in h, left to right; the three cell groups in the 180-mm figure
    "groups_h": ["FLIGHT-seq, in catalogue", "FLIGHT-seq, held out", "10x cells"],
    "letters": {"h": "h", "k": "k", "l": "l"},   # as in the 180-mm figure (v2: c, d, e); None -> no letters
    "png_dpi": 300,
}

RC = {  # figure style used for the whole ED4 (matplotlib 3.11; base 8 pt, annotations/ticks 7 pt)
    "axes.labelsize": 8.0, "axes.linewidth": 0.6, "axes.spines.right": False, "axes.spines.top": False,
    "axes.titlelocation": "left", "axes.titlesize": 8.0, "font.family": ["sans-serif"], "font.size": 8.0,
    "legend.fontsize": 7.0, "legend.frameon": False, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": "standard", "savefig.dpi": 400.0, "xtick.labelsize": 7.0, "xtick.major.size": 3.0,
    "xtick.major.width": 0.6, "ytick.labelsize": 7.0, "ytick.major.size": 3.0, "ytick.major.width": 0.6,
}
MM = 1 / 25.4
CATS = ["complete", "trunc1", "trunc2", "novel_junc", "new_comb", "mono_exon", "mono_ig", "mono_intr"]
CLAB = ["complete (1 unit)", "truncated, 1 chain", "truncated, ≥2 chains", "novel junction", "new combination",
        "mono-exon, exon", "mono-exon, intergenic", "mono-exon, intron"]
CCOL = ["#1f4e9a", "#6fa8e6", "#f0a500", "#21b082", "#0e6b4a", "#d6d3cc", "#9a9690", "#55524d"]
PCOL = {"FLIGHT-seq": "#2f7ed8", "10x": "#e8613c"}
FCONLY = "#5a3fc0"
GLAB = {"FLIGHT-seq, in catalogue": "cells\n(19)", "FLIGHT-seq, held out": "held-out\ncells (2)", "FLIGHT-seq nuclei": "nuclei\n(1)",
        "10x cells": "cells\n(5)", "10x nuclei": "nuclei\n(1)"}
# axes positions (figure fractions) of the three panels on the 183 x 247 mm ED4 page of v2
POS = {"h": (0.105, 0.6253336665119766, 0.3488731834620532, 0.18147695712704803),
       "h_key": (0.46143170347212115, 0.6033336665119766, 0.1250281505424775, 0.20347695712704805),
       "k": (0.7029562043795622, 0.6253336665119766, 0.1226277372262774, 0.18147695712704803),
       "l": (0.8970802919708031, 0.6253336665119766, 0.08791970802919713, 0.18147695712704803)}


# ----------------------------------------------------------------------------------------------- data
def load(cfg):
    D = Path(cfg["summary_dir"])
    comp = pd.read_csv(D / "catcmp_composition.tsv", sep="\t")     # library x catalogue: read-category shares
    bl = pd.read_csv(D / "catcmp_by_length.tsv", sep="\t")         # library x catalogue x read-length bin (spliced reads)
    rs = pd.read_csv(D / "catcmp_rescue.tsv", sep="\t")            # reads rescued by FlightCollapse-only chains
    def grp(r):
        if r.material == "nuclei": return "FLIGHT-seq nuclei" if r.group.startswith("FLIGHT") else "10x nuclei"
        if r.group == "10x": return "10x cells"
        return "FLIGHT-seq, in catalogue" if r.in_catalogue else "FLIGHT-seq, held out"
    comp["G"] = comp.apply(grp, axis=1)
    gm = comp.groupby(["G", "catalogue"])[CATS + ["one_unit"]].mean()   # h: mean of the libraries in a group
    fconly = rs.groupby("sample").frac_of_admitted.sum()                # h, purple: per library, then group mean
    return comp, bl, gm, fconly


def letter(ax, s, dx, dy=1.0):
    if s: ax.text(dx, dy, s, transform=ax.transAxes, fontweight="bold", fontsize=plt.rcParams["font.size"] + 1, va="bottom", ha="left")


# ----------------------------------------------------------------------------------------------- drawing
def draw_h(fig, comp, gm, fconly, cfg):
    ax = fig.add_axes(POS["h"]); order = cfg["groups_h"]
    xs = []; xl = []; x = 0; gx = {}
    for g in order:
        px = []
        for c in ["gencode", "hybrid"]:
            row = gm.loc[(g, c)]; b = 0
            for k, col in zip(CATS, CCOL):
                ax.bar(x, row[k] * 100, bottom=b, color=col, width=0.8, lw=0); b += row[k] * 100
            ax.text(x, row["complete"] * 100 / 2, f"{row['complete'] * 100:.0f}", color="white", fontsize=7, ha="center", va="center")
            if c == "hybrid":
                fo = fconly.reindex(comp[(comp.G == g) & (comp.catalogue == "hybrid")]["sample"]).mean() * 100
                ax.text(x, 101.5, f"{fo:.1f}", fontsize=7, ha="center", va="bottom", color=FCONLY)
            xs.append(x); xl.append({"gencode": "G", "hybrid": "H"}[c]); px.append(x); x += 1
        gx[g] = np.mean(px); x += 0.45
        if g == "FLIGHT-seq nuclei": x += 0.4
    ax.set_xticks(xs); ax.set_xticklabels(xl); ax.tick_params(axis="x", length=0, pad=1.5)
    T_ = mpl.transforms.blended_transform_factory(ax.transData, ax.transAxes)
    for g, xx in gx.items(): ax.text(xx, -0.085, GLAB[g], transform=T_, ha="center", va="top", fontsize=7, linespacing=1.0)
    for lab, gl in [("FLIGHT-seq", [g for g in order if g.startswith("FLIGHT")]), ("10x", [g for g in order if g.startswith("10x")])]:
        if not gl: continue
        x0 = gx[gl[0]] - 0.9; x1 = gx[gl[-1]] + 0.9
        ax.plot([x0, x1], [-0.25, -0.25], transform=T_, color="k", lw=0.6, clip_on=False)
        ax.text((x0 + x1) / 2, -0.27, lab, transform=T_, ha="center", va="top", fontsize=7)
    ax.set_ylim(0, 121); ax.spines["left"].set_bounds(0, 100); ax.set_yticks([0, 25, 50, 75, 100]); ax.set_xlim(-0.6, x - 0.9)
    ax.set_ylabel("Share of all reads (%)")
    ax.text(-0.6, 110, "G, GENCODE v49; H, hybrid. Purple: % of reads whose\nexact chain exists only in FlightCollapse",
            fontsize=7, color=FCONLY, ha="left", va="bottom", linespacing=1.0)
    ax.set_title("Read assignment by catalogue", loc="left", x=-0.15)
    letter(ax, cfg["letters"] and cfg["letters"]["h"], -0.22)
    axl = fig.add_axes(POS["h_key"]); axl.axis("off")
    axl.legend([Rectangle((0, 0), 1, 1, color=c) for c in CCOL][::-1], CLAB[::-1], loc="center left", fontsize=7,
               handlelength=0.8, handletextpad=0.3, borderaxespad=0, labelspacing=0.3)
    return ax


def draw_k(fig, bl, cfg):
    ax = fig.add_axes(POS["k"])
    bins = ["<500", "500-1k", "1-1.5k", "1.5-2k", "2-3k", "3k+"]
    for grp_ in ["FLIGHT-seq", "10x"]:
        for cat, ls in [("hybrid", "-"), ("gencode", "--")]:
            s = bl[(bl.group == grp_) & (bl.catalogue == cat)]
            med = s.groupby("read_len").one_unit.median().reindex(bins) * 100      # median over libraries
            ax.plot(range(6), med.values, ls=ls, color=PCOL[grp_], lw=1.4 if ls == "-" else 1.0, marker="o" if ls == "-" else None, ms=2.5)
            if cat == "hybrid":
                ax.text(5.12, med.values[-1], f"{med.values[-1]:.0f}", fontsize=7, ha="left", va="center", color=PCOL[grp_])
    ax.set_xticks(range(6)); ax.set_xticklabels(["<0.5", "0.5–1", "1–1.5", "1.5–2", "2–3", ">3"], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.3, 5.75); ax.set_xlabel("Aligned read length (kb)"); ax.set_ylabel("One chain unit (%)"); ax.set_ylim(10, 95)
    ax.legend([Line2D([0], [0], color=PCOL["FLIGHT-seq"], lw=1.4), Line2D([0], [0], color=PCOL["10x"], lw=1.4),
               Line2D([0], [0], color="k", lw=1.4), Line2D([0], [0], color="k", lw=1, ls="--")],
              ["FLIGHT-seq", "10x", "hybrid", "GENCODE"], loc="lower left", fontsize=7, ncol=1, handlelength=1.3, borderaxespad=0.1, labelspacing=0.2)
    ax.set_title("Read length", loc="left", x=-0.05)
    letter(ax, cfg["letters"] and cfg["letters"]["k"], -0.5)
    return ax


def draw_l(fig, comp, cfg):
    ax = fig.add_axes(POS["l"])
    rng = np.random.default_rng(1)
    for i, c in enumerate(["gencode", "fc", "hybrid"]):
        for j, (gl, col, off) in enumerate([(["FLIGHT-seq, in catalogue", "FLIGHT-seq, held out"], PCOL["FLIGHT-seq"], -0.2), (["10x cells"], PCOL["10x"], 0.2)]):
            s = comp[(comp.catalogue == c) & comp.G.isin(gl)]
            xx = i + off + rng.uniform(-0.07, 0.07, len(s))
            held = (s.G != "FLIGHT-seq, in catalogue").values
            ax.scatter(xx[~held], s.one_unit.values[~held] * 100, s=7, color=col, lw=0, alpha=0.8)
            ax.scatter(xx[held], s.one_unit.values[held] * 100, s=9, facecolor="white", edgecolor=col, lw=0.7)
            md = np.median(s.one_unit) * 100; ax.plot([i + off - 0.13, i + off + 0.13], [md, md], color="k", lw=1.2)
            ax.text(i + off, md + (8.5 if j == 0 else -5), f"{md:.0f}", ha="center", va="bottom" if j == 0 else "top", fontsize=7)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["GENCODE", "FC", "hybrid"], rotation=90, ha="center", rotation_mode="default")
    ax.set_xlim(-0.5, 2.5); ax.set_ylim(30, 92); ax.set_ylabel("One chain unit (%)")
    ax.legend([Line2D([0], [0], marker="o", ls="", color="k", ms=3), Line2D([0], [0], marker="o", ls="", mfc="white", mec="k", ms=3.5)],
              ["in cat.", "held out"], loc="center left", bbox_to_anchor=(-0.04, 0.43), fontsize=7, handletextpad=0.05, borderaxespad=0, labelspacing=0.2)
    ax.set_title("Per library", loc="left", x=-0.1)
    letter(ax, cfg["letters"] and cfg["letters"]["l"], -0.5)
    return ax


def draw(cfg, comp, bl, gm, fconly):
    fig = plt.figure(figsize=(183 * MM, 247 * MM))      # the ED4 page (v2); only h, k, l are drawn
    axes = {"h": draw_h(fig, comp, gm, fconly, cfg), "k": draw_k(fig, bl, cfg), "l": draw_l(fig, comp, cfg)}
    return fig, axes


# ----------------------------------------------------------------------------------------------- main
def main(cfg=CONFIG):
    out = Path(cfg["out_dir"]); out.mkdir(parents=True, exist_ok=True)
    comp, bl, gm, fconly = load(cfg)
    np.testing.assert_allclose(comp.one_unit, comp.complete + comp.trunc1, atol=1.1e-5)
    plt.rcParams.update(RC)
    fig, axes = draw(cfg, comp, bl, gm, fconly)
    fig.savefig(out / "EDFig4_h_k_l.pdf", bbox_inches="tight"); fig.savefig(out / "EDFig4_h_k_l.png", bbox_inches="tight", dpi=cfg["png_dpi"]); plt.close(fig)
    # tables behind the panels
    h = gm.loc[[(g, c) for g in cfg["groups_h"] for c in ("gencode", "hybrid")]].copy()
    h["fc_only_pct"] = [fconly.reindex(comp[(comp.G == g) & (comp.catalogue == "hybrid")]["sample"]).mean() * 100 if c == "hybrid" else np.nan for g, c in h.index]
    h.to_csv(out / "panel_h_read_categories_by_group.csv")
    bins = ["<500", "500-1k", "1-1.5k", "1.5-2k", "2-3k", "3k+"]
    k = bl[bl.group.isin(["FLIGHT-seq", "10x"]) & bl.catalogue.isin(["gencode", "hybrid"])].groupby(["group", "catalogue", "read_len"]).one_unit.median().unstack("read_len")[bins]
    k.to_csv(out / "panel_k_one_unit_by_read_length_median.csv")
    comp[comp.G.isin(["FLIGHT-seq, in catalogue", "FLIGHT-seq, held out", "10x cells"])][["sample", "G", "catalogue", "one_unit"]].to_csv(out / "panel_l_one_unit_per_library.csv", index=False)
    print(h.round(3).to_string()); print(k.round(3).to_string())


if __name__ == "__main__":
    main()
