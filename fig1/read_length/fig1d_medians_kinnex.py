#!/usr/bin/env python3
"""
Median aligned S-read length per library: 10x + PacBio vs FLIGHT-seq, Kinnex v1 vs v2.

Panel in the style of the Fig. 1 read-length panel: one dot per library (its median
aligned S-read length = query_alignment_length of primary alignments, soft clips
excluded), black bar = mean of the library medians, arrow + ratio = FLIGHT-seq / 10x.
Kinnex v2 libraries (November 2026, run PB601) get their own colour, sub-column,
mean bar and ratio, so the platform comparison is made within each Kinnex version.

Reads the per-BAM caches that already exist on the VM, no BAM is re-read:
  fig1d_read_length.py cache       npz with "aligned"  (2M random primary reads)
  sread_length_diagnostics.py cache npz with "prim" + "unmapped" (500k random reads)
Both use the same read definition; medians agree within 4 bp for BAMs in both.

Outputs (OUT_DIR): fig1d_medians_kinnex.pdf / .svg / .png, fig1d_medians_kinnex_source_data.tsv
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import glob
import os

import numpy as np
import pandas as pd

# =============================================================================
# CONFIG
# =============================================================================
FIG_CACHE = f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_length_fig1d/cache"
DIAG_CACHE = f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/sread_length_diagnostics/cache"

CONFIG = {
    # id, platform, kinnex, input, cache glob (first match is used)
    "SAMPLES": [
        ("10x_SC",  "10x",    "v1", "cells", f"{FIG_CACHE}/10x_SC.dedup.*.npz"),
        ("10x_FL",  "10x",    "v1", "cells", f"{FIG_CACHE}/10x_FL.dedup.*.npz"),
        ("BD45",    "flight", "v1", "cells", f"{FIG_CACHE}/BD45_FS_ctrl.fltnc.*.npz"),
        ("BD46",    "flight", "v1", "cells", f"{FIG_CACHE}/BD46.fltnc.*.npz"),
        ("BD67",    "flight", "v1", "cells", f"{FIG_CACHE}/BD67.fltnc.*.npz"),
        ("BD70",    "flight", "v1", "cells", f"{FIG_CACHE}/BD70.fltnc.*.npz"),
        ("BD166b",  "flight", "v1", "cells", f"{FIG_CACHE}/BD166b.fltnc.*.npz"),
        ("BD174a",  "flight", "v1", "cells", f"{FIG_CACHE}/BD174a.fltnc.*.npz"),
        ("BD176c",  "flight", "v1", "cells", f"{FIG_CACHE}/BD176c.fltnc.*.npz"),
        ("BD178b",  "flight", "v1", "cells", f"{FIG_CACHE}/BD178b.fltnc.*.npz"),
        ("BD117c",  "flight", "v1", "cells", f"{FIG_CACHE}/BD117c.fltnc.pass1_plus_reseq.*.npz"),
        ("BD132",   "flight", "v1", "cells", f"{FIG_CACHE}/BD132.fltnc.pass1_plus_reseq.*.npz"),
        ("BD154",   "flight", "v1", "cells", f"{FIG_CACHE}/BD154.fltnc.pass1_plus_reseq.*.npz"),
        ("BD180c",  "flight", "v1", "cells", f"{FIG_CACHE}/BD180c.fltnc.pass1_plus_reseq.*.npz"),
        # Kinnex v2 (PB601, November 2026)
        ("Lib1450", "10x",    "v2", "cells", f"{DIAG_CACHE}/Lib1450.*.aligned.a.*.npz"),
        ("Lib1471", "10x",    "v2", "cells", f"{DIAG_CACHE}/Lib1471.*.aligned.a.*.npz"),
        ("Lib1472", "10x",    "v2", "cells", f"{DIAG_CACHE}/Lib1472.*.aligned.a.*.npz"),
        ("BD201c",  "flight", "v2", "cells", f"{DIAG_CACHE}/BD201c.*.aligned.a.*.npz"),
        ("BD206a",  "flight", "v2", "cells", f"{DIAG_CACHE}/BD206a.*.aligned.a.*.npz"),
        ("BD207a",  "flight", "v2", "cells", f"{DIAG_CACHE}/BD207a.*.aligned.a.*.npz"),
        ("BD208a",  "flight", "v2", "cells", f"{DIAG_CACHE}/BD208a.*.aligned.a.*.npz"),
        ("BD209c",  "flight", "v2", "cells", f"{DIAG_CACHE}/BD209c.*.aligned.a.*.npz"),
        # Kinnex v2 on the old BD180c cDNA (+ ribo depletion)
        ("BD180c_ribo", "flight", "v2", "cells", f"{DIAG_CACHE}/BD180c_ribo.*.aligned.a.*.npz"),
        # D29 human retina nuclei, October run PB573; Kinnex version unconfirmed (set to v1)
        ("1419",    "10x",    "v1", "nuclei", f"{DIAG_CACHE}/1419.*.aligned.a.*.npz"),
        ("BD186a",  "flight", "v1", "nuclei", f"{DIAG_CACHE}/BD186a.*.aligned.a.*.npz"),
    ],
    "PLATFORMS": {
        "10x":    {"label": "10x + PacBio", "color": "#eb6834"},
        "flight": {"label": "FLIGHT-seq",   "color": "#2a78d6"},
    },
    "KINNEX": {  # color None = platform colour
        "v1": {"label": "Kinnex v1", "color": None},
        "v2": {"label": "Kinnex v2", "color": "#1baf7a"},
    },
    "INPUTS": {"cells": "o", "nuclei": "D"},   # circle = cells, rhombus = nuclei
    "MEAN_INPUTS": ["cells"],            # nuclei are shown but not averaged (different tissue)
    "HIGHLIGHT": ["BD70", "10x_SC", "10x_FL"],   # outlined (w28 LU-31 matched cDNA)
    "LABEL": ["BD70"],
    "TITLE": "Read length: 10x+PacBio vs FLIGHT-seq",
    "YLABEL": "Median aligned S-read length (bp)",
    "FIG_SIZE_MM": (72, 74),
    "FONT_SIZE": 7,
    "OUT_DIR": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_length_fig1d",
}

INK, MUTED, GRID = "#111111", "#6b6b6b", "#e6e6e6"


def load_medians(cfg):
    rows = []
    for sid, pf, kin, inp, pat in cfg["SAMPLES"]:
        hits = sorted(glob.glob(pat))
        if not hits:
            print(f"WARNING no cache for {sid}: {pat}")
            continue
        z = np.load(hits[0])
        if "aligned" in z.files:
            x = z["aligned"]; x = x[x > 0]
        else:
            x = z["prim"][z["unmapped"] == 0]; x = x[x > 0]
        rows.append({"sample": sid, "platform": pf, "kinnex": kin, "input": inp,
                     "n_reads": len(x), "median_aligned_bp": float(np.median(x)),
                     "mean_aligned_bp": float(x.mean()), "cache": hits[0]})
    return pd.DataFrame(rows)


def plot(cfg, df):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.legend_handler import HandlerTuple
    fs = cfg["FONT_SIZE"]
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": fs, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.major.size": 0, "ytick.major.size": 3,
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#333333",
        "text.color": INK, "axes.labelcolor": INK, "legend.frameon": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })
    mm = 1 / 25.4
    fig, ax = plt.subplots(figsize=(cfg["FIG_SIZE_MM"][0] * mm, cfg["FIG_SIZE_MM"][1] * mm))
    pfs = list(cfg["PLATFORMS"])
    kins = [k for k in cfg["KINNEX"] if (df["kinnex"] == k).any()]
    sub = dict(zip(kins, np.linspace(-0.19, 0.19, len(kins)) if len(kins) > 1 else [0.0]))
    jit_max = 0.14 if len(kins) > 1 else 0.2
    means, ends = {}, {}
    for j, pf in enumerate(pfs):
        for k in kins:
            d = df[(df.platform == pf) & (df.kinnex == k)].sort_values("median_aligned_bp")
            if d.empty:
                continue
            x0 = j + sub[k]
            jit = min(jit_max, 0.03 * (len(d) - 1))
            offs = np.linspace(-jit, jit, len(d)) if len(d) > 1 else [0.0]
            col = cfg["KINNEX"][k]["color"] or cfg["PLATFORMS"][pf]["color"]
            keep = d["input"].isin(cfg["MEAN_INPUTS"]).values
            if keep.any():
                mu = d["median_aligned_bp"].values[keep].mean()
                means[(pf, k)] = mu
                ax.hlines(mu, x0 - jit - 0.06, x0 + jit + 0.06, color=INK, lw=1.0, zorder=2)
                ends[(pf, k)] = (x0 - jit - 0.06, x0 + jit + 0.06)
            for o, (_, r) in zip(offs, d.iterrows()):
                hl = r["sample"] in cfg["HIGHLIGHT"]
                mk = cfg["INPUTS"][r["input"]]
                ax.scatter(x0 + o, r["median_aligned_bp"], s=16 if mk == "D" else 20, marker=mk,
                           color=col, edgecolor=INK if hl else "white",
                           linewidth=0.8 if hl else 0.5, zorder=3)
                if r["sample"] in cfg["LABEL"]:
                    ax.annotate(r["sample"], (x0 + o, r["median_aligned_bp"]), xytext=(-5, -1),
                                ha="right",
                                textcoords="offset points", va="center", fontsize=fs - 1.5)
            n_c = int(keep.sum()); n_o = len(d) - n_c
            ax.text(x0, 1.0, f"{n_c}" + (f"+{n_o}" if n_o else ""), transform=ax.get_xaxis_transform(),
                    ha="center",
                    va="bottom", fontsize=fs - 1, color=MUTED)
    ax.text(-0.62, 1.0, "n =", transform=ax.get_xaxis_transform(), ha="left", va="bottom",
            fontsize=fs - 1, color=MUTED)
    # arrow + ratio per Kinnex version (10x mean -> FLIGHT-seq mean)
    for k in kins:
        if (pfs[0], k) in means and (pfs[1], k) in means:
            a, b = means[(pfs[0], k)], means[(pfs[1], k)]
            xa, xb = ends[(pfs[0], k)][1], ends[(pfs[1], k)][0]
            c = cfg["KINNEX"][k]["color"] or "#8a8a8a"
            ax.annotate("", xy=(xb, b), xytext=(xa, a),
                        arrowprops=dict(arrowstyle="-|>", color=c, lw=0.7, shrinkA=0,
                                        shrinkB=0, mutation_scale=6), zorder=1)
            ax.text((xa + xb) / 2 - 0.04, (a + b) / 2, f"×{b / a:.2f}", ha="right", va="bottom",
                    fontsize=fs - 1, color=INK)
    ax.set_xlim(-0.62, len(pfs) - 0.38)
    ax.set_xticks(range(len(pfs)))
    ax.set_xticklabels([cfg["PLATFORMS"][p]["label"] for p in pfs], rotation=45, ha="right",
                       rotation_mode="anchor")
    lo, hi = df["median_aligned_bp"].min(), df["median_aligned_bp"].max()
    pad = 0.08 * (hi - lo)
    ax.set_ylim(lo - pad, hi + pad)
    ax.set_ylabel(cfg["YLABEL"])
    ax.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
    hs, labs = [], []
    for k in kins:
        km = cfg["KINNEX"][k]
        if km["color"]:
            hs.append(Line2D([], [], marker="o", ls="", mfc=km["color"], mec="white", ms=4.5))
        else:
            hs.append(tuple(Line2D([], [], marker="o", ls="", mfc=pm["color"], mec="white", ms=4.5)
                            for pm in cfg["PLATFORMS"].values()))
        labs.append(km["label"])
    if (df["input"] == "nuclei").any():
        hs.append(Line2D([], [], marker="o", ls="", mfc="#9a9a9a", mec="white", ms=4.5))
        labs.append("cells")
        hs.append(Line2D([], [], marker="D", ls="", mfc="#9a9a9a", mec="white", ms=4))
        labs.append("nuclei (not in means)")
    ax.legend(hs, labs, handler_map={tuple: HandlerTuple(ndivide=None, pad=0.1)},
              loc="upper left", handletextpad=0.3, borderaxespad=0.2, fontsize=fs - 1)
    fig.text(0.5, 0.97, cfg["TITLE"], ha="center", va="top", fontsize=fs + 1, fontweight="bold")
    fig.subplots_adjust(left=0.2, right=0.97, top=0.86, bottom=0.24)
    out = os.path.join(cfg["OUT_DIR"], "fig1d_medians_kinnex")
    fig.savefig(out + ".pdf"); fig.savefig(out + ".svg"); fig.savefig(out + ".png", dpi=300)
    plt.close(fig)
    return means


def main(cfg):
    os.makedirs(cfg["OUT_DIR"], exist_ok=True)
    df = load_medians(cfg)
    means = plot(cfg, df)
    df.drop(columns="cache").round(1).to_csv(
        os.path.join(cfg["OUT_DIR"], "fig1d_medians_kinnex_source_data.tsv"), sep="\t", index=False)
    print(df.drop(columns="cache").round(0).to_string(index=False))
    for k in cfg["KINNEX"]:
        if ("10x", k) in means and ("flight", k) in means:
            print(f"{k}: 10x {means[('10x', k)]:.0f} bp, FLIGHT-seq {means[('flight', k)]:.0f} bp, "
                  f"ratio {means[('flight', k)] / means[('10x', k)]:.2f}")


if __name__ == "__main__":
    main(CONFIG)
