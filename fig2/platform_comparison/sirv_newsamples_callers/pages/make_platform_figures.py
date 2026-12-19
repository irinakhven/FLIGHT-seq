#!/usr/bin/env python3
"""Print panels for the FLIGHT-seq vs 10x SIRV comparison (figure 2 + supplement).

Same conventions as the BD144 publication panels (make_pub_figures.py): one colour and one
marker per caller, Source Sans 3 text (Myriad Pro in the SVG), PDF with TrueType fonts so
every label stays editable in Illustrator, no clipping masks, each element group named.

Platform is encoded in neutral inks so it never competes with the caller colours:
  FLIGHT-seq            filled near-black circle / solid line
  10x                   open grey square / dashed line
  10x depth-matched     filled grey square / dotted line

Panels
  fig2_read_fidelity_platform      exact reads by SIRV length, platform mean + min-max band
  fig2_caller_f1_platform          per-caller F1, platform means + libraries (SIRV GTF supplied)
  supp_caller_f1_platform_noann    the same without an annotation
  supp_caller_<metric>_platform    precision and recall versions (both arms)

Input: build/bench.json (pages/build_dash_data.py).

  python pages/make_platform_figures.py [--bench build/bench.json] [--out figures/platform]
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
MM = 1 / 25.4

CONFIG = {
    "bench": HERE.parent / "build" / "bench.json",
    "out": HERE.parent / "figures" / "platform",
    "font": "Liberation Sans",
    "svg_font": "'Liberation Sans', Arial, sans-serif",
    "size_pt": 7, "small_pt": 6,
    "ink": "#1a1a1a", "ink2": "#5b5a56", "muted": "#8a8984", "grid": "#e4e3dd", "axis": "#9a9993", "band": "#f1f0ec",
    "tint": 0.55,
    # panel sizes (mm), chosen for the free area of figure 2 (about 113 x 46 mm at 183 mm page width)
    "fid_mm": (52, 46), "f1_mm": (60, 46),
    "stratum": "conv", "crit": "exact", "support": "native",
    # bins as labelled in panel B (same 84 truth transcripts)
    "bin_labels": ["0.2–0.5", "0.5–1", "1–1.5", "1.5–3", "4", "6", "8", "10", "12"],
    "n_conventional_bins": 4,
}
PLAT = {
    "FLIGHT": {"label": "FLIGHT-seq", "color": "#1a1a1a", "marker": "o", "filled": True, "ls": "-"},
    "10x": {"label": "10x", "color": "#8a8984", "marker": "s", "filled": False, "ls": (0, (3, 1.6))},
    "10x_ds": {"label": "10x, depth-matched", "color": "#8a8984", "marker": "s", "filled": True, "ls": (0, (1, 1.2))},
}
# platform colours of the web report (dash_template.html, light theme): used by the read-fidelity panel
PLAT_WEB = {
    "FLIGHT": {"label": "FLIGHT-seq", "color": "#008aa6", "marker": "o", "filled": True, "ls": "-"},
    "10x": {"label": "10x", "color": "#c4501a", "marker": "s", "filled": True, "ls": "-"},
    "10x_ds": {"label": "10x, depth-matched", "color": "#7d5cc6", "marker": "D", "filled": True, "ls": (0, (3, 1.6))},
}
METHODS = {  # identical to make_pub_figures.py
    "fc": {"mark": "#2a78d6", "text": "#2675d3", "marker": "o"},
    "bambu": {"mark": "#9d3629", "text": "#9d3629", "marker": "s"},
    "isosceles": {"mark": "#60ba8d", "text": "#25855b", "marker": "D"},
    "flames": {"mark": "#d29922", "text": "#a26b00", "marker": "^"},
    "isoquant": {"mark": "#764297", "text": "#764297", "marker": "v"},
    "flair": {"mark": "#c74c8e", "text": "#c04688", "marker": "p"},
}
# row order as in panel E; (family, label, bench key per arm, filled)
ROWS = [
    ("fc", "FlightCollapse N = 500", {"reference_supplied": "FC_N500", "annotation_free": "FC_N500"}, True),
    ("fc", "FlightCollapse N = 200", {"reference_supplied": "FC_N200", "annotation_free": "FC_N200"}, False),
    ("flair", "FLAIR", {"reference_supplied": "FLAIR", "annotation_free": "FLAIR"}, None),
    ("isoquant", "IsoQuant", {"reference_supplied": "IsoQuant", "annotation_free": "IsoQuant"}, True),
    ("flames", "FLAMES", {"reference_supplied": "FLAMES"}, True),
    ("isosceles", "Isosceles min50", {"reference_supplied": "Isosceles_min50"}, True),
    ("isosceles", "Isosceles min1", {"reference_supplied": "Isosceles_min1"}, False),
    ("bambu", "Bambu", {"reference_supplied": "Bambu", "annotation_free": "Bambu"}, True),
]
# FLAIR: correct + collapse (open, as in panel C) with the GTF; transcriptome (filled) without
FLAIR_FILLED = {"reference_supplied": False, "annotation_free": True}
IDX = {"precision": 4, "recall": 5, "f1": 6}
BENCH = {}


def tint(hex_, f=None):
    f = CONFIG["tint"] if f is None else f
    c = [int(hex_[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(v + (255 - v) * f):02x}" for v in c)


def style():
    c = CONFIG
    plt.rcParams.update({
        "font.family": c["font"], "font.size": c["size_pt"], "pdf.fonttype": 42, "ps.fonttype": 42,
        "svg.fonttype": "none", "axes.linewidth": 0.5, "axes.edgecolor": c["axis"], "axes.labelcolor": c["ink2"],
        "xtick.color": c["ink2"], "ytick.color": c["ink2"], "xtick.labelsize": c["small_pt"], "ytick.labelsize": c["small_pt"],
        "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2,
        "axes.spines.top": False, "axes.spines.right": False, "legend.fontsize": c["small_pt"], "legend.frameon": False,
        "path.simplify": False, "axes.unicode_minus": True,
    })


def save(fig, name):
    out = Path(CONFIG["out"])
    out.mkdir(parents=True, exist_ok=True)
    for a in fig.findobj():
        if hasattr(a, "set_clip_on"):
            a.set_clip_on(False)
    fig.savefig(out / f"{name}.pdf", transparent=True)
    fig.savefig(out / f"{name}.png", dpi=300)
    svg = out / f"{name}.svg"
    fig.savefig(svg)
    s = svg.read_text()
    s = re.sub(r"font-family:\s*'?[^;\"']+'?", "font-family: " + CONFIG["svg_font"], s)
    s = re.sub(r'font-family="[^"]+"', 'font-family="' + CONFIG["svg_font"].replace('"', "'") + '"', s)
    svg.write_text(s)
    plt.close(fig)
    print("wrote", out / name, "(.pdf .svg .png)")


def libs(plat):
    return [s["id"] for s in BENCH["samples"] if s["platform"] == plat]


def metric(sid, key, arm):
    c = BENCH["metrics"][sid][arm][CONFIG["support"]].get(key)
    if not c:
        return None
    mo, ma, re_ = c[CONFIG["crit"]][CONFIG["stratum"]]
    tr = BENCH["truth_sizes"][CONFIG["stratum"]]
    p = ma / mo if mo else 0.0
    r = re_ / tr
    return [mo, ma, re_, tr, p, r, 2 * p * r / (p + r) if p + r else 0.0]


def plat_marker(ax, x, y, plat, size, gid, z=4, alpha=1.0, color=None):
    P = PLAT[plat]
    col = color or P["color"]
    ax.plot([x], [y], P["marker"], ms=size, mfc=col if P["filled"] else "white", mec=col if not P["filled"] else "white",
            mew=0.9 if not P["filled"] else 0.4, zorder=z, alpha=alpha, gid=gid)


# -- read fidelity by length ----------------------------------------------------------------
def fig_fidelity(name="fig2_read_fidelity_platform", plats=("FLIGHT", "10x"), pal=None):
    c = CONFIG
    pal = pal or PLAT_WEB
    w, h = c["fid_mm"]
    fig = plt.figure(figsize=(w * MM, h * MM))
    ax = fig.add_axes([0.2, 0.25, 0.77, 0.56])
    nb = len(c["bin_labels"])
    xs = list(range(nb))
    for plat in plats:
        P = pal[plat]
        series = [[b[2] for b in BENCH["fidelity"][s]["bins"]] for s in libs(plat)]
        lo = [min(v[i] for v in series) for i in xs]
        hi = [max(v[i] for v in series) for i in xs]
        mean = [sum(v[i] for v in series) / len(series) for i in xs]
        ax.fill_between(xs, lo, hi, color=tint(P["color"], 0.8), lw=0, zorder=1, alpha=0.75, gid=f"range_{plat}")
        ax.plot(xs, mean, color=P["color"], ls=P["ls"], lw=0.9, zorder=3, gid=f"mean_{plat}")
        ax.plot(xs, mean, ls="none", marker=P["marker"], ms=3.2 if P["marker"] != "D" else 2.8, mfc=P["color"], mec="white",
                mew=0.4, zorder=4, gid=f"mean_pt_{plat}")
    k = c["n_conventional_bins"]
    ax.axvspan(k - 0.5, nb - 0.5, color=c["band"], lw=0, zorder=0, gid="long_constructs_band")
    ax.axvline(k - 0.5, color=c["muted"], lw=0.5, ls=(0, (2, 2)), zorder=0)
    ax.text(k - 0.62, 104, "69 conventional", ha="right", va="bottom", color=c["ink2"], fontsize=c["small_pt"])
    ax.text(k - 0.38, 104, "15 long", ha="left", va="bottom", color=c["ink2"], fontsize=c["small_pt"])
    for v in (25, 50, 75, 100):
        ax.axhline(v, color=c["grid"], lw=0.4, zorder=0)
    ax.set_xticks(xs, c["bin_labels"], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks([0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%"])
    ax.set_ylim(-3, 110)
    ax.set_xlim(-0.4, nb - 0.6)
    ax.set_xlabel("SIRV length (kb)", labelpad=0)
    ax.set_ylabel("Exact reads", labelpad=1)
    handles = [Line2D([0], [0], color=pal[p]["color"], ls=pal[p]["ls"], lw=0.9, marker=pal[p]["marker"], ms=3.2,
                      mfc=pal[p]["color"], mec="white", mew=0.4, label=pal[p]["label"]) for p in plats]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 0.02), handlelength=1.6, handletextpad=0.4, labelcolor=c["ink2"],
              borderaxespad=0.2, labelspacing=0.3)
    fig.text(0.02, 0.95, "Exact reads by SIRV length", fontsize=c["size_pt"], weight="semibold", color=c["ink"])
    fig.text(0.02, 0.895, "Library mean and range", fontsize=c["small_pt"], color=c["ink2"])
    save(fig, name)


# -- per-caller platform comparison ---------------------------------------------------------
def fig_callers(name, arm, metric_name="f1", title=None, xlim=(0.2, 1.0), names=True):
    c = CONFIG
    idx = IDX[metric_name]
    rows = [r for r in ROWS if arm in r[2]]
    w, h = c["f1_mm"]
    fig = plt.figure(figsize=(w * MM, h * MM))
    left = 0.46 if names else 0.1
    ax = fig.add_axes([left, 0.17, 0.96 - left, 0.63])
    n = len(rows)
    ax.set_ylim(n - 0.4, -0.6)
    ax.set_xlim(*xlim)
    ticks = [round(xlim[0] + 0.2 * k, 1) for k in range(int(round((xlim[1] - xlim[0]) / 0.2)) + 1)]
    for v in ticks:
        ax.axvline(v, color=c["grid"], lw=0.4, zorder=0)
    off = {"FLIGHT": -0.2, "10x": 0.2, "10x_ds": 0.2}
    for i, (fam, lab, keys, filled) in enumerate(rows):
        key = keys[arm]
        means = {}
        for plat in PLAT:
            vals = [(s, metric(s, key, arm)) for s in libs(plat)]
            vals = [(s, m) for s, m in vals if m]
            if not vals:
                continue
            means[plat] = sum(m[idx] for _, m in vals) / len(vals)
            for s, m in vals:  # libraries: small tinted marks, FLIGHT-seq above the row, 10x below
                ax.plot([m[idx]], [i + off[plat] * 1.5], PLAT[plat]["marker"], ms=2.0,
                        mfc=tint(PLAT[plat]["color"], 0.45) if PLAT[plat]["filled"] else "white",
                        mec=tint(PLAT[plat]["color"], 0.3), mew=0.4, zorder=2, gid=f"lib_{lab}_{s}")
        lo, hi = min(means.values()), max(means.values())
        ax.plot([lo, hi], [i, i], color="#d9d8d2", lw=3.2, solid_capstyle="round", zorder=1, gid=f"span_{lab}")
        for plat in ("10x", "10x_ds", "FLIGHT"):
            if plat in means:
                plat_marker(ax, means[plat], i, plat, 4.6 if plat == "FLIGHT" else 4.2, gid=f"mean_{lab}_{plat}", z=5 if plat == "FLIGHT" else 4)
        # row label: caller symbol (as in panels C-F) + name
        m = METHODS[fam]
        f = FLAIR_FILLED[arm] if filled is None else filled
        sx = xlim[0] - (xlim[1] - xlim[0]) * 0.045
        ax.plot([sx], [i], m["marker"], ms=4.6, mfc=m["mark"] if f else "white", mec=m["mark"] if not f else "white",
                mew=1.0 if not f else 0.4, zorder=5, gid=f"symbol_{lab}")
        if names:
            ax.text(sx - (xlim[1] - xlim[0]) * 0.05, i, lab + (" (transcriptome)" if fam == "flair" and arm == "annotation_free" else ""),
                    ha="right", va="center", color=m["text"], fontsize=c["small_pt"], weight="semibold" if fam == "fc" else "normal",
                    gid=f"name_{lab}")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xticks(ticks, [f"{v:.1f}" for v in ticks])
    ax.set_xlabel({"f1": "F1", "precision": "Precision", "recall": "Recall"}[metric_name] + ", exact models", labelpad=1)
    handles = [Line2D([0], [0], ls="none", marker=PLAT[p]["marker"], ms=4, mfc=PLAT[p]["color"] if PLAT[p]["filled"] else "white",
                      mec=PLAT[p]["color"] if not PLAT[p]["filled"] else "white", mew=0.9 if not PLAT[p]["filled"] else 0.4,
                      label=PLAT[p]["label"]) for p in PLAT]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 0.925), ncol=3, handletextpad=0.1, columnspacing=0.8,
               labelcolor=c["ink2"])
    fig.text(0.02, 0.95, title or ("Caller F1 by platform, SIRV GTF supplied" if arm == "reference_supplied" else
                                   "Caller F1 by platform, no annotation"), fontsize=c["size_pt"], weight="semibold", color=c["ink"])
    save(fig, name)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", default=CONFIG["bench"])
    ap.add_argument("--out", default=CONFIG["out"])
    a = ap.parse_args()
    CONFIG["out"] = Path(a.out)
    BENCH.update(json.loads(Path(a.bench).read_text()))
    style()
    fig_fidelity()
    fig_fidelity("fig2_read_fidelity_platform_grey", pal=PLAT)
    fig_fidelity("supp_read_fidelity_platform_with_depth_matched", plats=("FLIGHT", "10x", "10x_ds"))
    fig_callers("fig2_caller_f1_platform", "reference_supplied")
    fig_callers("supp_caller_f1_platform_noann", "annotation_free")
    for arm, tag in (("reference_supplied", "gtf"), ("annotation_free", "noann")):
        for met in ("precision", "recall"):
            fig_callers(f"supp_caller_{met}_platform_{tag}", arm, met,
                        title=f"{met.capitalize()} by platform, {'SIRV GTF supplied' if tag == 'gtf' else 'no annotation'}",
                        xlim=(0.0, 1.0))


if __name__ == "__main__":
    main()
