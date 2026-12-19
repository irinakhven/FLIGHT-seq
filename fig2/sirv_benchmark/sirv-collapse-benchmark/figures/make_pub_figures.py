#!/usr/bin/env python3
"""Publication panels for the SIRV collapse benchmark (the five report figures).

Every panel is written twice:
  <name>.pdf  vector, fonts embedded as TrueType (pdf.fonttype 42), so every label stays
              a live text object in Illustrator; no clipping masks
  <name>.svg  vector, text as real <text> set in "Myriad Pro" (falls back to Source Sans 3);
              each element group carries an id, which Illustrator shows as the group name
and a <name>.png preview. Text is set in Source Sans 3, Adobe's open sibling of Myriad
with near-identical metrics, so swapping to Myriad Pro does not reflow the layout.

Each method has one colour (METHODS) used for its marks, its labels and its values in
every panel; the text colour is a darker step of the same hue where the mark colour is
too light to read as text. methods.ase holds the colours as Illustrator global swatches.

Inputs: build/bench.json and build/holdout.json (pages/build_bench_data.py,
pages/build_holdout_data.py). Values: mean of the three samples, native output, the 69
conventional SIRVs, exact match (junctions +-5 bp, ends +-50 bp); per-sample values are
drawn as small tinted marks.

  python figures/make_pub_figures.py [--out figures/pub]
"""
from __future__ import annotations

import argparse
import json
import re
import struct
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

REPO = Path(__file__).resolve().parent.parent
MM = 1 / 25.4

CONFIG = {
    "bench": REPO / "build" / "bench.json",
    "holdout": REPO / "build" / "holdout.json",
    "out": REPO / "figures" / "pub",
    "samples": ["BD144_kin", "BD144_HM", "BD144_ND"],
    "font": "Source Sans 3",
    "svg_font": "'Myriad Pro', 'Source Sans 3', sans-serif",
    "size_pt": 7,          # base text
    "small_pt": 6,         # ticks, notes
    "width_1col_mm": 89,
    "width_15col_mm": 136,
    "ink": "#1a1a1a", "ink2": "#5b5a56", "muted": "#8a8984", "grid": "#e4e3dd", "axis": "#9a9993",
    "tint": 0.55,          # per-sample marks / second-variant fills: mix with white
    "pr_mean_ms": 9.0,     # precision-recall plots: mean marker size (pt)
    "pr_sample_ms": 4.0,   # per-sample marker size (pt)
}

# One colour per method family; text = darker step of the same hue where needed.
# Validated all-pairs (normal-vision dE >= 15, worst CVD 7.4: legal with the direct labels
# and distinct marker shapes every panel carries).
METHODS = {
    "fc":        {"label": "FlightCollapse 0.6.0", "mark": "#2a78d6", "text": "#2675d3", "marker": "o"},
    "bambu":     {"label": "Bambu",                "mark": "#9d3629", "text": "#9d3629", "marker": "s"},
    "isosceles": {"label": "Isosceles",            "mark": "#60ba8d", "text": "#25855b", "marker": "D"},
    "flames":    {"label": "FLAMES",               "mark": "#d29922", "text": "#a26b00", "marker": "^"},
    "isoquant":  {"label": "IsoQuant",             "mark": "#764297", "text": "#764297", "marker": "v"},
    "flair":     {"label": "FLAIR",                "mark": "#c74c8e", "text": "#c04688", "marker": "p"},
    "isoseq":    {"label": "Iso-Seq",              "mark": "#3d3d3d", "text": "#3d3d3d", "marker": "X"},
}
# FlightCollapse generations (figure 5), one hue at three steps
FC_GEN = {
    "live": {"label": "0.5.1, live end tolerance", "color": "#9cc3ef", "ls": (0, (2.2, 1.6)), "lw": 0.9},
    "post": {"label": "0.5.1 + post-hoc 3′ N (longest end kept)", "color": "#6aa1e2", "ls": "-", "lw": 0.9},
    "fc060": {"label": "0.6.0: post-hoc 3′ N + fragment filter", "color": "#2a78d6", "ls": "-", "lw": 1.5},
}

# entries: (family, variant label, bench key or callable spec, filled)
LEG1 = [
    ("bambu", "Bambu", "Bambu", True),
    ("isosceles", "Isosceles min50", "Isosceles_min50", True),
    ("isosceles", "Isosceles min1", "Isosceles_min1", False),
    ("flames", "FLAMES", "FLAMES", True),
    ("fc", "FlightCollapse N = 500", ("FC_060", "500"), True),
    ("fc", "FlightCollapse N = 200", ("FC_060", "200"), False),
    ("flair", "FLAIR correct + collapse", "FLAIR", False),
    ("isoquant", "IsoQuant", "IsoQuant", True),
    ("isoseq", "Iso-Seq + Pigeon", "IsoSeq_Pigeon", True),
]
LEG3 = [
    ("fc", "FlightCollapse N = 500", ("FC_060", "500"), True),
    ("fc", "FlightCollapse N = 200", ("FC_060", "200"), False),
    ("isoquant", "IsoQuant", "IsoQuant", True),
    ("flair", "FLAIR transcriptome", "FLAIR", True),
    ("bambu", "Bambu", "Bambu", True),
    ("isoseq", "Iso-Seq collapse", "IsoSeq_collapse", False),
]
# label offsets in points (dx, dy, ha) -- tuned by eye on the rendered panels
LEG1_LABELS = {
    "Bambu": (-3, 6, "right"), "Isosceles min50": (-5, -1, "right"), "Isosceles min1": (0, -9, "center"),
    "FLAMES": (-7, 8, "right"), "FlightCollapse N = 500": (-6, 1.5, "right"), "FlightCollapse N = 200": (-6, -4, "right"),
    "FLAIR correct + collapse": (-6, -2.5, "right"), "IsoQuant": (0, 8, "center"), "Iso-Seq + Pigeon": (5, -2.5, "left"),
}
LEG3_LABELS = {
    "FlightCollapse N = 500": (-6, 1, "right"), "FlightCollapse N = 200": (-6, -1, "right"), "IsoQuant": (-5, -2.5, "right"),
    "FLAIR transcriptome": (-6, -1, "right"), "Bambu": (5, -2.5, "left"), "Iso-Seq collapse": (5, -2.5, "left"),
}
LEG2 = [  # family, label, holdout key, bench leg-1 key (None: not run with the full annotation), filled
    ("fc", "FlightCollapse N = 500", "FlightCollapse_060_N500", ("FC_060", "500"), True),
    ("fc", "FlightCollapse N = 200", "FlightCollapse_060_N200", ("FC_060", "200"), False),
    ("flair", "FLAIR transcriptome", "FLAIR", None, True),
    ("isoseq", "Iso-Seq + Pigeon", "IsoSeq_Pigeon", "IsoSeq_Pigeon", True),
    ("isoquant", "IsoQuant", "IsoQuant", "IsoQuant", True),
    ("flames", "FLAMES", "FLAMES", "FLAMES", True),
    ("isosceles", "Isosceles min50", "Isosceles_min50", "Isosceles_min50", True),
    ("flair", "FLAIR correct + collapse", "FLAIR_correct_collapse", "FLAIR", False),
    ("bambu", "Bambu", "Bambu", "Bambu", True),
]


# -- helpers -------------------------------------------------------------------------------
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
        "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": c["size_pt"],
        "axes.titleweight": "semibold", "axes.titlelocation": "left", "axes.titlecolor": c["ink"],
        "legend.fontsize": c["small_pt"], "legend.frameon": False, "savefig.transparent": False,
        "path.simplify": False, "axes.unicode_minus": True,
    })


def noclip(fig):
    """Illustrator turns every clip path into a clipping mask; nothing here needs one."""
    for a in fig.findobj():
        if hasattr(a, "set_clip_on"):
            a.set_clip_on(False)


def save(fig, name):
    out = CONFIG["out"]
    out.mkdir(parents=True, exist_ok=True)
    noclip(fig)
    fig.savefig(out / f"{name}.pdf")
    fig.savefig(out / f"{name}.png", dpi=300)
    svg = out / f"{name}.svg"
    fig.savefig(svg)
    s = svg.read_text()
    s = re.sub(r"font-family:\s*'?[^;\"']+'?", "font-family: " + CONFIG["svg_font"], s)
    s = re.sub(r'font-family="[^"]+"', 'font-family="' + CONFIG["svg_font"].replace('"', "'") + '"', s)
    svg.write_text(s)
    plt.close(fig)
    print("wrote", out / name, "(.pdf .svg .png)")


def cell(sample, arm, key, crit="exact", stratum="conv", sup="native"):
    m = BENCH["samples"][sample]["metrics"][arm][sup]
    if isinstance(key, tuple):
        return m[key[0]][key[1]][crit][stratum]
    return m[key][crit][stratum]


def pr(arm, key):
    """mean precision, recall, F1, models over samples + the per-sample (p, r) pairs"""
    rows = [cell(s, arm, key) for s in CONFIG["samples"]]
    mean = lambda i: sum(r[i] for r in rows) / len(rows)  # noqa: E731
    return {"p": mean(4), "r": mean(5), "f1": mean(6), "models": mean(0), "per": [(r[4], r[5]) for r in rows]}


def marker(ax, x, y, fam, filled, size=5.0, gid=None, z=4, edge=None):
    m = METHODS[fam]
    ax.plot([x], [y], m["marker"], ms=size, mfc=m["mark"] if filled else "white",
            mec=edge or (m["mark"] if not filled else "white"), mew=1.4 if not filled else 0.6, zorder=z, gid=gid)


def f1_isolines(ax, xmin, levels=(0.4, 0.6, 0.8), xmax=1.0):
    for f in levels:
        r0 = max(xmin, f / 2 + 1e-3)
        rs = [r0 + (xmax - r0) * k / 200 for k in range(201)]
        pts = [(r, f * r / (2 * r - f)) for r in rs]
        pts = [(r, p) for r, p in pts if 0 <= p <= 1.0]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=CONFIG["muted"], lw=0.45, ls=(0, (2, 2)), zorder=1,
                gid=f"f1_iso_{f}")
        ax.text(xmax + 0.008, f / (2 - f), f"F1 {f}", color=CONFIG["muted"], fontsize=CONFIG["small_pt"], va="center",
                ha="left")


def grid(ax, xs, ys):
    for v in xs:
        ax.axvline(v, color=CONFIG["grid"], lw=0.4, zorder=0)
    for v in ys:
        ax.axhline(v, color=CONFIG["grid"], lw=0.4, zorder=0)


# -- figure 1: read fidelity by length -------------------------------------------------------
def fig_fidelity():
    c = CONFIG
    fig = plt.figure(figsize=(c["width_1col_mm"] * MM, 58 * MM))
    ax = fig.add_axes([0.12, 0.2, 0.84, 0.66])
    shades = {"BD144_kin": ("#1a1a1a", "o"), "BD144_HM": ("#6e6d68", "s"), "BD144_ND": ("#a9a8a2", "^")}
    bins = None
    for s in c["samples"]:
        rows = BENCH["samples"][s]["fidelity"]["bins"]
        bins = [r["length_bin_kb"].replace(" kb", "") for r in rows]
        ys = [float(r["exact_percent"]) for r in rows]
        col, mk = shades[s]
        ax.plot(range(len(ys)), ys, color=col, lw=0.8, marker=mk, ms=2.8, mec="white", mew=0.3, label=s, gid=f"line_{s}")
    nconv = sum(1 for b in bins if "–" in b or "-" in b)
    ax.axvspan(nconv - 0.5, len(bins) - 0.5, color="#f1f0ec", lw=0, zorder=0, gid="long_constructs_band")
    ax.axvline(nconv - 0.5, color=c["muted"], lw=0.5, ls=(0, (2, 2)))
    ax.text(nconv - 0.62, 103, "69 conventional SIRVs", ha="right", va="bottom", color=c["ink2"], fontsize=c["small_pt"])
    ax.text(nconv - 0.38, 103, "15 long constructs", ha="left", va="bottom", color=c["ink2"], fontsize=c["small_pt"])
    ax.set_xticks(range(len(bins)), bins)
    ax.set_yticks([0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%"])
    ax.set_ylim(-3, 110)
    ax.set_xlim(-0.4, len(bins) - 0.6)
    grid(ax, [], [25, 50, 75, 100])
    ax.set_xlabel("SIRV length (kb)")
    ax.set_ylabel("Exact reads")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.02), handlelength=1.6, labelcolor=c["ink2"])
    fig.text(0.12, 0.95, "Exact reads fall with molecule length", fontsize=c["size_pt"], weight="semibold", color=c["ink"])
    fig.text(0.12, 0.905, "Share of reads whose whole structure matches their SIRV (junctions ±5 bp, ends ±50 bp)",
             fontsize=c["small_pt"], color=c["ink2"])
    save(fig, "fig1_read_fidelity_by_length")


# -- figures 2 and 4: precision-recall scatter -----------------------------------------------
def fig_pr(name, arm, entries, labels, xmin, title, note=None):
    c = CONFIG
    fig = plt.figure(figsize=(c["width_1col_mm"] * MM, 78 * MM))
    ax = fig.add_axes([0.12, 0.16, 0.76, 0.69])
    xt = [round(xmin + 0.1 * k, 1) for k in range(int(round((1 - xmin) / 0.1)) + 1)]
    grid(ax, xt, [0.2, 0.4, 0.6, 0.8, 1.0])
    f1_isolines(ax, xmin)
    for fam, lab, key, filled in entries:
        d = pr(arm, key)
        m = METHODS[fam]
        for p, r in d["per"]:  # per-sample spread
            ax.plot([r], [p], m["marker"], ms=c["pr_sample_ms"], mfc=tint(m["mark"]), mec="none", zorder=2,
                    gid=f"sample_{lab}")
        marker(ax, d["r"], d["p"], fam, filled, size=c["pr_mean_ms"] * (1.12 if fam == "fc" else 1.0),
               gid=f"mean_{lab}", z=5 if fam == "fc" else 4)
        # no labels on the plot: names and symbols live in the separate legend (method_symbol_key)
    ax.set_xlim(xmin, 1.0)
    ax.set_ylim(0, 1.04)
    ax.set_xticks(xt, [f"{v:.1f}" for v in xt])
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0], ["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    ax.set_xlabel("Recall")
    ax.set_ylabel("Precision")
    fig.text(0.12, 0.955, title, fontsize=c["size_pt"], weight="semibold", color=c["ink"])
    fig.text(0.12, 0.915, "Mean of 3 samples (large), each sample (small) · 69 conventional SIRVs · exact models",
             fontsize=c["small_pt"], color=c["ink2"])
    fig.text(0.12, 0.88, "Filled / open: FlightCollapse N = 500 / 200; Isosceles min50 / min1",
             fontsize=c["small_pt"], color=c["ink2"]) if arm == "reference_supplied" else None
    if note:
        fig.text(0.12, 0.012, note, fontsize=c["small_pt"], color=c["ink2"])
    save(fig, name)


# -- figure 3: hold-out ----------------------------------------------------------------------
def holdout_sums(key):
    he = nn = nre = 0
    per = []
    for s in CONFIG["samples"]:
        hs = 0
        tot = 0
        for f in HOLD["folds"]:
            c = HOLD["runs"][s][f][key]["native"]
            hs += len(c["he"])
            tot += sum(1 for h in HOLD["hidden"] if h["fold"] == f)
            nn += c["nn"]
            nre += c["nre"]
        he += hs
        per.append(hs / tot)
    n = len(HOLD["hidden"]) * len(CONFIG["samples"])
    return {"he": he, "n": n, "frac": he / n, "nn": nn, "nre": nre, "per": per}


def fig_holdout():
    c = CONFIG
    rows = []
    for fam, lab, hk, bk, filled in LEG2:
        h = holdout_sums(hk)
        h["prec"] = pr("reference_supplied", bk)["p"] if bk else None
        rows.append((fam, lab, filled, h))
    fig = plt.figure(figsize=(c["width_15col_mm"] * MM, 64 * MM))
    left, top, rowh = 0.215, 0.80, 0.078
    cols = [("Precision, full annotation", "leg 1, mean of 3 samples", 0.235, "prec"),
            ("Hidden transcripts recovered", f"exact, {rows[0][3]['n']} cases", 0.505, "frac"),
            ("Novel calls that are real", "exact hidden match", 0.775, "real")]
    width = 0.15
    for j, (h1, h2, x0, k) in enumerate(cols):
        fig.text(x0, 0.93, h1, fontsize=c["size_pt"], weight="semibold", color=c["ink"])
        fig.text(x0, 0.885, h2, fontsize=c["small_pt"], color=c["ink2"])
        fig.add_artist(Line2D([x0, x0], [top - rowh * (len(rows) - 0.4), top + rowh * 0.45], color=c["axis"], lw=0.5))
    for i, (fam, lab, filled, h) in enumerate(rows):
        m = METHODS[fam]
        y = top - i * rowh
        fig.text(cols[0][2] - 0.012, y, lab, ha="right", va="center", color=m["text"], fontsize=c["size_pt"],
                 weight="semibold" if fam == "fc" else "normal")
        fill = m["mark"] if filled else tint(m["mark"])
        vals = {"prec": h["prec"], "frac": h["frac"], "real": h["nre"] / h["nn"] if h["nn"] else 0}
        texts = {"prec": None if h["prec"] is None else f"{h['prec']:.2f}",
                 "frac": f"{h['frac'] * 100:.0f}%",
                 "real": f"{vals['real'] * 100:.0f}% of {h['nn']:,}"}
        for _, _, x0, k in cols:
            if vals[k] is None:
                fig.text(x0 + 0.006, y, "not run with full annotation", va="center", color=c["muted"], fontsize=c["small_pt"])
                continue
            w = width * vals[k]
            bar = plt.Rectangle((x0, y - rowh * 0.27), max(w, 0.002), rowh * 0.54, transform=fig.transFigure, facecolor=fill,
                                edgecolor=m["mark"], lw=0.5 if not filled else 0, gid=f"bar_{k}_{lab}")
            fig.add_artist(bar)
            xe = x0 + width * max([vals[k]] + (h["per"] if k == "frac" else []))
            fig.text(xe + 0.008, y, texts[k], va="center", color=m["text"], fontsize=c["size_pt"],
                     weight="semibold" if fam == "fc" else "normal")
            if k == "frac":  # per-sample recovery as small open dots on the bar
                for v in h["per"]:
                    fig.add_artist(Line2D([x0 + width * v], [y], marker="o", ms=2.6, mfc="white", mec=m["text"], mew=0.5,
                                          transform=fig.transFigure, gid=f"sample_dot_{lab}"))
    fig.text(0.02, 0.055, "3 folds × 3 samples, 12–14 SIRV transcripts hidden per fold; each caller in its "
             "annotation-guided mode.", fontsize=c["small_pt"], color=c["ink2"])
    fig.text(0.02, 0.015, "Dots on the recovery bars: individual samples. Lighter bars: second variant of the same method.",
             fontsize=c["small_pt"], color=c["ink2"])
    save(fig, "fig3_holdout_recovery")


# -- figure 5: FlightCollapse configurations -------------------------------------------------
def fc_series(arm, gen):
    sub = {"live": "FC_live", "post": "FC_post", "fc060": "FC_060"}[gen]
    keys = sorted(BENCH["samples"][CONFIG["samples"][0]]["metrics"][arm]["native"][sub], key=int)
    out = []
    for n in keys:
        rows = [BENCH["samples"][s]["metrics"][arm]["native"][sub][n]["exact"]["conv"] for s in CONFIG["samples"]]
        out.append((int(n), sum(r[4] for r in rows) / 3, sum(r[5] for r in rows) / 3, sum(r[6] for r in rows) / 3))
    return out


def fig_fc_configs():
    c = CONFIG
    fig = plt.figure(figsize=(c["width_15col_mm"] * MM, 70 * MM))
    panels = [("reference_supplied", "SIRV annotation supplied", 0.075), ("annotation_free", "No annotation", 0.555)]
    lab_off = {("reference_supplied", 0): (7, -5), ("reference_supplied", 200): (7, 0), ("reference_supplied", 500): (7, 0),
               ("reference_supplied", 2000): (6, 0), ("annotation_free", 0): (6, -1), ("annotation_free", 200): (7, 0),
               ("annotation_free", 500): (7, 0), ("annotation_free", 2000): (6, 0)}
    for arm, title, x0 in panels:
        ax = fig.add_axes([x0, 0.19, 0.36, 0.56])
        grid(ax, [0.76, 0.80, 0.84, 0.88, 0.92], [0.2, 0.4, 0.6, 0.8, 1.0])
        for gen in ("live", "post", "fc060"):
            g = FC_GEN[gen]
            s = fc_series(arm, gen)
            ax.plot([r for _, _, r, _ in s], [p for _, p, _, _ in s], color=g["color"], ls=g["ls"], lw=g["lw"],
                    marker="o", ms=3.4 if gen != "fc060" else 4.2, mec="none", gid=f"{arm}_{gen}")
            if gen == "fc060":
                for n, p, r, f in s:
                    if n in (200, 500):
                        ax.plot([r], [p], "o", ms=c["pr_mean_ms"], mfc=g["color"] if n == 500 else "white",
                                mec=g["color"] if n == 200 else "white", mew=1.4 if n == 200 else 0.6, zorder=5)
                    if (arm, n) in lab_off:
                        dx, dy = lab_off[(arm, n)]
                        ax.annotate(f"N {n:,}", (r, p), xytext=(dx, dy), textcoords="offset points", va="center",
                                    color=METHODS["fc"]["text"], fontsize=c["small_pt"] if n not in (200, 500) else c["size_pt"],
                                    weight="semibold" if n in (200, 500) else "normal",
                                    bbox=dict(facecolor="white", edgecolor="none", pad=0.4), zorder=6)
        ax.set_xlim(0.76, 0.92)
        ax.set_ylim(0.2, 1.0)
        ax.set_xticks([0.76, 0.80, 0.84, 0.88, 0.92], ["0.76", "0.80", "0.84", "0.88", "0.92"])
        ax.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0], ["0.2", "0.4", "0.6", "0.8", "1.0"])
        ax.set_xlabel("Recall")
        if x0 < 0.3:
            ax.set_ylabel("Precision")
        ax.set_title(title, pad=4)
    fig.text(0.075, 0.95, "FlightCollapse 3′ rules, N swept 0–2,000 bp", fontsize=c["size_pt"], weight="semibold",
             color=c["ink"])
    handles = [Line2D([0], [0], color=g["color"], ls=g["ls"], lw=g["lw"], marker="o", ms=3.4, mec="none", label=g["label"])
               for g in FC_GEN.values()]
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.07, 0.935), ncol=3, handlelength=2.2,
                     columnspacing=1.4, fontsize=c["small_pt"])
    for t in leg.get_texts():
        t.set_color(METHODS["fc"]["text"])
    fig.text(0.075, 0.015, "Mean of 3 samples · 69 conventional SIRVs · exact models. Open / filled large dot: "
             "0.6.0 at N = 200 / 500.", fontsize=c["small_pt"], color=c["ink2"])
    save(fig, "fig5_flightcollapse_configurations")


# -- colour key + Illustrator swatches -------------------------------------------------------
def fig_key():
    c = CONFIG
    fig = plt.figure(figsize=(c["width_1col_mm"] * MM, 22 * MM))
    for i, (k, m) in enumerate(METHODS.items()):
        col, row = i % 4, i // 4
        x, y = (0.03, 0.34, 0.55, 0.77)[col], 0.68 - row * 0.42
        fig.add_artist(Line2D([x], [y], marker=m["marker"], ms=5, mfc=m["mark"], mec=m["mark"], transform=fig.transFigure))
        fig.text(x + 0.03, y, m["label"], va="center", color=m["text"], fontsize=c["size_pt"])
    save(fig, "method_colour_key")


def fig_symbol_key():
    """Every symbol drawn on the precision-recall plots, at plot size, with its name: a
    starting point for the separate figure legend."""
    c = CONFIG
    seen, rows = set(), []
    for fam, lab, _, filled in LEG1 + LEG3:
        if lab not in seen:
            seen.add(lab)
            rows.append((fam, lab, filled))
    ncol = 2
    nrow = -(-len(rows) // ncol)
    fig = plt.figure(figsize=(c["width_1col_mm"] * MM, (6 + 5.2 * nrow) * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1)
    ax.set_ylim(nrow, -0.6)
    ax.axis("off")
    for i, (fam, lab, filled) in enumerate(rows):
        x, y = 0.04 + (i // nrow) * 0.5, i % nrow
        marker(ax, x, y, fam, filled, size=c["pr_mean_ms"] * (1.12 if fam == "fc" else 1.0), gid=f"key_{lab}")
        ax.text(x + 0.045, y, lab, va="center", color=METHODS[fam]["text"], fontsize=c["size_pt"])
    save(fig, "method_symbol_key")


def write_ase(path):
    """Adobe Swatch Exchange: one global RGB swatch per method mark and text colour."""
    blocks = []

    def name_bytes(s):
        return struct.pack(">H", len(s) + 1) + (s + "\0").encode("utf-16-be")

    entries = []
    for k, m in METHODS.items():
        entries.append((f"{m['label']} mark", m["mark"]))
        if m["text"] != m["mark"]:
            entries.append((f"{m['label']} text", m["text"]))
    for k, g in FC_GEN.items():
        entries.append((f"FlightCollapse {g['label']}", g["color"]))
    for name, hx in entries:
        rgb = [int(hx[i:i + 2], 16) / 255 for i in (1, 3, 5)]
        body = name_bytes(name) + b"RGB " + struct.pack(">3f", *rgb) + struct.pack(">H", 0)  # 0 = global
        blocks.append(struct.pack(">HI", 0x0001, len(body)) + body)
    path.write_bytes(b"ASEF" + struct.pack(">HHI", 1, 0, len(blocks)) + b"".join(blocks))
    print("wrote", path)


def main():
    global BENCH, HOLD
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=CONFIG["out"])
    CONFIG["out"] = Path(ap.parse_args().out)
    BENCH = json.loads(Path(CONFIG["bench"]).read_text())
    HOLD = json.loads(Path(CONFIG["holdout"]).read_text())
    style()
    fig_fidelity()
    fig_pr("fig2_leg1_full_annotation_pr", "reference_supplied", LEG1, LEG1_LABELS, 0.4,
           "Full annotation supplied")
    fig_holdout()
    fig_pr("fig4_leg3_no_annotation_pr", "annotation_free", LEG3, LEG3_LABELS, 0.1, "No annotation",
           note="FLAMES, Isosceles and Iso-Seq + Pigeon produce no models without an annotation.")
    fig_fc_configs()
    fig_key()
    fig_symbol_key()
    write_ase(CONFIG["out"] / "methods.ase")


BENCH = HOLD = None
if __name__ == "__main__":
    main()
