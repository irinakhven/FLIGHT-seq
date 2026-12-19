#!/usr/bin/env python3
"""
Group-mean read-class pies and sunbursts from scNoiseMeter: 10x + PacBio vs FLIGHT-seq.

Values = mean across libraries of each group of the per-library read fractions
(cohort.composition.tsv, read_frac_*), renormalised to 100 %.

  pie       : 6 distilled classes (exonic, intronic, intergenic, ambiguous, chimeric,
              mitochondrial); exonic in sky blue
  sunburst  : inner ring = distilled class, outer ring = scNoiseMeter sub-class
Each figure has a shared legend table with the 10x and FLIGHT-seq % per (sub)class,
so small slices are readable without labels on the wedges.
Colours match scnoisemeter_panels.py. Text stays editable in the PDF (fonttype 42).
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd

# =============================================================================
# CONFIG
# =============================================================================
HERE = Path(__file__).resolve().parent
CONFIG = {
    "INPUT": os.environ.get("SCNOISE_INPUT", HERE / "cohort.composition.tsv"),
    "OUT_DIR": os.environ.get("SCNOISE_OUT", HERE / "plots"),

    "GROUPS": {  # group value -> label, colour (centre text / header only)
        "10x":        {"label": "10x + PacBio", "short": "10x", "color": "#eb6834"},
        "FLIGHT-seq": {"label": "FLIGHT-seq",   "short": "FLIGHT", "color": "#2a78d6"},
    },
    "AGG": "mean",                 # "mean" or "median" across libraries

    # class -> (label, colour, [(subclass column suffix, sub label), ...])
    # order = clockwise from 12 o'clock
    "HIERARCHY": [
        ("exonic", "Exonic", "#4fa8e0", [
            ("exonic_sense", "Sense"), ("exonic_antisense", "Antisense")]),
        ("intronic", "Intronic", "#6250d6", [
            ("intronic_pure", "Pure intronic"), ("intronic_boundary", "Exon–intron boundary"),
            ("intronic_jxnspan", "Junction-spanning")]),
        ("intergenic", "Intergenic", "#c62d42", [
            ("intergenic_enriched", "Enriched"), ("intergenic_sparse", "Sparse"),
            ("intergenic_hotspot", "Hotspot"), ("intergenic_repeat", "Repeat"),
            ("intergenic_novel", "Novel")]),
        ("chimeric", "Chimeric", "#e87ba4", [("chimeric", "Chimeric")]),
        ("ambiguous", "Ambiguous", "#e0a400", [
            ("ambiguous_cod_cod", "Coding / coding"), ("ambiguous_cod_ncod", "Coding / non-coding"),
            ("ambiguous", "Other")]),
        ("mitochondrial", "Mitochondrial", "#1baf7a", [("mitochondrial", "Mitochondrial")]),
        ("multimapper", "Multimapper", "#8a8a85", [("multimapper", "Multimapper")]),
        ("unassigned", "Unassigned", "#c3c2b7", [("unassigned", "Unassigned")]),
    ],
    # palette (sky blue, violet, crimson, pink, gold, aqua) checked for colour-blind
    # separation of neighbouring wedges incl. the wrap-around; the table labels every class
    "DROP_ZERO": True,             # drop (sub)classes that are 0 in every library
    "LABEL_MIN_PCT": {"pie": 4.0, "sunburst": 8.0},  # % printed on a wedge only if >= this
    "SUB_TINTS": [0.0, 0.38, 0.62, 0.78, 0.88],  # mix with white for sub-classes, by size

    "PIE_SIZE_MM": (110, 40),
    "SUN_SIZE_MM": (150, 58),
    "FONT_SIZE": 6,
}

INK, MUTED = "#111111", "#6b6b6b"


def setup_mpl(cfg):
    import matplotlib as mpl
    mpl.use("Agg")
    fs = cfg["FONT_SIZE"]
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": fs, "text.color": INK,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })


def _mix(hex_c, t):
    c = np.array([int(hex_c[i:i + 2], 16) for i in (1, 3, 5)]) / 255
    c = c * (1 - t) + t
    return "#" + "".join(f"{int(round(v * 255)):02x}" for v in c)


def load(cfg):
    """Return tidy table: class, sub, group, pct (group aggregate, sums to 100 per group)."""
    df = pd.read_csv(cfg["INPUT"], sep="\t")
    rows = []
    for cls, clab, ccol, subs in cfg["HIERARCHY"]:
        for k, (suf, slab) in enumerate(subs):
            col = f"read_frac_{suf}"
            if col not in df.columns:
                continue
            for _, r in df.iterrows():
                rows.append({"class": cls, "class_label": clab, "class_color": ccol,
                             "sub": suf, "sub_label": slab, "sample": r["sample"],
                             "group": r["group"], "frac": float(r[col])})
    t = pd.DataFrame(rows)
    if cfg["DROP_ZERO"]:
        keep = t.groupby("sub")["frac"].transform("sum") > 0
        t = t[keep]
    per_sample = t.copy()
    agg = (t.groupby(["class", "class_label", "class_color", "sub", "sub_label", "group"],
                     sort=False)["frac"].agg([cfg["AGG"], "min", "max", "count"]).reset_index()
             .rename(columns={cfg["AGG"]: "frac_agg", "count": "n_libraries"}))
    tot = agg.groupby("group")["frac_agg"].transform("sum")
    agg["pct"] = 100 * agg["frac_agg"] / tot
    agg["min_pct"], agg["max_pct"] = 100 * agg["min"], 100 * agg["max"]
    # sub-class colours: tints of the parent, largest sub-class (pooled) darkest
    order = (agg.groupby(["class", "sub"], sort=False)["pct"].sum().reset_index()
                .sort_values(["class", "pct"], ascending=[True, False]))
    tint = {}
    for cls, g in order.groupby("class", sort=False):
        for k, s in enumerate(g["sub"]):
            tint[s] = cfg["SUB_TINTS"][min(k, len(cfg["SUB_TINTS"]) - 1)]
    agg["sub_color"] = [_mix(c, tint[s]) for c, s in zip(agg["class_color"], agg["sub"])]
    if (agg.groupby("class")["sub"].nunique() == 1).any():
        single = agg.groupby("class")["sub"].transform("nunique") == 1
        agg.loc[single, "sub_color"] = agg.loc[single, "class_color"]
    return agg, per_sample


def _class_table(agg):
    return (agg.groupby(["class", "class_label", "class_color", "group"], sort=False)["pct"]
               .sum().reset_index())


def _pct(v):
    return f"{v:.1f}" if v >= 0.1 else f"{v:.2f}" if v >= 0.01 else f"{v:.3f}"


def _ink_on(hex_c):
    c = np.array([int(hex_c[i:i + 2], 16) for i in (1, 3, 5)]) / 255
    lin = np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    return INK if (0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]) > 0.22 else "white"


def _wedge_labels(ax, wedges, vals, colors, r, cfg, kind):
    for w, v, col in zip(wedges, vals, colors):
        if v < cfg["LABEL_MIN_PCT"][kind]:
            continue
        ang = np.deg2rad((w.theta1 + w.theta2) / 2)
        ax.text(r * np.cos(ang), r * np.sin(ang), f"{v:.0f}%", ha="center", va="center",
                fontsize=cfg["FONT_SIZE"] - 0.5, color=_ink_on(col))


def _centre(ax, cfg, g, n, short=False):
    meta = cfg["GROUPS"][g]
    ax.text(0, 0.08, meta["short"] if short else meta["label"], ha="center", va="center", fontsize=cfg["FONT_SIZE"],
            fontweight="bold")
    ax.text(0, -0.1, f"n = {n}", ha="center", va="center", fontsize=cfg["FONT_SIZE"] - 1,
            color=MUTED)


def _legend_table(ax, cfg, rows, groups, title_cols):
    """rows: list of (indent, swatch colour, label, {group: pct}, bold)."""
    ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    n = len(rows) + 1
    dy = min(0.085, 0.96 / n)
    y = 0.5 + dy * n / 2
    xs = [0.72, 0.97]
    ax.text(0.0, y, "% of reads", ha="left", va="center", fontsize=cfg["FONT_SIZE"] - 0.5,
            color=MUTED)
    for x, g in zip(xs, groups):
        ax.text(x, y, title_cols[g], ha="right", va="center", fontsize=cfg["FONT_SIZE"] - 0.5,
                fontweight="bold")
    ax.plot([0, 0.98], [y - dy * 0.55] * 2, color="#cfcfcf", lw=0.5)
    for indent, colr, lab, vals, bold in rows:
        y -= dy
        x0 = 0.0 + 0.07 * indent
        ax.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
            (x0, y - dy * 0.32), 0.045, dy * 0.64, facecolor=colr, edgecolor="none"))
        ax.text(x0 + 0.065, y, lab, va="center", fontsize=cfg["FONT_SIZE"] - (0 if bold else 0.5),
                fontweight="bold" if bold else "normal")
        for x, g in zip(xs, groups):
            v = vals.get(g, np.nan)
            ax.text(x, y, "–" if np.isnan(v) else _pct(v), ha="right", va="center",
                    fontsize=cfg["FONT_SIZE"] - (0 if bold else 0.5),
                    fontweight="bold" if bold else "normal")


def pie_figure(cfg, agg, n_lib):
    import matplotlib.pyplot as plt
    groups = list(cfg["GROUPS"])
    ct = _class_table(agg)
    classes = list(dict.fromkeys(ct["class"]))
    mm = 1 / 25.4
    fig, axes = plt.subplots(1, 3, figsize=(cfg["PIE_SIZE_MM"][0] * mm, cfg["PIE_SIZE_MM"][1] * mm),
                             gridspec_kw={"width_ratios": [1, 1, 1.15], "wspace": 0.08})
    for ax, g in zip(axes[:2], groups):
        sub = ct[ct["group"] == g].set_index("class").loc[classes]
        w, _ = ax.pie(sub["pct"], colors=sub["class_color"], startangle=90, counterclock=False,
                      radius=1.0, wedgeprops=dict(width=0.42, edgecolor="white", linewidth=0.6))
        _wedge_labels(ax, w, sub["pct"].values, sub["class_color"].values, 0.79, cfg, "pie")
        _centre(ax, cfg, g, n_lib[g])
        ax.set_aspect("equal")
    rows = []
    for c in classes:
        s = ct[ct["class"] == c]
        rows.append((0, s["class_color"].iloc[0], s["class_label"].iloc[0],
                     dict(zip(s["group"], s["pct"])), False))
    _legend_table(axes[2], cfg, rows, groups,
                  {g: cfg["GROUPS"][g]["short"] for g in groups})
    fig.subplots_adjust(left=0.01, right=0.99, top=0.95, bottom=0.05)
    return fig


def sunburst_figure(cfg, agg, n_lib):
    import matplotlib.pyplot as plt
    groups = list(cfg["GROUPS"])
    ct = _class_table(agg)
    classes = list(dict.fromkeys(ct["class"]))
    mm = 1 / 25.4
    fig, axes = plt.subplots(1, 3, figsize=(cfg["SUN_SIZE_MM"][0] * mm, cfg["SUN_SIZE_MM"][1] * mm),
                             gridspec_kw={"width_ratios": [1, 1, 1.25], "wspace": 0.06})
    for ax, g in zip(axes[:2], groups):
        inner = ct[ct["group"] == g].set_index("class").loc[classes]
        outer = agg[agg["group"] == g]
        outer = pd.concat([outer[outer["class"] == c] for c in classes])
        wi, _ = ax.pie(inner["pct"], colors=inner["class_color"], startangle=90,
                       counterclock=False, radius=0.70,
                       wedgeprops=dict(width=0.32, edgecolor="white", linewidth=0.6))
        ax.pie(outer["pct"], colors=outer["sub_color"], startangle=90, counterclock=False,
               radius=1.0, wedgeprops=dict(width=0.27, edgecolor="white", linewidth=0.5))
        _wedge_labels(ax, wi, inner["pct"].values, inner["class_color"].values, 0.54, cfg, "sunburst")
        _centre(ax, cfg, g, n_lib[g], short=True)
        ax.set_aspect("equal")
    rows = []
    for c in classes:
        s = ct[ct["class"] == c]
        rows.append((0, s["class_color"].iloc[0], s["class_label"].iloc[0],
                     dict(zip(s["group"], s["pct"])), True))
        subs = agg[agg["class"] == c]
        if subs["sub"].nunique() > 1:
            for sname in dict.fromkeys(subs["sub"]):
                ss = subs[subs["sub"] == sname]
                rows.append((1, ss["sub_color"].iloc[0], ss["sub_label"].iloc[0],
                             dict(zip(ss["group"], ss["pct"])), False))
    _legend_table(axes[2], cfg, rows, groups,
                  {g: cfg["GROUPS"][g]["short"] for g in groups})
    fig.subplots_adjust(left=0.01, right=0.99, top=0.97, bottom=0.03)
    return fig


def main(cfg):
    import matplotlib.pyplot as plt
    setup_mpl(cfg)
    os.makedirs(cfg["OUT_DIR"], exist_ok=True)
    agg, per_sample = load(cfg)
    n_lib = per_sample.groupby("group")["sample"].nunique().to_dict()
    out = os.path.join(cfg["OUT_DIR"], "scnoisemeter")
    for name, fn in [("pie", pie_figure), ("sunburst", sunburst_figure)]:
        fig = fn(cfg, agg, n_lib)
        fig.savefig(f"{out}_{name}.pdf"); fig.savefig(f"{out}_{name}.svg")
        fig.savefig(f"{out}_{name}.png", dpi=300)
        plt.close(fig)
    src = agg[["class_label", "sub_label", "group", "n_libraries", "pct", "min_pct", "max_pct"]]
    src.to_csv(f"{out}_pie_sunburst_source_data.tsv", sep="\t", index=False, float_format="%.5g")
    piv = src.pivot_table(index=["class_label", "sub_label"], columns="group", values="pct",
                          sort=False)
    print(piv.round(3).to_string())
    print(f"\nWritten to {cfg['OUT_DIR']}")


if __name__ == "__main__":
    main(CONFIG)
