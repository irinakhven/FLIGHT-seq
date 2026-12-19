"""
ed9_figure.py
=============
Extended Data Fig. 9: organoid vs adult and fetal retina splicing, controls for technology, age and classification.
Only loads the tables written by ed9_data.py (DATA) and plots them; marks and colours follow Fig. 5 (fig08 CONFIG).

    python ed9_figure.py          # -> FIG_DIR/ed9_organoid_retina_controls.{pdf,svg} + _legend.md
"""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
# ============================== CONFIG ======================================
CONFIG = {
    "DATA": Path(os.environ.get("ED9_DATA", HERE / "data")),
    "FIG_DIR": Path(os.environ.get("FIG_DIR", HERE / "figures")),
    "NAME": "ed9_organoid_retina_controls",
    "LEGEND": HERE / "ed9_legend.md",
    # Fig. 5 colours (fig08_isoform_fidelity.py CONFIG["COLORS"])
    "C": {"early": "#F6C28B", "intermediate": "#E08A2E", "adult": "#9C4F12", "retina": "#1B8A7A",
          "isoseq": "#6A51A3", "novel": "#C51B7D", "fetal": "#8A9A45"},
    "STUDY_MARKERS": {"Farkas 2013": "o", "Li 2014": "s", "Schumacker 2020": "^"},
    "CLASSES": [("retina_supported", "Used in retina", "#1B8A7A"), ("partly_supported", "Partly used", "#8CC5BC"),
                ("reduced", "Reduced in retina", "#BDBDBD"), ("organoid_biased", "Organoid-biased", "#C51B7D"),
                ("early_only", "Early-organoid only", "#F6C28B")],
    "FETAL_BINS": [("fetal_used", "Used (≥ 0.1)", "#5B6E1E"), ("fetal_low", "Low (0.02–0.1)", "#C9D59C"),
                   ("fetal_absent", "Absent (≤ 0.02)", "#D4D4D4")],
    "SWITCH_ROWS": [("internal_switch", "Internal"), ("internal_unresolved", "Internal, unresolved"),
                    ("alt_first_exon", "Alternative first exon"), ("alt_last_exon", "Alternative last exon"),
                    ("3prime_bias_risk", "3′-bias risk (excluded)")],
    "SPAN_STATUS": [("confirmed", "Switch confirmed", "#4D4D4D"), ("not_confirmed", "Not confirmed", "#BDBDBD"),
                    ("untestable", "No junction pair / < 20 reads", "#EDEDED")],
    "SIDE": [("retina", "Adult-retina isoform", "#1B8A7A"), ("tie", "Tie", "#D4D4D4"),
             ("organoid", "Organoid isoform", "#E08A2E")],
    "VARIANTS": [("main", "Main analysis (Fig. 5c)", "o", 3.6), ("fetal", "Fetal-used genes removed", "^", 3.2),
                 ("isoseq", "Iso-Seq-used genes removed", "D", 2.6),
                 ("internal", "Terminal novel exons excluded", "s", 2.8), ("allstudies", "Depleted in every study", "v", 3.2)],
    "OR_LIM": (0.125, 32),
}
# ============================================================================
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

import ed9_plot_style as sf  # noqa: E402

sf.apply_style()
TXT = sf.SIZES["text"] if hasattr(sf, "SIZES") else 7
GRID = "#B0B0B0"


def hbar_stack(ax, rows, parts, colors):
    """100% stacked horizontal bars; rows top to bottom; parts: list of arrays (one per segment)"""
    tot = np.sum(parts, axis=0).astype(float)
    left = np.zeros(len(rows))
    y = np.arange(len(rows))
    for p, c in zip(parts, colors):
        w = np.where(tot > 0, p / np.maximum(tot, 1) * 100, 0)
        ax.barh(y, w, left=left, height=0.7, color=c, linewidth=0)
        left += w
    ax.set_ylim(len(rows) - 0.5, -0.5); ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100])
    return tot


def main(cfg=CONFIG):
    C = cfg["C"]; D = cfg["DATA"]
    pc = pd.read_csv(D / "pc1_by_age.tsv", sep="\t", index_col=0)
    kj = pd.read_csv(D / "key_junction_classes.tsv", sep="\t").set_index("cls")
    sw = pd.read_csv(D / "switches.tsv", sep="\t").set_index("category")
    rb = pd.read_csv(D / "geneset_robustness.tsv", sep="\t")

    fig = sf.new_figure(180, 168)
    # ------------------------------------------------------------------ a: PC1 by age
    T1 = 6
    ax = sf.add_axes_mm(fig, 9, T1, 40, 36)
    axr = sf.add_axes_mm(fig, 51.5, T1, 14, 36, sharey=ax)
    rng = np.random.default_rng(0)
    f = pc[pc.kind == "fetal"]
    ax.scatter(f.age_weeks, f.PC1, s=14, marker="^", color=C["fetal"], edgecolor="black", linewidth=0.3, zorder=3)
    for st in ["early", "intermediate", "adult"]:
        o = pc[(pc.kind == "organoid") & (pc.stage == st)]
        ax.scatter(o.age_weeks + rng.uniform(-0.35, 0.35, len(o)), o.PC1, s=14, color=C[st], edgecolor="black",
                   linewidth=0.3, zorder=3)
    ax.set_xlim(4, 41); ax.set_xticks([10, 20, 30, 40]); ax.set_xlabel("Age (weeks)")
    ax.set_ylim(-10, 6); ax.set_yticks([-10, -5, 0, 5])
    sf.ylabel(ax, "Annotated-site PC1 (42%)", 1)
    r = pc[pc.kind == "retina"]
    for study, mk in cfg["STUDY_MARKERS"].items():
        q = r[r.study == study]
        axr.scatter(rng.uniform(-0.25, 0.25, len(q)), q.PC1, s=12, marker=mk, facecolor="none", edgecolor=C["retina"],
                    linewidth=0.6, zorder=3)
    iso = pc[pc.kind == "isoseq"]
    axr.scatter(1 + rng.uniform(-0.15, 0.15, len(iso)), iso.PC1, s=16, marker="D", color=C["isoseq"], edgecolor="black",
                linewidth=0.3, zorder=3)
    axr.set_xlim(-0.7, 1.7); axr.set_xticks([0, 1]); axr.set_xticklabels(["RNA-\nseq", "Iso-\nSeq"])
    axr.tick_params(axis="y", left=False, labelleft=False); axr.spines["left"].set_visible(False)
    axr.set_xlabel("Adult")
    sf.panel_letter(fig, "a", 0, 0, title="Annotated splice sites, PC1 by age", over=[ax, axr])
    k1 = sf.key(axr, {"w20–21": C["early"], "w26–32": C["intermediate"], "w38": C["adult"]}, title="Organoids",
                anchor=(1.12, 1.02))
    sf.key(axr, {"D52–136": C["fetal"]}, title="Fetal retina", markers="^", anchor=(1.12, 0.56))
    leg = sf.key(axr, {"Farkas 2013": C["retina"], "Li 2014": C["retina"], "Schumacker 2020": C["retina"],
                       "Iso-Seq": C["isoseq"]}, title="Adult retina",
                 markers={"Farkas 2013": "o", "Li 2014": "s", "Schumacker 2020": "^", "Iso-Seq": "D"}, anchor=(1.12, 0.33))
    for h in leg.legend_handles[:3]:
        h.set_markerfacecolor("none"); h.set_markeredgecolor(C["retina"]); h.set_markeredgewidth(0.6)

    # ------------------------------------------------------------------ b-d: key-junction classes
    cls = [c for c, _, _ in cfg["CLASSES"]]; labs = [l for _, l, _ in cfg["CLASSES"]]; cols = [c for _, _, c in cfg["CLASSES"]]
    H = 25; y = np.arange(len(cls))
    axb = sf.add_axes_mm(fig, 116, T1, 16, H)
    n = kj.loc[cls, "key_junctions"].to_numpy()
    axb.barh(y, n, height=0.7, color=cols, linewidth=0)
    axb.set_yticks(y); axb.set_yticklabels(labs); axb.set_ylim(len(cls) - 0.5, -0.5)
    axb.set_xlim(0, 3400); axb.set_xticks([0, 2000]); axb.set_xticklabels(["0", "2,000"])
    axb.set_xlabel("Key junctions")
    for yi, v in zip(y, n):
        axb.text(v + 60, yi, f"{v:,}", va="center", fontsize=TXT)
    sf.panel_letter(fig, "b", 91, 0, title=None)
    fig.text(122 / 180, 1 - 1 / 168, "Novel isoforms", fontsize=7, weight="bold", va="top", ha="center")

    axc = sf.add_axes_mm(fig, 137, T1, 14, H)
    cov = kj.loc[cls, "isoseq_covered"].to_numpy(); used = kj.loc[cls, "isoseq_used"].to_numpy()
    pc_used = used / cov * 100
    axc.barh(y, pc_used, height=0.7, color=cols, linewidth=0)
    axc.set_ylim(len(cls) - 0.5, -0.5); axc.set_yticks(y); axc.tick_params(axis="y", labelleft=False)
    axc.set_xlim(0, 50); axc.set_xticks([0, 25, 50]); axc.set_xlabel("Used (%)")
    for yi, v in zip(y, pc_used):
        axc.text(v + 1.2, yi, f"{v:.0f}", va="center", fontsize=TXT)
    sf.panel_letter(fig, "c", 132, 0, title="Adult Iso-Seq", over=axc)

    axd = sf.add_axes_mm(fig, 157, T1, 19, H)
    parts = [kj.loc[cls, k].to_numpy() for k, _, _ in cfg["FETAL_BINS"]]
    hbar_stack(axd, cls, parts, [c for _, _, c in cfg["FETAL_BINS"]])
    axd.set_yticks(y); axd.tick_params(axis="y", labelleft=False); axd.set_xlabel("Covered (%)")
    ab = kj.loc["organoid_biased"]; v = ab.fetal_absent / ab.fetal_covered * 100
    axd.text(100 - v / 2, cls.index("organoid_biased"), f"{v:.0f}%", ha="center", va="center", fontsize=TXT)
    sf.panel_letter(fig, "d", 154, 0, title="Fetal retina", over=axd)
    sf.key(axd, {l: c for _, l, c in cfg["FETAL_BINS"]}, markers="s", title="Fetal PSI", loc="upper right", anchor=(1.0, -0.52))

    # ------------------------------------------------------------------ e: switches
    T2 = 64; HE = 19; GAP = 8.5
    rows = [k for k, _ in cfg["SWITCH_ROWS"]]; yl = [l for _, l in cfg["SWITCH_ROWS"]]; ye = np.arange(len(rows))
    side_cols = [c for _, _, c in cfg["SIDE"]]
    tops = [T2 + 3, T2 + 3 + HE + GAP, T2 + 3 + 2 * (HE + GAP)]
    axes_e = [sf.add_axes_mm(fig, 31, t_, 49, HE) for t_ in tops]
    parts = [[sw.loc[rows, c].to_numpy() for c, _, _ in cfg["SPAN_STATUS"]],
             [sw.loc[rows, "supports_retina_top"].to_numpy(), sw.loc[rows, "tie"].to_numpy(), sw.loc[rows, "supports_organoid_top"].to_numpy()],
             [sw.loc[rows, "fetal_adult_like"].to_numpy(), np.zeros(len(rows)), sw.loc[rows, "fetal_organoid_like"].to_numpy()]]
    colsets = [[c for _, _, c in cfg["SPAN_STATUS"]], side_cols, side_cols]
    titles = ["Spanning organoid reads, all switches", "Adult Iso-Seq, confirmed switches", "Fetal retina, confirmed switches"]
    for k, (a_, p_, c_, t_) in enumerate(zip(axes_e, parts, colsets, titles)):
        tot = hbar_stack(a_, rows, p_, c_)
        a_.set_yticks(ye); a_.set_yticklabels(yl)
        if k < 2:
            a_.tick_params(axis="x", labelbottom=False)
        a_.text(1.0, 1.02, t_, transform=a_.transAxes, ha="right", va="bottom", fontsize=TXT)
        for yi, n_ in zip(ye, tot):
            if n_ > 0:
                a_.text(101.5, yi, f"{int(n_)}", va="center", fontsize=TXT)
            elif k > 0:
                a_.text(50, yi, "not tested", ha="center", va="center", fontsize=TXT)
    axes_e[-1].set_xlabel("Switches (%)")
    sf.panel_letter(fig, "e", 0, T2 - 6, title="Annotated-isoform switches", over=axes_e)
    sf.key(axes_e[-1], {l: c for _, l, c in cfg["SPAN_STATUS"]}, markers="s", title="Spanning reads", loc="upper left",
           anchor=(-0.6, -0.55), ncols=1)
    sf.key(axes_e[-1], {l: c for _, l, c in cfg["SIDE"]}, markers="s", title="Supports", loc="upper left",
           anchor=(0.25, -0.55), ncols=1)

    # ------------------------------------------------------------------ f: gene-group robustness
    lab_order = rb[rb.variant == "main"][["label", "block"]].drop_duplicates()
    blocks = list(dict.fromkeys(lab_order.block))
    ypos, yy, ticks, tlabs, bpos = {}, 0.0, [], [], []
    for b in blocks:
        bpos.append((yy, b)); yy += 1.0
        for l in lab_order[lab_order.block == b].label:
            ypos[l] = yy; ticks.append(yy); tlabs.append(l); yy += 1.0
        yy += 0.4
    nrow = yy - 0.4
    axf = sf.add_axes_mm(fig, 131, T2, 46, nrow * 3.6)
    lo, hi = cfg["OR_LIM"]
    axf.axvline(1, color=GRID, lw=sf.LINEWIDTHS["axis"], zorder=0)
    offs = np.linspace(-0.36, 0.36, len(cfg["VARIANTS"]))
    for (v, lab, mk, ms), dy in zip(cfg["VARIANTS"], offs):
        d = rb[rb.variant == v]
        for row in d.itertuples():
            orr = np.clip(row.mh_odds_ratio if np.isfinite(row.mh_odds_ratio) else hi, lo, hi)
            sig = row.q_enriched < 0.05
            axf.plot(orr, ypos[row.label] + dy, marker=mk, ms=ms, ls="", mec=C["novel"], mew=0.6,
                     mfc=C["novel"] if sig else "white", zorder=3, clip_on=False)
    axf.set_xscale("log"); axf.set_xlim(lo, hi)
    axf.set_xticks([0.25, 1, 4, 16]); axf.set_xticklabels(["0.25", "1", "4", "16"]); axf.minorticks_off()
    axf.set_ylim(nrow, 0); axf.set_yticks(ticks); axf.set_yticklabels(tlabs)
    axf.tick_params(axis="y", length=0)
    for yb, b in bpos:
        axf.text(-0.02, yb + 0.15, b, transform=axf.get_yaxis_transform(), ha="right", va="center", fontsize=TXT,
                 fontweight="bold")
    axf.set_xlabel("Odds ratio vs other testable genes")
    sf.panel_letter(fig, "f", 88, T2 - 6, title="Gene groups, alternative definitions", over=axf)
    hs = [Line2D([], [], marker=mk, ls="", ms=ms, mec=C["novel"], mfc=C["novel"], mew=0.6) for _, _, mk, ms in cfg["VARIANTS"]]
    hs += [Line2D([], [], marker="o", ls="", ms=3.6, mec=C["novel"], mfc="white", mew=0.6)]
    labels = [l for _, l, _, _ in cfg["VARIANTS"]] + ["Not significant (FDR ≥ 0.05)"]
    fig.legend(hs, labels, loc="upper left", bbox_to_anchor=sf_mm(fig, 88, T2 + nrow * 3.6 + 10), ncols=2,
               handlelength=1.0, columnspacing=1.2, borderaxespad=0, borderpad=0, frameon=False,
               title="Definition of an organoid-biased gene (filled: FDR < 0.05)", alignment="left")
    return fig


def sf_mm(fig, left, top):
    w, h = fig.get_size_inches() * 25.4
    return (left / w, 1 - top / h)


if __name__ == "__main__":
    fig = main()
    sf.save(fig, CONFIG["FIG_DIR"] / CONFIG["NAME"], legend=CONFIG["LEGEND"] if CONFIG["LEGEND"].exists() else None,
            formats=("pdf", "svg"))
