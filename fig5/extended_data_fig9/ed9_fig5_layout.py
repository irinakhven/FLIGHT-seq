"""
ed9_fig5_layout.py
==================
Figure 5 in the author's three-panel layout (A PCA, B event rows, C gene groups), drawn from the tables written by
ed9_fig5_rebuild.py on the VM (no recomputation):
  FIG_DIR/fig5_rebuilt_pca_scores.tsv      fig08 PCA scores (annotated / novel sites; fetal and Iso-Seq projected)
  FIG_DIR/fig5_rebuilt_event_psi.tsv       event PSI per library (organoids: spanning molecules from the BAM)
  FIG_DIR/fig5_rebuilt_panel_c_values.tsv  MH odds ratios (novel organoid-biased; confirmed annotated-isoform switches)
Structures: chain_structures.tsv.gz; event chains as in ed9_fig5_rebuild.CONFIG.
Output: FIG_DIR/fig5_final.{pdf,png}  (Type 42 fonts, Illustrator-editable)
"""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
# ============================== CONFIG ======================================
CONFIG = {
    "FIG_DIR": Path(os.environ.get("FIG_DIR", HERE / "figures")),
    "TABLES": Path(os.environ.get("FIG5_TABLES", HERE / "figures")),
    "SIZE": (7.44, 5.53),                     # inches (as Figure5_Flight-seq_ver1_1.pdf)
    "PCA_STATS": HERE / "data/fig5_pca_variance.tsv",
    "STRUCTURES": HERE / "data/fig5b_chain_structures.tsv",
    "PARTNERS": HERE / "data/fig5b_event_partners.tsv",
    "OR_LIM": (0.08, 20),                    # OR = 0 (no flagged genes) drawn as "<" at the left edge
    "SIZES": (7, 6, 5.5),                    # title / label / tick pt
    "FONT": "Liberation Sans",
    "WHAT": {"STX3": "novel 3′ splice site"},  # row captions overriding ed9_fig5_rebuild.CONFIG
}
# ============================================================================
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(HERE))
import ed9_fig5_rebuild as rb  # noqa: E402

sx, f8 = rb.sx, rb.f8
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402


def main(cfg=CONFIG):
    T = cfg["TABLES"]
    P = pd.read_csv(T / "fig5_rebuilt_pca_scores.tsv", sep="\t", index_col=0)
    E = pd.read_csv(T / "fig5_rebuilt_event_psi.tsv", sep="\t")
    V = pd.read_csv(T / "fig5_rebuilt_panel_c_values.tsv", sep="\t")
    c8 = dict(f8.CONFIG); c8["NUCLEI"] = {}; c8["FETAL"] = True; c8["SIZES"] = cfg["SIZES"]
    f8.style(c8); plt.rcParams["font.family"] = cfg["FONT"]; C = c8["COLORS"]; fs = c8["SIZES"]
    W, H = cfg["SIZE"]
    fig = plt.figure(figsize=(W, H))
    ax_in = lambda x, top, w, h: fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H])   # noqa: E731
    txt = lambda x, top, t, **k: fig.text(x / W, 1 - top / H, t, **k)                      # noqa: E731
    big = lambda x, top, t: txt(x, top, t, fontweight="bold", fontsize=fs[0] + 2, va="top")   # noqa: E731

    # ---------------- A: PCA
    big(0.0, 0.0, "A")
    S = P[["kind", "stage", "week", "study"]]
    stats = pd.read_csv(cfg["PCA_STATS"], sep="\t", index_col="site_set")
    for i, key in enumerate(["annotated", "novel"]):
        ax = ax_in(0.3 + i * 1.68, 0.2, 1.45, 1.3)
        PP = P[[f"{key}_PC1", f"{key}_PC2"]].rename(columns=lambda c: c.split("_")[1])
        fit = stats.loc[key]
        f8.draw_pca(ax, c8, S, PP, (fit.pc1, fit.pc2), "")
        n = f"{fit.features / 1000:.1f}k" if key == "annotated" else str(int(fit.features))
        ax.set_title(f"{key.capitalize()} splice sites (n = {n})", fontsize=fs[1])
        if i == 0:
            h, l = ax.get_legend_handles_labels()
    order = [0, 1, 2, 4, 5, 6, 3, 7]          # retina studies | organoids | Iso-Seq, fetal
    fig.legend([h[k] for k in order], [l[k].replace(" (projected)", " (proj.)") for k in order], loc="upper left",
               bbox_to_anchor=(0.05 / W, 1 - 1.78 / H), ncols=3, handletextpad=0.2, columnspacing=0.8, labelspacing=0.35,
               borderaxespad=0, fontsize=fs[2])

    # ---------------- C: gene groups
    big(0.0, 2.42, "C")
    txt(0.22, 2.44, "Gene groups carrying organoid-enriched isoforms", fontweight="bold", va="top", fontsize=fs[0])
    axc = ax_in(1.62, 2.68, 1.78, 2.15)
    rows = V[V.analysis == "novel"][["label", "block"]].drop_duplicates()
    blocks = list(dict.fromkeys(rows.block)); y = 0; ys = {}; bstart = []
    for b in blocks:
        bstart.append((b, y)); y += 0.6
        for lab in rows[rows.block == b].label:
            ys[lab] = y; y += 1
        y += 0.2
    lo, hi = cfg["OR_LIM"]
    for key, col, off in [("novel", C["novel"], -0.15), ("known", C["known"], 0.15)]:
        for r in V[V.analysis == key].itertuples():
            orr = float(np.clip(r.mh_odds_ratio, lo * 1.15, hi / 1.05))
            sig = (r.q_enriched < 0.05) if r.mh_odds_ratio >= 1 else (r.q_depleted < 0.05)
            axc.scatter([orr], [ys[r.label] + off], s=14, marker="<" if r.mh_odds_ratio == 0 else "o",
                        fc=col if sig else "white", ec=col, lw=0.8, zorder=3)
    axc.axvline(1, color="0.6", lw=0.6, zorder=1)
    for b, y0 in bstart[1:]:
        axc.axhline(y0 - 0.2, color="0.85", lw=0.5)
    for b, y0 in bstart:
        axc.text(0.99, y0 + 0.05, b, transform=axc.get_yaxis_transform(), ha="right", va="center", fontsize=fs[2], color="0.4")
    axc.set_xscale("log"); axc.set_xlim(lo, hi)
    ticks = [0.125, 0.25, 0.5, 1, 2, 4, 8, 16]
    axc.set_xticks(ticks); axc.set_xticklabels([f"{t:g}" for t in ticks]); axc.minorticks_off()
    axc.set_yticks(list(ys.values())); axc.set_yticklabels(list(ys.keys())); axc.set_ylim(y - 0.1, -0.2)
    axc.tick_params(axis="y", length=0)
    axc.set_xlabel("Odds ratio vs other testable genes")
    hs = [Line2D([], [], ls="", marker="o", mfc="0.3", mec="0.3", ms=4.5), Line2D([], [], ls="", marker="o", mfc="white", mec="0.3", ms=4.5)]
    hc = [Line2D([], [], ls="", marker="o", mfc=C["novel"], mec=C["novel"], ms=4.5), Line2D([], [], ls="", marker="o", mfc=C["known"], mec=C["known"], ms=4.5)]
    hz = Line2D([], [], ls="", marker="<", mfc="white", mec="0.3", ms=4.5)
    fig.legend(hc + [hz] + hs, ["Novel organoid-biased", "Confirmed annotated-isoform switches", "OR = 0 (none flagged)",
                                "FDR < 0.05", "not significant"], loc="lower left", bbox_to_anchor=(0.05 / W, 0.02 / H), ncols=2,
               handletextpad=0.2, labelspacing=0.3, columnspacing=1.0, borderaxespad=0, fontsize=fs[2])

    # ---------------- B: events
    big(3.6, 0.0, "B")
    st = pd.read_csv(cfg["STRUCTURES"], sep="\t").set_index("chain_id")
    PR = pd.read_csv(cfg["PARTNERS"], sep="\t").set_index("gene")
    Sl = E.drop_duplicates("sample").set_index("sample")[["kind", "stage", "week"]]
    t = 0.0; last = None; first_in_group = False
    evs = rb.CONFIG["EVENTS"]
    for i, ev in enumerate(evs):
        if "chain" not in ev:
            ev = dict(ev, chain=PR.loc[ev["gene"], "chain"], partner=PR.loc[ev["gene"], "partner"],
                      span=(int(PR.loc[ev["gene"], "span_start"]), int(PR.loc[ev["gene"], "span_end"])))
        else:
            c, s, ea, eb = sx.jp(ev["junction"])
            grp = [(a, b) for cid in [ev["chain"], ev["partner"]] for a, b in sx.chain_introns(st, cid)[3] if sx.near(a, b, ea, eb, 6)[0]]
            ev = dict(ev, span=(min(a for a, _ in grp), max(b for _, b in grp)))
        if ev["group"] != last:
            t += 0.0 if last is None else 0.12
            txt(7.4, t + 0.02, c8["GROUP_TITLES"][ev["group"]], fontweight="bold", va="top", ha="right", fontsize=fs[0])
            t += 0.25; last = ev["group"]; first_in_group = True
        nxt = evs[i + 1]["group"] if i + 1 < len(evs) else None
        axs = ax_in(4.35, t + 0.14, 1.85, 0.34); axp = ax_in(6.62, t + 0.06, 0.78, 0.42)
        chrom, strand, exA = f8.chain_exons(st, ev["chain"]); _, _, exB = f8.chain_exons(st, ev["partner"])
        if ev["group"].startswith("novel"):
            cA, cB, lA, lB = C["novel"], C["known"], "novel", "annotated"
        else:
            cA, cB, lA, lB = C["retina"], C["adult"], "retina", "organoid"
        Lw = f8.draw_structure(axs, c8, chrom, strand, exA, exB, lA, lB, cA, cB, ev["span"])
        txt(3.75, t + 0.08, ev["gene"], fontweight="bold", va="top", fontsize=fs[1])
        txt(4.4, t + 0.5, f"{chrom}, {Lw / 1000:.1f} kb shown", va="top", fontsize=fs[2], color="0.5")
        txt(6.15, t + 0.5, cfg["WHAT"].get(ev["gene"], ev["what"]), va="top", ha="right", fontsize=fs[2], color="0.3")
        Ei = E[E.gene == ev["gene"]][["sample", "reads", "denominator", "psi"]]
        f8.draw_psi(axp, c8, Sl, Ei, show_x=(nxt != ev["group"]))
        axp.set_ylabel("PSI", fontsize=fs[2], labelpad=1)
        if first_in_group:
            axp.set_title("Event junction usage", fontsize=fs[1], pad=3, loc="center")
            first_in_group = False
        t += 0.6 + (0.3 if nxt != ev["group"] else 0)
    cfg["FIG_DIR"].mkdir(parents=True, exist_ok=True)
    for fmt in ["pdf", "png"]:
        fig.savefig(cfg["FIG_DIR"] / f"fig5_final.{fmt}", bbox_inches=None)
    print("height used (in):", round(t, 2))


if __name__ == "__main__":
    main()
