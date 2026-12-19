"""
fig09_retina_genes.py
=====================
Companion figure to fig08 (panels d-i style) for well-known retina / inherited-retinal-disease genes: isoform structure
around each event (left) and PSI of the event junction per library (right): organoids by stage, adult retina short-read
(recount3), Iso-Seq (Riepe 2024), fetal retina D52-D136 (Hoshino 2017; FIG_FETAL=0 to omit) and, optionally (FIG_NUCLEI="BD186a,1419"), adult retina nuclei long reads.

All drawing and counting functions come from fig08_isoform_fidelity.py (same folder), so PSI definitions, partner
choice, intron compression and colours are identical to the main figure. Output: PDF with editable text (Type 42).
Outputs (fig08 FIG_DIR): fig_retina_genes[_with_nuclei].pdf, event_psi_retina_genes[_with_nuclei].tsv,
event_partners_retina_genes.tsv
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fig08_isoform_fidelity as f8     # noqa: E402

# ============================== CONFIG ======================================
CONFIG = dict(f8.CONFIG)
CONFIG.update({
    # group: novel_shared / novel_retina / novel_org / known_switch ; chain = highlighted isoform ;
    # partner = None -> most-UMI annotated chain using the competing junction ; enriched = organoid / retina / both
    "EVENTS": [
        dict(gene="STX3", group="novel_shared", chain="SC_STX3_682e389e4a0b4b", partner=None,
             junction="chr11:59803301-59803839(+)", what="novel 3′ splice site (−9 nt)", enriched="both"),
        dict(gene="EYS", group="novel_shared", chain="SC_EYS_334b08818ac6be", partner=None,
             junction="chr6:65303120-65334979(-)", what="novel 3′ splice site", enriched="both"),
        dict(gene="GUCY2D", group="novel_retina", chain="SC_GUCY2D_26a8575fcf2f32", partner=None,
             junction="chr17:8016555-8017027(+)", what="novel 3′ splice site", enriched="retina"),
        dict(gene="OPN1SW", group="novel_org", chain="SC_OPN1SW_53ce197e775454", partner=None,
             junction="chr7:128774664-128775438(-)", what="169-nt exon skipped", enriched="organoid"),
        dict(gene="RPGRIP1", group="novel_org", chain="SC_RPGRIP1_7402623b78d4ef", partner=None,
             junction="chr14:21302585-21303366(+)", what="novel 3′ splice site", enriched="organoid"),
        dict(gene="RIMS2", group="novel_org", chain="SC_RIMS2_a0b128f94e7315", partner=None,
             junction="chr8:103975507-103976573(+)", what="novel last exon (alt. 3′ site)", enriched="organoid"),
        dict(gene="PCDH15", group="novel_org", chain="SC_PCDH15_3c14fcff06f411", partner=None,
             junction="chr10:54173930-54183443(-)", what="novel last exon", enriched="organoid"),
        dict(gene="RP1", group="novel_org", chain="SC_RP1_346378fda502ad", partner=None,
             junction="chr8:54621582-54624669(+)", what="exon skipped", enriched="organoid"),
    ],
    "GROUP_TITLES": {"novel_shared": "Novel isoforms used in organoids and adult retina",
                     "novel_retina": "Novel isoform used more in adult retina",
                     "novel_org": "Novel isoforms enriched in organoids",
                     "known_switch": "Annotated isoforms used differently in organoids and retina"},
    "FIGSIZE": (7.2, None),                 # height follows the number of rows
    "ROW_H": 0.62, "HEAD_H": 0.22,
    "OUT_STEM": "retina_genes",
})
# ============================================================================

import numpy as np                      # noqa: E402
import pandas as pd                     # noqa: E402
import matplotlib.pyplot as plt         # noqa: E402
from matplotlib.lines import Line2D     # noqa: E402
from scipy import sparse                # noqa: E402


def main(cfg=CONFIG):
    out = cfg["FIG_DIR"]; out.mkdir(parents=True, exist_ok=True)
    f8.style(cfg)
    D = f8.load(cfg); S = f8.sample_table(cfg, D)
    sfx = "_with_nuclei" if cfg["NUCLEI"] else ""
    RI = f8.RepIndex(D["rep"], cfg["SHIFT_NT"])
    ch = f8.nv.load_chains(cfg)
    tot = np.asarray(sparse.load_npz(cfg["OUT_DIR"] / "pb_lib_celltype.npz").sum(0)).ravel()
    ST = pd.read_csv(cfg["OUT_DIR"] / "chain_structures.tsv.gz", sep="\t").set_index("chain_id")
    num, den = f8.retina_raw_counts(cfg, cfg["EVENTS"], D["NUC"], D["FL"])
    EV, PR = [], []
    for i, ev in enumerate(cfg["EVENTS"]):
        E, k, g = f8.event_psi(cfg, D, RI, ev, i, num, den)
        ev["_partner"] = ev["partner"] or f8.pick_partner(cfg, ch, tot, RI, ev, k, g)
        ev["_span"] = (min(D["rep"][x][2] for x in g), max(D["rep"][x][3] for x in g)); ev["_E"] = E
        EV.append(E); PR.append(dict(gene=ev["gene"], chain=ev["chain"], partner=ev["_partner"], junction=ev["junction"]))
    pd.concat(EV).merge(S, left_on="sample", right_index=True).round(4).to_csv(
        out / f"event_psi_{cfg['OUT_STEM']}{sfx}.tsv", sep="\t", index=False)
    pd.DataFrame(PR).to_csv(out / f"event_partners_{cfg['OUT_STEM']}.tsv", sep="\t", index=False)

    # ---------------- layout (inches from the top)
    fs = cfg["SIZES"]; C = cfg["COLORS"]; n = len(cfg["EVENTS"])
    ngroups = len(dict.fromkeys(e["group"] for e in cfg["EVENTS"]))
    W = cfg["FIGSIZE"][0]; H = 0.55 + ngroups * (cfg["HEAD_H"] + 0.08) + n * cfg["ROW_H"] + 0.75
    fig = plt.figure(figsize=(W, H))
    ax_in = lambda x, top, w, h: fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H])   # noqa: E731
    txt = lambda x, top, t, **k: fig.text(x / W, 1 - top / H, t, **k)                      # noqa: E731
    # legend for the PSI columns
    hs = [Line2D([], [], ls="", marker="o", mfc=C[s], mec="0.35", mew=0.3, ms=4) for s in ("early", "intermediate", "adult")]
    ls = [f"Organoid w{cfg['STAGE_LABELS'][s]}" for s in ("early", "intermediate", "adult")]
    if cfg["FETAL"]:
        hs.append(Line2D([], [], ls="", marker="^", mfc=cfg["FETAL_CMAP"][1], mec="0.3", mew=0.3, ms=4.5))
        ls.append("Fetal retina D52–136 (Hoshino 2017; light→dark = age)")
    hs += [Line2D([], [], ls="", marker="o", mfc=C["retina"], mec="none", ms=4),
           Line2D([], [], ls="", marker="o", mfc=C["isoseq"], mec="none", ms=4)]
    ls += ["Adult retina, RNA-seq (recount3)", "Adult retina, Iso-Seq"]
    for s_, lab in cfg["NUCLEI"].items():
        hs.append(Line2D([], [], ls="", marker="*", mfc=cfg["NUC_COLORS"][s_], mec="0.2", mew=0.3, ms=7))
        ls.append(f"Adult retina, {lab.replace('Nuclei', 'nuclei')}")
    hs += [Line2D([], [], color="0.1", lw=1.1)]; ls += ["median"]
    fig.legend(hs, ls, loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=4, handletextpad=0.3, columnspacing=1.2,
               borderaxespad=0, fontsize=fs[1])
    t = 0.55; last = None; letters = iter("abcdefghijklmnop"); psi_axes = []
    for i, ev in enumerate(cfg["EVENTS"]):
        if ev["group"] != last:
            t += 0.08 if last else 0
            txt(0.0, t, cfg["GROUP_TITLES"][ev["group"]], fontweight="bold", va="top", fontsize=fs[0])
            t += cfg["HEAD_H"]; last = ev["group"]
        axs = ax_in(2.45, t + 0.06, 2.6, cfg["ROW_H"] - 0.16)
        axp = ax_in(5.75, t + 0.06, 1.42, cfg["ROW_H"] - 0.2)
        chrom, strand, exA = f8.chain_exons(ST, ev["chain"]); _, _, exB = f8.chain_exons(ST, ev["_partner"])
        if ev["group"].startswith("novel"):
            colA, colB, labA, labB = C["novel"], C["known"], "novel", "annotated"
        elif ev["enriched"] == "organoid":
            colA, colB, labA, labB = C["adult"], C["retina"], "organoid", "retina"
        else:
            colA, colB, labA, labB = C["retina"], C["adult"], "retina", "organoid"
        Lw = f8.draw_structure(axs, cfg, chrom, strand, exA, exB, labA, labB, colA, colB, ev["_span"])
        txt(0.0, t + 0.1, next(letters), fontweight="bold", fontsize=fs[0] + 1, va="top")
        txt(0.18, t + 0.1, ev["gene"], fontstyle="italic", va="top", fontsize=fs[0])
        txt(0.18, t + 0.29, ev["what"], va="top", fontsize=fs[2], color="0.3")
        txt(0.18, t + 0.43, f"{chrom}, {Lw / 1000:.1f} kb shown", va="top", fontsize=fs[2], color="0.5")
        f8.draw_psi(axp, cfg, S, ev["_E"], show_x=(i == n - 1))
        psi_axes.append(axp); t += cfg["ROW_H"]
    pa = psi_axes[-1]
    yl = -1.3 - 0.75 * bool(cfg["NUCLEI"]); f0 = 1 if cfg["FETAL"] else 0
    pa.annotate("Organoid" if cfg["NUCLEI"] else "Organoid, wk", xy=(0.9, yl), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    if cfg["FETAL"]:
        pa.annotate("Fetal", xy=(3, yl), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=fs[1])
    pa.annotate("Adult retina", xy=(3.75 + f0 + 0.5 * len(cfg["NUCLEI"]), yl), xycoords=("data", "axes fraction"),
                ha="center", va="top", fontsize=fs[1])
    psi_axes[0].set_title("Event junction usage (PSI)", fontsize=fs[0], pad=4)
    for fmt in cfg["FORMATS"]:
        fig.savefig(out / f"fig_{cfg['OUT_STEM']}{sfx}.{fmt}")
    return fig, D, S


if __name__ == "__main__":
    main()
