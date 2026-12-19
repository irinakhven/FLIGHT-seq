"""
ed9_explainers.py
=================
Two explanatory figures (not for the paper) for the organoid-vs-retina splicing analysis, drawn with real numbers:

  explainer_pca_features   how junctions are read off alignments, grouped by shared splice sites, turned into PSI,
                           assembled into the library x feature matrix and reduced by PCA (Fig. 5a); and how organoid
                           junction counts from chain assignment differ from spanning-read counts (KIF21A)
  explainer_key_junction   what a key junction is (IFT88_NNC1), how its retina class is decided and how key junctions
                           are counted

Inputs: data/prep.pkl (retina recount3 and organoid chain-assignment junction counts per library), Fig. 5a PCA scores,
chain structures, spanning-read junction table. Run after ed9_span_audit.py.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
AN = Path(os.environ.get("ANALYSIS_DIR", ROOT / "organoid_vs_retina_all19"))
# ============================== CONFIG ======================================
CONFIG = {
    "PREP": Path(os.environ.get("PREP_PKL", HERE / "data/prep.pkl")),
    "PCA": Path(os.environ.get("PCA_SCORES", AN / "results_known_isoforms/figure_isoform_fidelity/pca_scores.tsv")),
    "SPAN": Path(os.environ.get("SPAN_JUNCTIONS", ROOT / "pooled/flightcollapse_063_dedup_no3p/organoids_pooled.junctions.tsv.gz")),
    "FIG_DIR": Path(os.environ.get("FIG_DIR", HERE / "figures")),
    "C": {"retina": "#1B8A7A", "isoseq": "#6A51A3", "fetal": "#8A9A45", "early": "#F6C28B", "intermediate": "#E08A2E",
          "adult": "#9C4F12", "novel": "#C51B7D", "known": "#2166AC", "exon": "#BDBDBD", "grey": "#9E9E9E"},
    "N_HEAT": 36,
}
# ============================================================================
import pickle  # noqa: E402
from collections import defaultdict  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle, FancyBboxPatch  # noqa: E402
from matplotlib.path import Path as MPath  # noqa: E402
from matplotlib.patches import PathPatch  # noqa: E402

import ed9_plot_style as sf  # noqa: E402

sf.apply_style()
T = 7


def arc(ax, x0, x1, y, h, color, lw=1.2, up=True):
    s = 1 if up else -1
    p = MPath([(x0, y), (x0, y + s * h), (x1, y + s * h), (x1, y)], [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4])
    ax.add_patch(PathPatch(p, fc="none", ec=color, lw=lw))


def exon(ax, x0, x1, y, h, color, **kw):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, color=color, lw=0, **kw))


def clean(ax):
    ax.set_axis_off()


# --------------------------------------------------------------------------- explainer 1
def explainer_pca(cfg):
    C = cfg["C"]
    D = pickle.load(open(cfg["PREP"], "rb"))
    R, O = D["R"], D["O"].drop(columns=["BD180c_ribodepleted"])
    fig = sf.new_figure(180, 170)

    # a: reads -> junctions (CACNA2D4, minus strand drawn 5'->3' left to right)
    ax = sf.add_axes_mm(fig, 2, 7, 92, 50); clean(ax)
    sf.panel_letter(fig, "a", 0, 0, title="Reads to junctions (CACNA2D4, − strand, genomic orientation)", over=ax)
    ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    E = [(18, 36, "exon A"), (55, 59, "21 nt"), (78, 96, "exon B")]
    y0 = 84
    for x0, x1, lab in E:
        exon(ax, x0, x1, y0, 7, C["exon"]); ax.text((x0 + x1) / 2, y0 + 6, lab, ha="center", fontsize=T)
    ax.plot([36, 55], [y0, y0], color="0.4", lw=0.6, zorder=0); ax.plot([59, 78], [y0, y0], color="0.4", lw=0.6, zorder=0)
    ax.text(0, y0, "Gene", ha="left", va="center", fontsize=T)
    ax.text(0, 58, "Split reads\n(gap = intron)", ha="left", va="center", fontsize=T)
    for y, kind in [(70, "skip"), (65, "skip"), (60, "skip"), (52, "incl"), (47, "incl")]:
        segs = [(24, 36), (78, 88)] if kind == "skip" else [(28, 36), (55, 59), (78, 85)]
        col = C["novel"] if kind == "skip" else C["known"]
        for a, b in segs:
            exon(ax, a, b, y, 3, col)
        for (a1, b1), (a2, b2) in zip(segs[:-1], segs[1:]):
            ax.plot([b1, a2], [y, y], color=col, lw=0.5, ls=(0, (1.5, 1.5)))
    arc(ax, 36, 78, 36, 14, C["novel"], up=False); arc(ax, 36, 55, 36, 8, C["known"], up=False); arc(ax, 59, 78, 36, 8, C["known"], up=False)
    ax.text(36, 39, "acceptor", ha="center", fontsize=T); ax.text(78, 39, "donor", ha="center", fontsize=T)
    ax.text(0, 30, "Junction =\nintron start–end", ha="left", va="center", fontsize=T)
    ax.text(57, 12, "J1  chr12:1,797,536–1,799,999 (−)  novel, skips the exon", ha="center", fontsize=T)
    ax.text(57, 4, "J2  1,797,536–1,799,674 · J3  1,799,696–1,799,999  annotated", ha="center", fontsize=T)

    # b: splice-site group and PSI with real counts
    axb = sf.add_axes_mm(fig, 117, 12, 40, 30)
    sf.panel_letter(fig, "b", 98, 0, title="One splice-site group, one PSI", over=axb)
    k1, k2 = ("chr12", "-", 1797535, 1799999), ("chr12", "-", 1797535, 1799674)
    ret = [int(R.loc[[k]].sum(axis=1).iloc[0]) for k in (k1, k2)]
    org = [int(O.loc[[k]].sum(axis=1).iloc[0]) for k in (k1, k2)]
    for i, (vals, lab) in enumerate([(ret, "reads"), (org, "UMIs")]):
        tot = sum(vals); p = vals[0] / tot; y = 2 * i
        axb.barh(y, vals[0] / tot, color=C["novel"], height=0.8, lw=0)
        axb.barh(y, vals[1] / tot, left=vals[0] / tot, color=C["known"], height=0.8, lw=0)
        axb.text(0, y + 0.75, f"PSI(J1) = {vals[0]:,} / ({vals[0]:,} + {vals[1]:,}) {lab} = {p:.2f}", va="top", fontsize=T)
    axb.set_yticks([0, 2]); axb.set_yticklabels(["Adult retina\n(43 libraries)", "Organoids\n(18 libraries)"]); axb.set_ylim(3.3, -0.7)
    axb.set_xlim(0, 1); axb.set_xticks([0, 0.5, 1]); axb.set_xlabel("Share of the acceptor group")
    axb.text(0, 1.04, "Group: junctions sharing acceptor 1,797,536", transform=axb.transAxes, fontsize=T, va="bottom")
    sf.key(axb, {"J1 (novel)": C["novel"], "J2 (annotated)": C["known"]}, markers="s", loc="upper left", anchor=(1.04, 1.0))

    # c: feature x library matrix (real PSI, exact coordinates, annotated groups)
    keys = list(R.index); Oa = O.reindex(R.index).fillna(0)
    tot = R.sum(axis=1).to_numpy() + Oa.sum(axis=1).to_numpy()
    groups = defaultdict(list)
    ann = pickle.load(open(cfg["PREP"].with_name("jx_detect.pkl"), "rb")); annotated = set(ann.index[ann.annot.to_numpy()])
    for i, (c, s, a, b) in enumerate(keys):
        if tot[i] > 0:
            groups[(c, s, "d", a)].append(i); groups[(c, s, "a", b)].append(i)
    feats = []
    for ks in groups.values():
        if len(ks) >= 2 and all(keys[k] in annotated for k in ks):
            major = ks[int(np.argmax(tot[ks]))]
            feats += [(k, ks) for k in ks if k != major]
    study = D["study"]
    rcols = sorted(R.columns, key=lambda c: (study[c], c))
    wk = {"BD174a": 20, "BD180c": 20, "BD201c": 21, "BD67": 26, "BD14": 27, "BD166b": 28, "BD206a": 28, "BD207a": 28,
          "BD208a": 28, "BD70": 28, "BD45_FS_ctrl": 29, "BD46": 29, "BD117c": 31, "BD154": 32, "BD132": 38, "BD176c": 38,
          "BD178b": 38, "BD209c": 38}
    ocols = sorted(Oa.columns, key=lambda c: (wk[c], c))
    X = pd.concat([R[rcols], Oa[ocols]], axis=1).to_numpy()
    num = np.vstack([X[k] for k, ks in feats]); den = np.vstack([X[ks].sum(0) for k, ks in feats])
    PSI = np.where(den >= 20, num / np.maximum(den, 1), np.nan)
    ok = ~np.isnan(PSI).any(1); PSI = PSI[ok]
    sd = PSI.std(1); sel = np.argsort(-sd)[:cfg["N_HEAT"]]
    H = PSI[sel]; order = np.argsort(H[:, len(rcols):].mean(1) - H[:, :len(rcols)].mean(1)); H = H[order]
    axc = sf.add_axes_mm(fig, 9, 72, 84, 46)
    im = axc.imshow(H, aspect="auto", cmap="viridis", vmin=0, vmax=1, interpolation="nearest")
    axc.set_xticks([]); axc.set_yticks([])
    for sp_ in axc.spines.values():
        sp_.set_visible(False)
    bar = sf.add_axes_mm(fig, 9, 68.5, 84, 2.5)
    colv = []
    for c in rcols:
        colv.append(C["retina"])
    for c in ocols:
        colv.append(C["early"] if wk[c] <= 21 else C["intermediate"] if wk[c] <= 32 else C["adult"])
    bar.imshow([[matplotlib.colors.to_rgb(v) for v in colv]], aspect="auto", interpolation="nearest")
    bar.set_axis_off()
    axc.text(len(rcols) / 2, len(H) + 0.3, "43 adult retina libraries", ha="center", va="top", fontsize=T)
    axc.text(len(rcols) + len(ocols) / 2, len(H) + 0.3, "18 organoid libraries", ha="center", va="top", fontsize=T)
    sf.ylabel(axc, f"Features ({cfg['N_HEAT']} most variable of {ok.sum():,})", 0)
    sf.panel_letter(fig, "c", 0, 61, title="Feature × library matrix of PSI", over=[axc])
    cax = sf.add_axes_mm(fig, 95.5, 72, 1.5, 18)
    sf.colorbar(im, cax, label="PSI")
    axc.text(1.0, 0.55, "Row: a non-major junction of a\nsplice-site group (donor or\nacceptor); PSI = its reads /\n"
             "the group's reads.\nFig. 5a keeps 12.5k rows: ≥ 20\nreads at the site in ≥ 70% of\nretina and of organoid libraries,\n"
             "s.d. > 0.01, no missing value\nin the 61 fitted libraries.\nSketch: exact coordinates,\njunctions of the retina table.",
             transform=axc.transAxes, fontsize=T, va="top", ha="left") if False else None
    fig.text(103 / 180, 1 - 72 / 170, "Row: a non-major junction of a\nsplice-site group (donor or\nacceptor); PSI = its reads /\n"
             "the group's reads.\n\nFig. 5a keeps 12.5k rows:\n≥ 20 reads at the site in ≥ 70%\nof retina and of organoid\nlibraries, s.d. > 0.01, no missing\n"
             "value in the 61 fitted libraries.\n\nSketch: exact coordinates,\njunctions of the retina table", fontsize=T, va="top", ha="left")

    # d: PCA
    pcs = pd.read_csv(cfg["PCA"], sep="\t", index_col=0)
    axd = sf.add_axes_mm(fig, 146, 68, 32, 36)
    sf.panel_letter(fig, "d", 141, 61, title="PCA (Fig. 5a)", over=axd)
    for kind, col, mk in [("retina", C["retina"], "o"), ("isoseq", C["isoseq"], "D"), ("fetal", C["fetal"], "^")]:
        q = pcs[pcs.kind == kind]
        axd.scatter(q.annotated_PC1, q.annotated_PC2, s=8, marker=mk, color=col, edgecolor="none" if kind == "retina" else "black", linewidth=0.3)
    for st, col in [("early", C["early"]), ("intermediate", C["intermediate"]), ("adult", C["adult"])]:
        q = pcs[(pcs.kind == "organoid") & (pcs.stage == st)]
        axd.scatter(q.annotated_PC1, q.annotated_PC2, s=8, color=col, edgecolor="black", linewidth=0.3)
    axd.set_xlabel("PC1 (42%)"); axd.set_ylabel("PC2 (12%)"); axd.set_xticks([]); axd.set_yticks([])
    axd.text(0, -0.16, "Rows centred over the\n61 fitted libraries; SVD;\nIso-Seq and fetal projected",
             transform=axd.transAxes, fontsize=T, va="top")

    # e: chain assignment vs spanning reads (KIF21A)
    axe = sf.add_axes_mm(fig, 2, 134, 176, 34); clean(axe); axe.set_xlim(0, 100); axe.set_ylim(0, 100)
    sf.panel_letter(fig, "e", 0, 127, title="Organoid junction counts: chain assignment vs spanning reads (KIF21A)", over=axe)
    yi = 80; sx = lambda v: 6 + 0.5 * v
    for x0, x1 in [(4, 14), (26, 30), (36, 40), (60, 70), (86, 96)]:
        exon(axe, sx(x0), sx(x1), yi, 8, C["exon"])
    axe.plot([sx(14), sx(86)], [yi, yi], color="0.4", lw=0.6, zorder=0)
    axe.text(0, yi, "Chain", ha="left", va="center", fontsize=T)
    arc(axe, sx(14), sx(60), yi + 4, 12, C["intermediate"])
    axe.text(sx(37), yi + 18, "junction credited to every read assigned to the chain", ha="center", fontsize=T)
    for y, (a, b) in [(58, (62, 70)), (52, (64, 70)), (46, (60, 70))]:
        exon(axe, sx(a), sx(b), y, 3, C["intermediate"]); exon(axe, sx(86), sx(92), y, 3, C["intermediate"])
        axe.plot([sx(b), sx(86)], [y, y], color=C["intermediate"], lw=0.5, ls=(0, (1.5, 1.5)))
    axe.text(0, 52, "Truncated\nreads", ha="left", va="center", fontsize=T)
    axe.text(sx(100), 52, "Assigned to the chain,\nbut never reach its junction", ha="left", va="center", fontsize=T)
    axe.text(0, 20, "KIF21A, organoid-dominant vs retina-dominant junction (shared acceptor). Organoid PSI of the retina junction: "
             "0.18 from chain assignment (nova05);\n0.86 from spanning molecules (556 vs 93, pooled organoid reads). Adult retina: 0.95. "
             "The switch disappears once only reads that contain the junction are counted.", fontsize=T, va="center")
    return fig


# --------------------------------------------------------------------------- explainer 2
def explainer_key(cfg):
    C = cfg["C"]
    fig = sf.new_figure(180, 118)
    ax = sf.add_axes_mm(fig, 2, 7, 112, 52); clean(ax); ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    sf.panel_letter(fig, "a", 0, 0, title="Novel isoform IFT88_NNC1: a 9-nt exon creates two novel junctions", over=ax)
    rows = [(84, "IFT88_NNC1\n(novel)", True, C["novel"]), (58, "IFT88_NNC2 (novel,\nsame 9-nt exon)", True, C["novel"]),
            (32, "IFT88-202\n(MANE, annotated)", False, C["known"])]
    sx = lambda v: 22 + 0.75 * v
    for y, lab, micro, col in rows:
        exon(ax, sx(18), sx(36), y, 7, C["exon"]); exon(ax, sx(64), sx(82), y, 7, C["exon"])
        if micro:
            exon(ax, sx(49), sx(51), y, 7, C["novel"])
            ax.plot([sx(36), sx(49)], [y, y], color="0.4", lw=0.6); ax.plot([sx(51), sx(64)], [y, y], color="0.4", lw=0.6)
        else:
            ax.plot([sx(36), sx(64)], [y, y], color="0.4", lw=0.6)
        ax.text(0, y, lab, ha="left", va="center", fontsize=T)
        ax.plot([sx(10), sx(18)], [y, y], color="0.4", lw=0.6, ls=(0, (1, 1.5))); ax.plot([sx(82), sx(90)], [y, y], color="0.4", lw=0.6, ls=(0, (1, 1.5)))
    arc(ax, sx(36), sx(49), 88, 9, C["novel"]); arc(ax, sx(51), sx(64), 88, 9, C["novel"])
    ax.text(sx(42.5), 99, "Ja", ha="center", fontsize=T); ax.text(sx(57.5), 99, "Jb", ha="center", fontsize=T)
    arc(ax, sx(36), sx(64), 28, 14, C["known"], up=False)
    ax.text(sx(50), 8, "P  (annotated skip; shares the donor of Ja\nand the acceptor of Jb)", ha="center", fontsize=T)
    ax.text(sx(50), 70.5, "exon 13 · 9-nt exon · exon 14", ha="center", fontsize=T)

    # b: PSI per novel junction vs P
    axb = sf.add_axes_mm(fig, 128, 9, 48, 30)
    sf.panel_letter(fig, "b", 118, 0, title="Each novel junction vs its partner", over=axb)
    vals = {"Ja": dict(w20=0.170, w26=0.274, w38=0.407, matched=0.512, retina=0.010, q="2.8e-18", rr="6 / 576"),
            "Jb": dict(w20=0.170, w26=0.274, w38=0.407, matched=0.512, retina=0.014, q="1.7e-16", rr="8 / 578")}
    for i, (j, v) in enumerate(vals.items()):
        y = i
        axb.plot([0, 1], [y, y], color="#E3E3E3", lw=2, zorder=0)
        for k, col, mk in [("w20", C["early"], "o"), ("w26", C["intermediate"], "o"), ("w38", C["adult"], "o")]:
            axb.plot(v[k], y, marker=mk, ms=4.5, color=col, mec="black", mew=0.3, ls="")
        axb.plot(v["matched"], y, marker="o", ms=6, mfc="none", mec="black", mew=0.7, ls="")
        axb.plot(v["retina"], y, marker="D", ms=4.5, color=C["retina"], mec="black", mew=0.3, ls="")
    axb.set_yticks([0, 1]); axb.set_yticklabels(["Ja vs P", "Jb vs P"]); axb.set_ylim(1.6, -0.6)
    axb.set_xlim(0, 1); axb.set_xticks([0, 0.5, 1]); axb.set_xlabel("PSI of the novel junction")
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker="o", ls="", ms=4.5, color=c, mec="black", mew=0.3) for c in (C["early"], C["intermediate"], C["adult"])]
    hs += [Line2D([], [], marker="o", ls="", ms=6, mfc="none", mec="black", mew=0.7),
           Line2D([], [], marker="D", ls="", ms=4.5, color=C["retina"], mec="black", mew=0.3)]
    axb.legend(hs, ["w20–21", "w26–32", "w38", "Composition-matched", "Adult retina"], loc="upper left",
               bbox_to_anchor=(-0.25, -0.45), ncols=2, frameon=False, handlelength=1.0, columnspacing=1.0, borderaxespad=0)

    # c: classification rule
    axc = sf.add_axes_mm(fig, 14, 74, 96, 16)
    sf.panel_letter(fig, "c", 0, 66, title="Retina class of a junction (reference = lower of matched and w38 PSI)", over=axc)
    ref = 0.407
    axc.add_patch(Rectangle((0, 0), ref / 4, 1, color=C["novel"], alpha=0.85, lw=0))
    axc.add_patch(Rectangle((ref / 4, 0), ref / 4, 1, color="#BDBDBD", lw=0))
    axc.add_patch(Rectangle((ref / 2, 0), 1 - ref / 2, 1, color=C["retina"], alpha=0.85, lw=0))
    axc.set_xlim(0, 0.6); axc.set_ylim(0, 1); axc.set_yticks([])
    axc.set_xticks([0, ref / 4, ref / 2, ref]); axc.set_xticklabels(["0", "ref / 4", "ref / 2", f"ref = {ref:.2f}"])
    axc.set_xlabel("Adult retina PSI")
    for x_, t_ in [(ref / 8, "organoid-\nbiased*"), (3 * ref / 8, "reduced"), ((ref / 2 + 0.6) / 2, "used in retina")]:
        axc.text(x_, 0.5, t_, ha="center", va="center", fontsize=T, color="white" if "used" in t_ or "biased" in t_ else "black")
    axc.plot([0.010, 0.014], [1.15, 1.15], ls="", marker="D", ms=4, color=C["retina"], mec="black", mew=0.3, clip_on=False)
    axc.text(0.02, 1.15, "Ja 0.010, Jb 0.014", fontsize=T, va="center", clip_on=False)
    axc.text(0, -0.95, "* one-sided binomial test on the retina reads, q < 0.05. Testable: ≥ 20 reads at the site in\n"
             "both datasets and reference ≥ 0.05. Early-organoid only: biased against w20–21 organoids only.",
             transform=axc.transAxes, fontsize=T, ha="left", va="top")

    # d: key junction and counting
    axd = sf.add_axes_mm(fig, 120, 66, 58, 50); clean(axd)
    sf.panel_letter(fig, "d", 118, 66, title=None)
    txt = ("Key junction of an isoform\n"
           "= its most organoid-biased novel junction\n"
           "   (class order: biased > early-only > reduced\n"
           "   > used; ties: higher reference PSI)\n"
           "IFT88_NNC1: Ja (q = 2.8e-18) and Jb (1.7e-16)\n"
           "   are both organoid-biased → key junction Ja\n\n"
           "Counting (Ext. Data Fig. 9b–d)\n"
           "· high/medium-confidence novel isoforms\n"
           "· one key junction each; isoforms sharing it\n"
           "   (IFT88_NNC1, IFT88_NNC2) count once\n"
           "   → 4,338 distinct key junctions\n"
           "· isoforms made only of annotated junctions\n"
           "   have no key junction")
    axd.text(0.02, 0.98, txt, transform=axd.transAxes, fontsize=T, va="top", ha="left", linespacing=1.35)
    return fig


def main(cfg=CONFIG):
    for name, f in [("explainer_pca_features", explainer_pca), ("explainer_key_junction", explainer_key)]:
        fig = f(cfg)
        sf.save(fig, cfg["FIG_DIR"] / name, formats=("pdf", "svg"))


if __name__ == "__main__":
    main()
