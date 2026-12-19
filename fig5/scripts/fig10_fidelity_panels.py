"""
fig10_fidelity_panels.py
========================
Three add-on panels for the isoform-fidelity figure (fig08), in one Illustrator-editable PDF (Type 42 text):

  a  Novel FlightCollapse junctions testable in adult retina (nova04 classes), stacked by use in fetal retina
     (Hoshino 2017, recount3 SRP119766, 13 whole-retina libraries D52-D136; pooled PSI, >= MIN_DEN reads at the site).
  b  Organoid position on annotated-site PC1 by age: fetal retina (by day) and organoids (by week) against the
     adult retina RNA-seq (median, IQR) and Iso-Seq references. Same PCA as fig08 panel a.
  c  Concordance of annotated splice-site usage with adult retina RNA-seq: group-median PSI per site for Iso-Seq
     adult retina (reference for cross-platform agreement), fetal retina, organoids w20-21 and w38.

Uses fig08_isoform_fidelity.py (load, PCA, sample table, style) and nova10_fetal.py outputs (FETAL_DIR).
Outputs (fig08 FIG_DIR): fig_fidelity_panels.pdf, fidelity_concordance.tsv, fidelity_site_psi.tsv.gz,
fidelity_pc1_by_age.tsv, fidelity_novel_support.tsv
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("FIG_NUCLEI", "")
os.environ.setdefault("FIG_FETAL", "1")
import fig08_isoform_fidelity as f8     # noqa: E402

# ============================== CONFIG ======================================
CONFIG = dict(f8.CONFIG)
CONFIG.update({
    "FETAL_DIR": Path(os.environ.get("FETAL_DIR", f8.CONFIG["RES_DIR"] / "fetal")),
    "CLASSES": ["retina_supported", "partly_supported", "reduced", "organoid_biased", "early_only"],
    "CLASS_LABELS": {"retina_supported": "Retina-\nsupported", "partly_supported": "Partly\nsupported",
                     "reduced": "Reduced", "organoid_biased": "Organoid-\nbiased", "early_only": "Early\nonly"},
    "FETAL_BINS": [(0.1, "used (PSI ≥ 0.1)", "#5B6E1E"), (0.02, "low (0.02–0.1)", "#C9D59C"),
                   (-1, "absent (≤ 0.02)", "#E08A2E")],
    "NO_COV_COLOR": "#DDDDDD",
    "MIN_LIBS": 2,                 # libraries with a PSI value needed for a group median at a site
    "CONCORD_TOL": 0.1,            # |delta PSI| counted as concordant
    "PAIRS": [("isoseq", "Adult retina, Iso-Seq"), ("fetal", "Fetal retina D52–136"),
              ("early", "Organoid w20–21"), ("adult", "Organoid w38")],
    "EXTRA_PAIRS": [("intermediate", "Organoid w26–32")],   # computed and written, not drawn
    "FIGSIZE": (7.2, 5.3),
})
# ============================================================================

import numpy as np                      # noqa: E402
import pandas as pd                     # noqa: E402
from scipy.stats import spearmanr, pearsonr   # noqa: E402
import matplotlib                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt         # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm   # noqa: E402


def group_cols(S, D):
    k = S.reindex(D["cols"])
    g = {"retina": k.kind == "retina", "isoseq": k.kind == "isoseq", "fetal": k.kind == "fetal"}
    for st in ["early", "intermediate", "adult"]:
        g[st] = (k.kind == "organoid") & (k.stage == st)
    return {n: np.flatnonzero(m.to_numpy()) for n, m in g.items()}


def site_medians(cfg, D, S, feat):
    X = D["PSI"][feat]
    out = {}
    for n, idx in group_cols(S, D).items():
        Y = X[:, idx]; ok = (~np.isnan(Y)).sum(1) >= min(cfg["MIN_LIBS"], len(idx))
        with np.errstate(all="ignore"):
            m = np.nanmedian(Y, 1)
        out[n] = np.where(ok, m, np.nan)
    return pd.DataFrame(out)


def concordance(cfg, M):
    rows = []
    for g, lab in cfg["PAIRS"] + cfg["EXTRA_PAIRS"]:
        q = M[["retina", g]].dropna(); d = (q[g] - q.retina).abs()
        rows.append(dict(group=g, label=lab, sites=len(q), pearson_r=pearsonr(q[g], q.retina)[0],
                         concordant=float((d <= cfg["CONCORD_TOL"]).mean()), median_abs_dpsi=float(d.median())))
    return pd.DataFrame(rows)


def novel_support(cfg):
    K = pd.read_csv(cfg["FETAL_DIR"] / "novel_key_junctions_fetal_psi.tsv.gz", sep="\t")
    K = K[K.retina_chain_class.isin(cfg["CLASSES"])]
    f = K.fetal_all_psi
    K["fetal_bin"] = np.select([f.isna(), f >= cfg["FETAL_BINS"][0][0], f > cfg["FETAL_BINS"][1][0]],
                               ["not covered", cfg["FETAL_BINS"][0][1], cfg["FETAL_BINS"][1][1]], cfg["FETAL_BINS"][2][1])
    T = K.groupby(["retina_chain_class", "fetal_bin"]).size().unstack(fill_value=0).reindex(cfg["CLASSES"])
    return T, len(K)


def main(cfg=CONFIG):
    out = cfg["FIG_DIR"]; out.mkdir(parents=True, exist_ok=True)
    f8.style(cfg)
    D = f8.load(cfg); S = f8.sample_table(cfg, D)
    feat = D["keep"] & ~D["nov"]
    PA, ve, nA = f8.pca(D, feat)
    P = PA.join(S)
    P.round(4).to_csv(out / "fidelity_pc1_by_age.tsv", sep="\t")
    M = site_medians(cfg, D, S, feat)
    M.round(4).to_csv(out / "fidelity_site_psi.tsv.gz", sep="\t", index=False)
    CC = concordance(cfg, M); CC.round(4).to_csv(out / "fidelity_concordance.tsv", sep="\t", index=False)
    T, nT = novel_support(cfg); T.to_csv(out / "fidelity_novel_support.tsv", sep="\t")
    o = P[P.kind == "organoid"]; rho, p = spearmanr(o.week, o.PC1)
    stats = dict(n_testable=nT, rho_pc1_week=rho, p_pc1_week=p, pc1_var=ve[0], n_sites=nA)
    fig = draw(cfg, P, M, CC, T, nT, stats)
    fig.savefig(out / "fig_fidelity_panels.pdf")
    return fig, P, M, CC, T, stats


def draw(cfg, P, M, CC, T, nT, st):
    C = cfg["COLORS"]; fs = cfg["SIZES"]; W, H = cfg["FIGSIZE"]
    fig = plt.figure(figsize=cfg["FIGSIZE"])
    ax_in = lambda x, top, w, h: fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H])   # noqa: E731
    txt = lambda x, top, t, **k: fig.text(x / W, 1 - top / H, t, **k)                      # noqa: E731
    letter = lambda x, top, s: txt(x, top, s, fontweight="bold", fontsize=fs[0] + 1, va="top")  # noqa: E731

    # ---- a: novel junction support
    ax = ax_in(0.55, 0.42, 2.3, 1.75)
    x = np.arange(len(T)); bottom = np.zeros(len(T))
    for col, lab_, colr in [(b[1], b[1], b[2]) for b in cfg["FETAL_BINS"]] + [("not covered", "not covered", cfg["NO_COV_COLOR"])]:
        v = T[col].to_numpy() if col in T else np.zeros(len(T))
        ax.bar(x, v, bottom=bottom, width=0.62, color=colr, lw=0, label=lab_); bottom += v
    for i, n in enumerate(bottom):
        ax.text(i, n + 40, f"{n / nT * 100:.0f}%", ha="center", va="bottom", fontsize=fs[2])
    ax.set_xticks(x); ax.set_xticklabels([cfg["CLASS_LABELS"][c] for c in T.index], fontsize=fs[2])
    ax.set_ylabel("Novel junctions"); ax.set_xlim(-0.5, len(T) - 0.5); ax.set_ylim(0, bottom.max() * 1.12)
    ax.tick_params(axis="x", length=0)
    ax.legend(title="Fetal retina", loc="upper right", bbox_to_anchor=(1.02, 1.0), handlelength=0.9,
              handletextpad=0.4, labelspacing=0.25, title_fontsize=fs[1], alignment="left")
    letter(0.0, 0.0, "a")
    txt(0.18, 0.0, f"Novel junctions testable in adult retina (n = {nT:,})", va="top", fontsize=fs[0])
    txt(0.55, 2.62, "Usage in adult retina relative to organoids", va="top", fontsize=fs[2], color="0.35")

    # ---- b: PC1 by age
    top_b = 0.42; h_b = 1.75
    axF = ax_in(3.75, top_b, 0.75, h_b); axO = ax_in(4.62, top_b, 1.75, h_b)
    r = P[P.kind == "retina"].PC1; q1, md, q3 = np.percentile(r, [25, 50, 75]); iso = P[P.kind == "isoseq"].PC1.median()
    for a_ in (axF, axO):
        a_.axhspan(q1, q3, color=C["retina"], alpha=0.15, lw=0); a_.axhline(md, color=C["retina"], lw=1)
        a_.axhline(iso, color=C["isoseq"], lw=1, ls=(0, (3, 2)))
    fq = P[P.kind == "fetal"]; fcm = LinearSegmentedColormap.from_list("fetal", cfg["FETAL_CMAP"])
    axF.scatter(fq.week * 7, fq.PC1, marker="^", s=16, c=fcm((fq.week.to_numpy() - 7) / 13), ec="0.3", lw=0.3, zorder=3)
    axF.set_xlim(40, 148); axF.set_xticks([60, 100, 140]); axF.set_xlabel("Fetal, day")
    rng = np.random.default_rng(1)
    for stg in ["early", "intermediate", "adult"]:
        q = P[(P.kind == "organoid") & (P.stage == stg)]
        axO.scatter(q.week + rng.uniform(-0.35, 0.35, len(q)), q.PC1, s=14, c=C[stg], ec="0.3", lw=0.3, zorder=3)
    axO.set_xlim(18.5, 39.5); axO.set_xticks([20, 26, 32, 38]); axO.set_xlabel("Organoid, week")
    ylo = min(P.PC1.min(), q1) - 1; yhi = max(P.PC1.max(), q3) + 1
    for a_ in (axF, axO):
        a_.set_ylim(ylo, yhi)
    axO.set_yticklabels([]); axO.spines["left"].set_visible(False); axO.tick_params(axis="y", length=0)
    axF.set_ylabel(f"Annotated-site PC1 ({st['pc1_var'] * 100:.0f}%)")
    axO.text(39.5, md, " adult retina\n RNA-seq", color=C["retina"], fontsize=fs[2], va="center", ha="left", clip_on=False)
    axO.text(39.5, iso, " Iso-Seq", color=C["isoseq"], fontsize=fs[2], va="center", ha="left", clip_on=False)
    rho, p = st["rho_pc1_week"], st["p_pc1_week"]
    axO.text(0.02, 0.5, f"organoids: Spearman ρ = {rho:.2f}, p = {p:.2g}", transform=axO.transAxes, fontsize=fs[2],
             color="0.3", va="center")
    letter(3.25, 0.0, "b")
    txt(3.43, 0.0, "Organoid position on PC1 by age (as in Fig. 5a)", va="top", fontsize=fs[0])

    # ---- c: concordance hexbins
    top_c = 3.4; s_ = 1.3; gap = 0.3; x0 = 0.55
    letter(0.0, top_c - 0.62, "c")
    txt(0.18, top_c - 0.62, "Annotated splice-site usage compared with adult retina RNA-seq (group medians)", va="top",
        fontsize=fs[0])
    cmap = LinearSegmentedColormap.from_list("g", ["#F2F2F2", "#202020"])
    for i, (g, lab) in enumerate(cfg["PAIRS"]):
        a_ = ax_in(x0 + i * (s_ + gap), top_c + 0.08, s_, s_)
        q = M[["retina", g]].dropna()
        hb = a_.hexbin(q.retina, q[g], gridsize=28, extent=(0, 1, 0, 1), cmap=cmap, norm=LogNorm(1, 3000), mincnt=1,
                       linewidths=0)
        a_.plot([0, 1], [0, 1], color="#C51B7D", lw=0.6)
        t_ = cfg["CONCORD_TOL"]
        for d in (-t_, t_):
            a_.plot([max(0, -d), min(1, 1 - d)], [max(0, d), min(1, 1 + d)], color="#C51B7D", lw=0.5, ls=(0, (2, 2)))
        a_.set_xlim(0, 1); a_.set_ylim(0, 1); a_.set_aspect("equal")
        a_.set_xticks([0, 0.5, 1]); a_.set_yticks([0, 0.5, 1])
        a_.set_xlabel("Adult retina, RNA-seq")
        r = CC.set_index("group").loc[g]
        a_.set_title(f"{lab}\nr = {r.pearson_r:.2f}, {r.concordant * 100:.0f}% within ±{t_:g}\nn = {int(r.sites):,}",
                     fontsize=fs[2], pad=3)
        a_.set_ylabel("PSI" if i == 0 else "")
        if i:
            a_.set_yticklabels([])
    cax = ax_in(x0 + 4 * (s_ + gap) - gap + 0.08, top_c + 0.08 + 0.35, 0.07, s_ - 0.7)
    cb = fig.colorbar(hb, cax=cax); cb.set_label("Sites", fontsize=fs[2]); cb.ax.tick_params(labelsize=fs[2], width=0.5)
    cb.outline.set_linewidth(0.5)
    return fig


if __name__ == "__main__":
    main()
