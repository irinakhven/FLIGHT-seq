"""
nova09_nuclei.py
================
Step 9 (all19 organoid vs adult retina): adult retinal NUCLEI long-read data as a third, single-cell-platform retina
reference for splice junctions.

  BD186a  FLIGHT-seq on adult retina nuclei (D29) ┐ flightcollapse_063 junction tables (n_mols = UMI-deduplicated
  1419    10x on adult retina nuclei (D29, LR)     ┘ molecules per junction; all junctions, kept or not)
Full-length isoforms are not recoverable from nuclei (long unspliced pre-mRNA), but spliced junctions are, so only
junction-level quantities are used here.

  1. Splice-site PSI features exactly as in splicing_correlation_maps.py, with the nuclei added as extra reference
     columns (coverage threshold as for Iso-Seq): Spearman of nuclei vs short-read retina, Iso-Seq retina and organoids;
     nuclei projected onto the PSI PCA (fitted on short-read retina + organoids, as in fig08).
  2. nova04 novel key junctions: nuclei PSI (reads of the junction / reads of all nuclei junctions sharing its donor or
     acceptor) by nova04 retina class, next to Iso-Seq (nova08).
  3. fig08 events: nuclei PSI.

Outputs (RES_DIR/nuclei): nuclei_spearman_summary.tsv, nuclei_pca_scores.tsv, novel_key_junctions_nuclei_psi.tsv.gz,
novel_class_vs_nuclei.tsv, event_psi_nuclei.tsv, fig_nuclei_junctions.pdf,
survival_novel_junctions.tsv.gz, survival_known_switches.tsv, survival_summary.tsv (do both nuclei side with retina?),
spearman_psi_{annotated,novel}_with_nuclei.tsv, fig_splicing_heatmaps_with_nuclei.pdf
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import splicing_correlation_maps as sc   # noqa: E402
import nova05_known_isoforms as nv       # noqa: E402

NUC_ROOT = Path(os.environ.get("NUC_ROOT", f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_BD69_BD182c_BD186a_1419_20261116/samples"))
# ============================== CONFIG ======================================
CONFIG = dict(sc.CONFIG)
CONFIG.update({
    "NUCLEI": {"BD186a": "Nuclei, FLIGHT-seq", "1419": "Nuclei, 10x"},
    "NUC_JUNCTIONS": lambda s: NUC_ROOT / s / "flightcollapse_063" / f"{s}.junctions.tsv.gz",
    "NUC_COUNT": "n_mols",                  # UMI-deduplicated molecules
    "NUC_DIR": Path(os.environ.get("NUC_DIR", sc.CONFIG["RES_DIR"] / "nuclei")),
    "R4_DIR": Path(os.environ.get("R4_DIR", sc.CONFIG["RES_DIR"].parent / "results")),
    "R8_DIR": Path(os.environ.get("R8_DIR", sc.CONFIG["RES_DIR"].parent / "results_highlights")),
    "FIG08_EVENTS": Path(os.environ.get("FIG08_EVENTS", sc.CONFIG["RES_DIR"] / "figure_isoform_fidelity" / "event_partners.tsv")),
    "FIG08_PSI": Path(os.environ.get("FIG08_PSI", sc.CONFIG["RES_DIR"] / "figure_isoform_fidelity" / "event_psi_by_library.tsv")),
    "MIN_DEN": 10, "PSI_PRESENT": 0.1,
    "CLASSES": ["retina_supported", "partly_supported", "reduced", "organoid_biased", "early_only"],
    "COLORS": {"early": "#F6C28B", "intermediate": "#E08A2E", "adult": "#9C4F12", "retina": "#1B8A7A",
               "isoseq": "#6A51A3", "BD186a": "#D6604D", "1419": "#4393C3"},
    "FORMATS": ["pdf"], "SIZES": (8, 7, 6.5),
})
# ============================================================================

import re                               # noqa: E402
import numpy as np                      # noqa: E402
import pandas as pd                     # noqa: E402
import matplotlib                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt         # noqa: E402


class _RecClusters(nv.Clusters):
    """records the cluster object that sc.junction_counts builds, so that nuclei junctions map to the same clusters"""
    last = None

    def __init__(self, *a, **k):
        super().__init__(*a, **k); _RecClusters.last = self


def load_nuclei(cfg):
    out = {}
    for s in cfg["NUCLEI"]:
        J = pd.read_csv(cfg["NUC_JUNCTIONS"](s), sep="\t", usecols=["contig", "strand", "donor", "acceptor", cfg["NUC_COUNT"]])
        J = J[J.strand.isin(["+", "-"])]
        out[s] = pd.DataFrame({"chrom": J.contig, "strand": J.strand, "a": J.donor + 1, "b": J.acceptor,   # 1-based intron
                               "n": J[cfg["NUC_COUNT"]].astype(float)})
    return out


def site_psi(J, keys):
    """PSI of each (chrom, strand, a, b): reads of the junction / reads of all junctions sharing its first or last base"""
    don = J.groupby(["chrom", "strand", "a"]).n.sum(); acc = J.groupby(["chrom", "strand", "b"]).n.sum()
    ex = J.set_index(["chrom", "strand", "a", "b"]).n.groupby(level=[0, 1, 2, 3]).sum()
    rows = []
    for c, s, a, b in keys:
        n = ex.get((c, s, a, b), 0.0); d = don.get((c, s, a), 0.0) + acc.get((c, s, b), 0.0) - n
        rows.append((n, d))
    return np.array(rows)


def jparse(s):
    m = re.match(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)", str(s))
    return (m.group(1), m.group(4), int(m.group(2)), int(m.group(3))) if m else None


def pca(PSI, cols, feat, fit, proj, n=3):
    ci = {c: i for i, c in enumerate(cols)}
    X = PSI[feat][:, [ci[c] for c in fit]]
    ok = ~np.isnan(X).any(1); X = X[ok]; mu = X.mean(1, keepdims=True); Xc = (X - mu).T
    _, S, Vt = np.linalg.svd(Xc, full_matrices=False); ve = S ** 2 / (S ** 2).sum()
    Y = PSI[feat][:, [ci[c] for c in proj]][ok]; Y = np.where(np.isnan(Y), mu, Y)
    return pd.DataFrame(np.vstack([Xc @ Vt[:n].T, (Y - mu).T @ Vt[:n].T]), index=fit + proj,
                        columns=[f"PC{i + 1}" for i in range(n)]), ve[:n]


def main(cfg=CONFIG):
    out = cfg["NUC_DIR"]; out.mkdir(parents=True, exist_ok=True)
    orig = sc.nv.Clusters; sc.nv.Clusters = _RecClusters
    try:
        JR, JL, JO, JOM, ann, rep, libs = sc.junction_counts(cfg)
    finally:
        sc.nv.Clusters = orig
    CL = _RecClusters.last
    NUC = load_nuclei(cfg)
    JN = {}
    for s, J in NUC.items():
        v = np.zeros(CL.n)
        for c, st, a, b, n in J.itertuples(index=False):
            k = CL.lookup(c, st, a, b)
            if k is not None:
                v[k] += n
        JN[s] = v
    JN = pd.DataFrame(JN)
    PSI, PSIM, nov, keep, cols = sc.psi_features(cfg, JR, pd.concat([JL, JN], axis=1), JO, JOM, ann, rep)
    ret, lr, org, nuc = list(JR.columns), list(JL.columns), list(JO.columns), list(JN.columns)
    # 1. correlations
    rows = []
    for fs, f in [("annotated", keep & ~nov), ("novel", keep & nov)]:
        R = pd.DataFrame(PSI[f], columns=cols).corr(method="spearman", min_periods=cfg["MIN_PAIRS"])
        for s in nuc + lr:
            rows.append(dict(features=fs, sample=s, vs_retina_shortread=np.nanmedian(R.loc[s, ret]),
                             vs_retina_isoseq=np.nanmedian(R.loc[s, [x for x in lr if x != s]]),
                             vs_nuclei=np.nanmedian(R.loc[s, [x for x in nuc if x != s]]),
                             vs_organoids=np.nanmedian(R.loc[s, org]),
                             n_features=int(np.isfinite(PSI[f][:, cols.index(s)]).sum())))
        rows.append(dict(features=fs, sample="organoids (median)", vs_retina_shortread=np.nanmedian(R.loc[org, ret]),
                         vs_retina_isoseq=np.nanmedian(R.loc[org, lr]), vs_nuclei=np.nanmedian(R.loc[org, nuc]),
                         vs_organoids=np.nanmedian(R.loc[org, org].to_numpy()[~np.eye(len(org), dtype=bool)])))
    SUM = pd.DataFrame(rows); SUM.round(4).to_csv(out / "nuclei_spearman_summary.tsv", sep="\t", index=False)
    PA, veA = pca(PSI, cols, keep & ~nov, ret + org, lr + nuc); PN, veN = pca(PSI, cols, keep & nov, ret + org, lr + nuc)
    pd.concat([PA.add_prefix("annotated_"), PN.add_prefix("novel_")], axis=1).round(4).to_csv(out / "nuclei_pca_scores.tsv", sep="\t")
    # 2. novel key junctions
    CS = pd.read_csv(cfg["R4_DIR"] / "retina_chain_status.tsv.gz", sep="\t", low_memory=False)
    K = CS[CS.key_junction.notna() & CS.confidence.isin(["high", "medium"])].drop_duplicates("key_junction")
    keys = [jparse(x) for x in K.key_junction]
    T = K[["associated_gene", "key_junction", "retina_chain_class", "psi_org_early", "psi_org_adult", "psi_ret"]].copy()
    for s, J in NUC.items():
        nd = site_psi(J, keys); T[f"{s}_reads"] = nd[:, 0]; T[f"{s}_den"] = nd[:, 1]
        T[f"{s}_psi"] = np.where(nd[:, 1] >= cfg["MIN_DEN"], nd[:, 0] / np.maximum(nd[:, 1], 1e-9), np.nan)
    LRk = pd.read_csv(cfg["R8_DIR"] / "novel_chains_isoseq_check.tsv.gz", sep="\t")
    LRk = LRk.merge(CS[["chain_id", "key_junction"]], on="chain_id").drop_duplicates("key_junction")
    T = T.merge(LRk[["key_junction", "isoseq_key_psi", "isoseq_key_denominator"]], on="key_junction", how="left")
    T["isoseq_psi"] = np.where(T.isoseq_key_denominator >= cfg["MIN_DEN"], T.isoseq_key_psi, np.nan)
    T.to_csv(out / "novel_key_junctions_nuclei_psi.tsv.gz", sep="\t", index=False)
    tab = []
    for cl in cfg["CLASSES"]:
        q = T[T.retina_chain_class == cl]
        r = {"class": cl, "junctions": len(q)}
        for s in list(NUC) + ["isoseq"]:
            v = q[f"{s}_psi"].dropna(); r[f"{s}_covered"] = len(v); r[f"{s}_present"] = float((v > cfg["PSI_PRESENT"]).mean()) if len(v) else np.nan
        tab.append(r)
    TAB = pd.DataFrame(tab); TAB.round(3).to_csv(out / "novel_class_vs_nuclei.tsv", sep="\t", index=False)
    # agreement of nuclei with short-read retina on organoid-biased calls
    ob = T[T.retina_chain_class == "organoid_biased"]
    both = ob.dropna(subset=["BD186a_psi", "1419_psi"])
    # 3. fig08 events
    EVR = []
    if cfg["FIG08_EVENTS"].exists():
        EP = pd.read_csv(cfg["FIG08_EVENTS"], sep="\t")
        ek = [jparse(x) for x in EP.junction]
        for s, J in NUC.items():
            # events use 6-nt tolerance like the figure: sum junctions within SHIFT_NT of the event and of its shared sites
            for g, k in zip(EP.gene, ek):
                c, st, a, b = k; sh = cfg["SHIFT_NT"]
                m = (J.chrom == c) & (J.strand == st)
                ex = m & ((J.a - a).abs() <= sh) & ((J.b - b).abs() <= sh)
                site = m & (((J.a - a).abs() <= sh) | ((J.b - b).abs() <= sh))
                n, d = J.n[ex].sum(), J.n[site].sum()
                EVR.append(dict(gene=g, sample=s, reads=n, denominator=d, psi=n / d if d >= cfg["MIN_DEN"] else np.nan))
    EVR = pd.DataFrame(EVR); EVR.round(4).to_csv(out / "event_psi_nuclei.tsv", sep="\t", index=False)
    fig = draw(cfg, PA, veA, PN, veN, ret, lr, org, nuc, libs, TAB, EVR)
    stats = dict(features_annotated=int((keep & ~nov).sum()), features_novel=int((keep & nov).sum()),
                 organoid_biased_covered_both_nuclei=len(both),
                 organoid_biased_absent_both_nuclei=int(((both.BD186a_psi <= cfg["PSI_PRESENT"]) & (both["1419_psi"] <= cfg["PSI_PRESENT"])).sum()))
    pd.Series(stats).to_json(out / "nuclei_summary.json", indent=1)
    return SUM, TAB, T, EVR, PA, PN, stats, fig


def draw(cfg, PA, veA, PN, veN, ret, lr, org, nuc, libs, TAB, EVR):
    b, m, s_ = cfg["SIZES"]; K = cfg["COLORS"]
    plt.rcParams.update({"font.size": b, "axes.titlesize": b, "axes.labelsize": b, "legend.fontsize": m,
                         "xtick.labelsize": s_, "ytick.labelsize": s_, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.6, "legend.frameon": False, "axes.titlelocation": "left",
                         "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42})
    smp = pd.read_csv(cfg["SAMPLES_TSV"], sep="\t").set_index("sample")
    W, H = 7.2, 5.4
    fig = plt.figure(figsize=(W, H))
    ax_in = lambda x, top, w, h: fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H])   # noqa: E731
    letter = lambda x, top, t: fig.text(x / W, 1 - top / H, t, fontweight="bold", fontsize=b + 1, va="top")  # noqa: E731
    stmap = {"Farkas 2013": "o", "Li 2014": "s", "Schumacker 2020": "^"}
    proj = dict(zip(libs.external_id, libs.project)); stn = {"SRP015336": "Farkas 2013", "SRP098761": "Li 2014", "SRP222833": "Schumacker 2020"}
    for i, (P, ve, title) in enumerate([(PA, veA, "Annotated splice sites"), (PN, veN, "Novel splice sites")]):
        ax = ax_in(0.42 + i * 2.35, 0.2, 1.95, 1.75)
        for st, mk in stmap.items():
            q = P.loc[[r for r in ret if stn[proj[r]] == st]]
            ax.scatter(q.PC1, q.PC2, s=10, marker=mk, fc="none", ec=K["retina"], lw=0.6, label=f"Retina, {st}")
        q = P.loc[lr]; ax.scatter(q.PC1, q.PC2, s=20, marker="D", c=K["isoseq"], lw=0, label="Retina, Iso-Seq (projected)")
        for stg, lab in [("early", "w20–21"), ("intermediate", "w26–32"), ("adult", "w38")]:
            q = P.loc[[o for o in org if smp.loc[o, "stage"] == stg]]
            ax.scatter(q.PC1, q.PC2, s=12, c=K[stg], ec="0.3", lw=0.3, label=f"Organoid {lab}")
        for s in nuc:
            ax.scatter(P.loc[s, "PC1"], P.loc[s, "PC2"], s=40, marker="*", c=K[s], ec="0.2", lw=0.4, zorder=5,
                       label=f"{cfg['NUCLEI'][s]} (projected)")
        ax.set_xticks([]); ax.set_yticks([]); ax.margins(0.08)
        ax.set_xlabel(f"PC1 ({ve[0] * 100:.0f}%)"); ax.set_ylabel(f"PC2 ({ve[1] * 100:.0f}%)"); ax.set_title(title)
        letter(0.0 + i * 2.35, 0.0, "ab"[i])
        if i == 0:
            h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(5.15 / W, 1 - 0.2 / H), handletextpad=0.2, labelspacing=0.35, borderaxespad=0)
    # c: novel classes, fraction used in each retina dataset
    axc = ax_in(0.6, 2.75, 3.0, 2.0)
    labs = {"retina_supported": "retina-supported", "partly_supported": "partly supported", "reduced": "reduced",
            "organoid_biased": "organoid-biased", "early_only": "early-only"}
    x = np.arange(len(TAB)); w = 0.26
    for j, (s, col, lab) in enumerate([("isoseq", K["isoseq"], "Retina Iso-Seq"), ("BD186a", K["BD186a"], cfg["NUCLEI"]["BD186a"]),
                                       ("1419", K["1419"], cfg["NUCLEI"]["1419"])]):
        axc.bar(x + (j - 1) * w, TAB[f"{s}_present"] * 100, width=w, color=col, label=lab)
    axc.set_xticks(x); axc.set_xticklabels([labs[c] for c in TAB["class"]], rotation=30, ha="right")
    axc.set_ylabel("Junctions used in retina (PSI > 0.1), %")
    axc.set_xlabel("Novel junction class (short-read retina, nova04)")
    axc.set_title("Long-read retina data confirm the short-read classes")
    axc.legend(loc="upper right", handletextpad=0.3)
    letter(0.0, 2.55, "c")
    # d: fig08 events in nuclei vs other references
    axd = ax_in(4.55, 2.75, 2.55, 2.0)
    if len(EVR) and cfg["FIG08_PSI"].exists():
        E8 = pd.read_csv(cfg["FIG08_PSI"], sep="\t")
        genes = list(dict.fromkeys(E8.gene))
        grp = {"organoid": ("Organoids", K["intermediate"], "o"), "retina": ("Retina RNA-seq", K["retina"], "o"),
               "isoseq": ("Retina Iso-Seq", K["isoseq"], "D")}
        for j, gname in enumerate(genes):
            for kk, (lab, col, mk) in grp.items():
                v = E8[(E8.gene == gname) & (E8.kind == kk)].psi.median()
                axd.scatter(v, j, s=18, marker=mk, c=col, lw=0, label=lab if j == 0 else None, zorder=3)
            for s in nuc:
                v = EVR[(EVR.gene == gname) & (EVR["sample"] == s)].psi
                if len(v) and np.isfinite(v.iloc[0]):
                    axd.scatter(v.iloc[0], j, s=40, marker="*", c=K[s], ec="0.2", lw=0.4, zorder=4,
                                label=cfg["NUCLEI"][s] if j == 0 else None)
        axd.set_yticks(range(len(genes))); axd.set_yticklabels(genes, fontstyle="italic"); axd.set_ylim(len(genes) - 0.5, -0.5)
        axd.set_xlim(-0.04, 1.04); axd.set_xlabel("Event junction PSI (median)")
        axd.set_title("Figure events in retinal nuclei")
        axd.legend(loc="upper center", bbox_to_anchor=(0.45, -0.28), ncol=2, handletextpad=0.2, columnspacing=0.8, borderaxespad=0)
    letter(4.0, 2.55, "d")
    for fmt in cfg["FORMATS"]:
        fig.savefig(cfg["NUC_DIR"] / f"fig_nuclei_junctions.{fmt}")
    return fig



# ============================================================================
# survival of organoid-enriched hits in the nuclei, and a PSI correlation heatmap with the nuclei
# ============================================================================
SURV = {
    "PSI_MIN_DEN": 10,       # molecules at the splice-site group to judge a nuclei sample
    "SHIFT_NT": 6,
}


def _retlike(x, o, r):
    """1 if the nuclei value is closer to adult retina than to organoids, 0 if closer to organoids, NaN if not covered"""
    return np.where(np.isnan(x), np.nan, (np.abs(x - r) < np.abs(x - o)).astype(float))


def _verdict(df, cols):
    r = df[cols]; n_cov = r.notna().sum(axis=1); n_ret = r.sum(axis=1)
    return np.select([n_cov == 0, n_ret == n_cov, n_ret == 0], ["no_nuclei_coverage", "survives", "fails"], "mixed")


def survival(cfg=CONFIG):
    """novel organoid-biased / early-only key junctions and annotated-isoform switches: do both nuclei libraries side
    with adult retina (survives) or with organoids (fails)?"""
    out = cfg["NUC_DIR"]; NUC = load_nuclei(cfg); nucs = list(cfg["NUCLEI"])
    idx = {s: {k: g[["a", "b", "n"]].to_numpy() for k, g in J.groupby(["chrom", "strand"])} for s, J in NUC.items()}

    def tol(s, j):
        k = jparse(j)
        if k is None:
            return np.nan, np.nan
        c, st, a, b = k; A = idx[s].get((c, st))
        if A is None:
            return 0.0, 0.0
        da = np.abs(A[:, 0] - a) <= SURV["SHIFT_NT"]; db = np.abs(A[:, 1] - b) <= SURV["SHIFT_NT"]
        return A[da & db, 2].sum(), A[da | db, 2].sum()
    # novel
    T = pd.read_csv(out / "novel_key_junctions_nuclei_psi.tsv.gz", sep="\t")
    N = T[T.retina_chain_class.isin(["organoid_biased", "early_only"])].copy()
    org = N.psi_org_adult.fillna(N.psi_org_early).to_numpy()
    for s in nucs + ["isoseq"]:
        N[f"{s}_retlike"] = _retlike(N[f"{s}_psi"].to_numpy(), org, N.psi_ret.to_numpy())
    N["verdict_nuclei"] = _verdict(N, [f"{s}_retlike" for s in nucs])
    N["isoseq_verdict"] = np.select([N.isoseq_retlike.isna(), N.isoseq_retlike == 1], ["no_coverage", "retina-like"], "organoid-like")
    N.to_csv(out / "survival_novel_junctions.tsv.gz", sep="\t", index=False)
    # annotated-isoform switches (junction specific to the retina-dominant isoform)
    SW = pd.read_csv(cfg["RES_DIR"] / "known_isoform_switches.tsv", sep="\t")
    S = SW[SW.identifiable_and_covered & SW.ret_top_junction.notna()].copy()
    for s in nucs:
        v = np.array([tol(s, j) for j in S.ret_top_junction])
        S[f"{s}_den"] = v[:, 1]
        S[f"{s}_psi"] = np.where(v[:, 1] >= SURV["PSI_MIN_DEN"], v[:, 0] / np.maximum(v[:, 1], 1e-9), np.nan)
        S[f"{s}_retlike"] = _retlike(S[f"{s}_psi"].to_numpy(), S.pair_psi_org.to_numpy(), S.pair_psi_ret.to_numpy())
    S["verdict_nuclei"] = _verdict(S, [f"{s}_retlike" for s in nucs])
    S.to_csv(out / "survival_known_switches.tsv", sep="\t", index=False)
    summ = pd.concat([N.groupby(["retina_chain_class", "verdict_nuclei"]).size().rename("n").reset_index().assign(set="novel"),
                      S.groupby(["category", "longread_verdict", "verdict_nuclei"]).size().rename("n").reset_index().assign(set="known_switch")])
    summ.to_csv(out / "survival_summary.tsv", sep="\t", index=False)
    return N, S, summ


def heatmap(cfg=CONFIG):
    """Spearman of splice-site PSI between all libraries incl. nuclei (annotated, novel)"""
    orig = sc.nv.Clusters; sc.nv.Clusters = _RecClusters
    try:
        JR, JL, JO, JOM, ann, rep, libs = sc.junction_counts(cfg)
    finally:
        sc.nv.Clusters = orig
    CL = _RecClusters.last; NUC = load_nuclei(cfg); JN = {}
    for s, J in NUC.items():
        v = np.zeros(CL.n)
        for c, st, a, b, n in J.itertuples(index=False):
            k = CL.lookup(c, st, a, b)
            if k is not None:
                v[k] += n
        JN[s] = v
    JN = pd.DataFrame(JN)
    PSI, PSIM, nov, keep, cols = sc.psi_features(cfg, JR, pd.concat([JL, JN], axis=1), JO, JOM, ann, rep)
    smp = pd.read_csv(cfg["SAMPLES_TSV"], sep="\t").set_index("sample")
    proj = dict(zip(libs.external_id, libs.project)); stn = {"SRP015336": "Farkas 2013", "SRP098761": "Li 2014", "SRP222833": "Schumacker 2020"}
    ret = sorted(JR.columns, key=lambda s: (proj[s], s)); lr = list(JL.columns); nuc = list(JN.columns)
    org = sorted(JO.columns, key=lambda s: (smp.loc[s, "age_week"], s))
    order = ret + lr + nuc + org
    gl = [f"Retina, {stn[proj[s]]}" for s in ret] + ["Retina, Iso-Seq"] * len(lr) + [f"Retina, {cfg['NUCLEI'][s].split(', ')[0].lower()} {cfg['NUCLEI'][s].split(', ')[1]}" for s in nuc] + \
         [f"Organoid w{ {'early': '20–21', 'intermediate': '26–32', 'adult': '38'}[smp.loc[s, 'stage']] }" for s in org]
    K = cfg["COLORS"]
    gcol = {"Retina, Farkas 2013": "#0B5D52", "Retina, Li 2014": K["retina"], "Retina, Schumacker 2020": "#8FD0C4",
            "Retina, Iso-Seq": K["isoseq"], "Organoid w20–21": K["early"], "Organoid w26–32": K["intermediate"], "Organoid w38": K["adult"]}
    for s, g in zip(nuc, gl[len(ret) + len(lr):len(ret) + len(lr) + len(nuc)]):
        gcol[g] = K[s]
    R = {}
    for fs, f in [("annotated", keep & ~nov), ("novel", keep & nov)]:
        R[fs] = pd.DataFrame(PSI[f], columns=cols).corr(method="spearman", min_periods=cfg["MIN_PAIRS"]).loc[order, order]
        R[fs].round(4).to_csv(cfg["NUC_DIR"] / f"spearman_psi_{fs}_with_nuclei.tsv", sep="\t")
    b, m, s_ = cfg["SIZES"]
    plt.rcParams.update({"font.size": b, "axes.titlesize": b, "legend.fontsize": m, "axes.titlelocation": "left",
                         "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42})
    W, H, side = 7.2, 3.6, 2.45
    fig = plt.figure(figsize=(W, H))
    cmap = plt.get_cmap("viridis").copy(); cmap.set_bad("#d9d9d9")
    bounds = [0] + [i for i in range(1, len(gl)) if gl[i] != gl[i - 1]] + [len(gl)]
    for i, (fs, lim) in enumerate([("annotated", (0.2, 0.9)), ("novel", (0.2, 0.9))]):
        ax = fig.add_axes([(1.75 + i * (side + 0.3)) / W, 0.35 / H, side / W, side / H])
        A = R[fs].to_numpy().copy(); np.fill_diagonal(A, np.nan)
        im = ax.imshow(A, cmap=cmap, vmin=lim[0], vmax=lim[1], interpolation="nearest", aspect="auto")
        for bb in bounds[1:-1]:
            ax.axhline(bb - 0.5, color="white", lw=0.5); ax.axvline(bb - 0.5, color="white", lw=0.5)
        last_y = -1e9
        for b0, b1 in zip(bounds[:-1], bounds[1:]):
            ax.add_patch(plt.Rectangle((-2.7, b0 - 0.5), 1.9, b1 - b0, color=gcol[gl[b0]], clip_on=False, lw=0))
            ax.add_patch(plt.Rectangle((b0 - 0.5, -2.7), b1 - b0, 1.9, color=gcol[gl[b0]], clip_on=False, lw=0))
            if i == 0:                                   # labels pushed apart where groups are 1-3 rows tall
                yc = (b0 + b1 - 1) / 2; yl = max(yc, last_y + 3.0); last_y = yl
                ax.text(-6.5, yl, f"{gl[b0]} ({b1 - b0})", ha="right", va="center", fontsize=m - 0.5)
                ax.plot([-6.2, -3.0], [yl, yc], color="0.5", lw=0.4, clip_on=False)
        ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
        ax.set_xlim(-0.5, len(order) - 0.5); ax.set_ylim(len(order) - 0.5, -0.5)
        ax.set_title(f"{'Annotated' if fs == 'annotated' else 'Novel'} splice sites", pad=8)
        fig.text((1.75 + i * (side + 0.3) - (1.65 if i == 0 else 0.2)) / W, (0.35 + side + 0.32) / H, "ab"[i], fontweight="bold", fontsize=b + 1)
    cax = fig.add_axes([(1.75 + 2 * side + 0.45) / W, 0.65 / H, 0.08 / W, (side - 0.6) / H])
    cb = fig.colorbar(im, cax=cax, extend="both"); cb.set_label("Spearman ρ of splice-site PSI", fontsize=m)
    for fmt in cfg["FORMATS"]:
        fig.savefig(cfg["NUC_DIR"] / f"fig_splicing_heatmaps_with_nuclei.{fmt}")
    return R, fig


if __name__ == "__main__":
    main()
    survival()
    heatmap()
