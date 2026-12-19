#!/usr/bin/env python3
"""
pair_statistics.py
==================

Statistics on isoform_pairs.tsv.gz (from isoform_pair_features.py).

Unit of analysis: unique (cell-type isoform, partner) pair. A pair is 'candidate'
if any of its events is isoform-specific (gene-level log2FC < 0.5); otherwise
'background' (isoform marker whose gene is itself a marker).

For every binary consequence: candidate vs background, overall and within each
mechanism class (Fisher), plus a logistic model adjusting for mechanism class,
isoforms per gene and partner usage. Continuous deltas (iso - partner): Mann-Whitney.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import warnings

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, wilcoxon
import statsmodels.api as sm
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

CONFIG = {
    "PAIRS": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/isoform_pairs.tsv.gz",
    "OUT_DIR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables",
    "REPLICATION": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/pair_replication.tsv",
    "PSEUDOBULK": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export/pseudobulk_all19_celltype.tsv.gz",
    "ISOFORM_EXONS": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export/isoform_exons.tsv.gz",
    "MECH_ORDER": ["GENCODE-exact", "GENCODE-compatible (novel end)",
                   "FlightCollapse-discovered (novel splicing)", "Incomplete/other locus structure"],
}


def unique_pairs(P):
    P = P.copy()
    P["is_cand"] = P.group.eq("candidate")
    agg = P.sort_values("is_cand", ascending=False).drop_duplicates(["transcript_id", "partner_id"])
    agg["n_celltypes"] = P.groupby(["transcript_id", "partner_id"]).cell_type.transform("nunique")
    agg["celltypes"] = agg.apply(lambda r: ";".join(sorted(set(
        P.loc[(P.transcript_id == r.transcript_id) & (P.partner_id == r.partner_id), "cell_type"]))), axis=1)
    return agg


def binary_features(U):
    f = pd.DataFrame(index=U.index)
    g = lambda c: U[c] if c in U.columns else pd.Series(0, index=U.index)
    f["ends_only (same intron chain)"] = g("ev_same_intron_chain") > 0
    f["alt TSS / first exon"] = (g("ev_alt_first_exon") > 0) | (g("ev_alt_TSS_same_chain") > 0)
    f["alt last exon / polyA"] = (g("ev_alt_last_exon") > 0) | (g("ev_alt_polyA_same_chain") > 0)
    f["cassette exon"] = (g("ev_cassette_exon_inc") + g("ev_cassette_exon_skip")) > 0
    f["microexon (<=30 nt)"] = (g("ev_microexon_inc") + g("ev_microexon_skip")) > 0
    f["alt 5'/3' splice site"] = g("ev_alt_splice_site") > 0
    f["intron retention"] = (g("ev_intron_retention_retained_in_celltype_iso")
                             + g("ev_intron_retention_retained_in_partner")) > 0
    pc = U.protein_change
    f["protein identical (UTR-only)"] = pc.eq("identical_protein")
    f["protein: N-terminal change"] = pc.eq("N_terminal_change")
    f["protein: C-terminal change"] = pc.eq("C_terminal_change")
    f["protein: internal in-frame indel"] = pc.eq("internal_inframe_indel")
    f["protein: internal substitution/major"] = pc.isin(["internal_substitution", "major_change"])
    f["coding vs non-coding"] = pc.eq("coding_vs_noncoding")
    f["NMD-sensitive cell-type isoform"] = U.nmd_iso.astype(bool)
    f["NMD-sensitive partner"] = U.nmd_partner.astype(bool)
    f["Pfam domain gained or lost"] = U.pfam_change.astype(bool)
    f["Pfam domain lost"] = U.pfam_lost.fillna("").astype(str).str.len() > 0
    f["changed residues inside a Pfam domain"] = U.get("diff_in_pfam_domain", pd.Series(False, index=U.index)).fillna(False).astype(bool)
    f["Pfam domain gained"] = U.pfam_gained.fillna("").astype(str).str.len() > 0
    up = [c for c in U.columns if c.startswith("up_")]
    for key, lab in [("Transmembrane", "TM helix changed"), ("Signal peptide", "signal peptide changed"),
                     ("Coiled coil", "coiled coil changed"), ("Zinc finger", "zinc finger changed"),
                     ("Region", "UniProt disordered region changed"), ("Motif:", "UniProt motif changed"),
                     ("Lipidation", "lipidation site changed"), ("Compositional bias", "compositional bias changed"),
                     ("Domain", "UniProt domain changed"), ("Topological domain", "topological domain changed")]:
        cols = [c for c in up if c.startswith(f"up_{key}")]
        f[lab] = U[cols].sum(1) > 0 if cols else False
    cterm = ["ER_retention_KDEL", "ER_retrieval_KKXX", "CaaX_prenylation", "PTS1_peroxisome",
             "PDZ_binding_classI", "N_myristoylation"]
    f["terminal targeting motif changed"] = np.any(
        [U[f"{k}_iso"].astype(bool) != U[f"{k}_partner"].astype(bool) for k in cterm], axis=0)
    f["PDZ-binding C-terminus changed"] = U.PDZ_binding_classI_iso.astype(bool) != U.PDZ_binding_classI_partner.astype(bool)
    du3 = U.utr3_len_iso - U.utr3_len_partner
    f["3'UTR longer by >500 nt"] = du3 > 500
    f["3'UTR shorter by >500 nt"] = du3 < -500
    f["internal-priming risk (cell-type iso)"] = U.internal_priming_risk_iso.astype(bool)
    return f.astype(bool)


def logit(y, x, cov):
    X = sm.add_constant(pd.concat([x.astype(float).rename("x"), cov], axis=1))
    try:
        fit = sm.Logit(y.astype(float), X).fit(disp=0, maxiter=200)
        b, se = fit.params["x"], fit.bse["x"]
        return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), fit.pvalues["x"]
    except Exception:
        return (np.nan,) * 4


def gene_umis():
    pb = pd.read_csv(CONFIG["PSEUDOBULK"], sep="\t", usecols=["transcript_id", "sum_counts"])
    ex = pd.read_csv(CONFIG["ISOFORM_EXONS"], sep="\t", usecols=["transcript_id", "gene_key"]).drop_duplicates()
    return pb.merge(ex, on="transcript_id").groupby("gene_key").sum_counts.sum()


def compare(U, F):
    y = U.is_cand
    mech = pd.get_dummies(U.mechanism_class.fillna("NA"), drop_first=True).astype(float)
    cov = pd.concat([mech, np.log1p(U.n_isoforms_gene).rename("log_niso"),
                     np.log1p(U.gene_umis).rename("log_gene_umis"),
                     U.partner_usage_rest.rename("partner_usage")], axis=1)
    strict_mask = (~U.is_cand) | U.strict
    niso_q = pd.qcut(U.n_isoforms_gene.rank(method="first"), 5, labels=False)
    rows = []
    strata = [("all", np.ones(len(U), bool))] + [(m, (U.mechanism_class == m).values)
                                                 for m in CONFIG["MECH_ORDER"]]
    for feat in F.columns:
        x = F[feat]
        for sname, s in strata:
            ys, xs = y[s], x[s]
            if xs.sum() == 0 or ys.sum() == 0 or (~ys).sum() == 0:
                continue
            a = int((xs & ys).sum()); b = int((xs & ~ys).sum())
            c = int((~xs & ys).sum()); d = int((~xs & ~ys).sum())
            orr, p = fisher_exact([[a, c], [b, d]])
            row = dict(feature=feat, stratum=sname, cand_n=int(ys.sum()), bg_n=int((~ys).sum()),
                       cand_with=a, bg_with=b, cand_frac=a / ys.sum(), bg_frac=b / (~ys).sum(),
                       odds_ratio=orr, p=p)
            if sname == "all":
                row.update(dict(zip(["adj_or", "adj_lo", "adj_hi", "adj_p"], logit(y, x, cov))))
                row.update(dict(zip(["strict_adj_or", "strict_adj_lo", "strict_adj_hi", "strict_adj_p"],
                                    logit(U.strict[strict_mask], x[strict_mask], cov[strict_mask]))))
                row["strict_cand_frac"] = x[U.strict].mean()
                tabs = []
                for q in range(5):
                    s_ = (niso_q == q).values
                    tabs.append(np.array([[(x & y)[s_].sum(), (~x & y)[s_].sum()],
                                          [(x & ~y)[s_].sum(), (~x & ~y)[s_].sum()]], float) + 0.5)
                row["cmh_or_niso_quintiles"] = StratifiedTable(tabs).oddsratio_pooled
            rows.append(row)
    R = pd.DataFrame(rows)
    R["fdr"] = np.nan
    for s, idx in R.groupby("stratum").groups.items():
        R.loc[idx, "fdr"] = multipletests(R.loc[idx, "p"], method="fdr_bh")[1]
    m = R.stratum == "all"
    R.loc[m, "adj_fdr"] = multipletests(R.loc[m, "adj_p"].fillna(1), method="fdr_bh")[1]
    R.loc[m, "strict_adj_fdr"] = multipletests(R.loc[m, "strict_adj_p"].fillna(1), method="fdr_bh")[1]
    return R


def continuous(U):
    rows = []
    for k in ["utr3_len", "utr5_len", "uATG", "uORF", "ARE_AUUUA", "ARE_core", "PUM", "MSI", "CPE",
              "utr3_gc", "frac_disordered", "n_pfam", "tx_len", "n_exons", "prot_len"]:
        if f"{k}_iso" not in U.columns:
            continue
        d = (U[f"{k}_iso"].astype(float) - U[f"{k}_partner"].astype(float))
        for sname, s in [("all", np.ones(len(U), bool))] + [(m, (U.mechanism_class == m).values)
                                                           for m in CONFIG["MECH_ORDER"]]:
            dc, db = d[s & U.is_cand.values].dropna(), d[s & ~U.is_cand.values].dropna()
            if len(dc) < 5 or len(db) < 5:
                continue
            p = mannwhitneyu(dc, db).pvalue
            p1 = wilcoxon(dc).pvalue if (dc != 0).sum() > 5 else np.nan
            rows.append(dict(feature=f"delta_{k}", stratum=sname, cand_median=dc.median(),
                             bg_median=db.median(), cand_mean=dc.mean(), bg_mean=db.mean(),
                             p_cand_vs_bg=p, p_cand_nonzero=p1, n_cand=len(dc), n_bg=len(db)))
    return pd.DataFrame(rows)


def disorder_test(U):
    """Are the residues that differ between paired proteins more disordered than the proteins?"""
    rows = []
    for grp, s in [("candidate", U.is_cand), ("background", ~U.is_cand)]:
        x = U.loc[s, ["diff_frac_disordered", "whole_frac_disordered"]].dropna()
        if len(x) < 5:
            continue
        rows.append(dict(group=grp, n_pairs=len(x),
                         median_diff_region_disorder=x.diff_frac_disordered.median(),
                         median_whole_protein_disorder=x.whole_frac_disordered.median(),
                         mean_excess=(x.diff_frac_disordered - x.whole_frac_disordered).mean(),
                         p_paired=wilcoxon(x.diff_frac_disordered, x.whole_frac_disordered).pvalue))
    a = U.loc[U.is_cand, "diff_frac_disordered"].dropna()
    b = U.loc[~U.is_cand, "diff_frac_disordered"].dropna()
    if len(a) > 5 and len(b) > 5:
        rows.append(dict(group="candidate_vs_background", n_pairs=len(a) + len(b),
                         median_diff_region_disorder=a.median() - b.median(),
                         p_paired=mannwhitneyu(a, b).pvalue))
    return pd.DataFrame(rows)


def main():
    P = pd.read_csv(CONFIG["PAIRS"], sep="\t", low_memory=False)
    U = unique_pairs(P).reset_index(drop=True)
    U["gene_umis"] = U.gene.map(gene_umis()).fillna(1)
    rep = pd.read_csv(CONFIG["REPLICATION"], sep="\t", usecols=["transcript_id", "partner_id", "group", "strict"])
    sp = set(map(tuple, rep.loc[(rep.group == "candidate") & rep.strict, ["transcript_id", "partner_id"]].values))
    U["strict"] = pd.Series([(a, b) in sp for a, b in zip(U.transcript_id, U.partner_id)], index=U.index) & U.is_cand
    F = binary_features(U)
    R = compare(U, F)
    C = continuous(U)
    D = disorder_test(U)
    U.join(F.add_prefix("F_")).to_csv(f"{CONFIG['OUT_DIR']}/unique_pairs_with_flags.tsv.gz",
                                     sep="\t", index=False, compression="gzip")
    R.to_csv(f"{CONFIG['OUT_DIR']}/pair_consequence_enrichment.tsv", sep="\t", index=False)
    C.to_csv(f"{CONFIG['OUT_DIR']}/pair_continuous_deltas.tsv", sep="\t", index=False)
    D.to_csv(f"{CONFIG['OUT_DIR']}/pair_disorder_test.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(U.groupby(["is_cand", "mechanism_class"]).size())
    print(R[R.stratum == "all"].drop(columns="stratum").round(4).to_string())
    print(C[C.stratum == "all"].round(4).to_string())
    print(D.round(4).to_string())
    return U, F, R, C, D


if __name__ == "__main__":
    main()
