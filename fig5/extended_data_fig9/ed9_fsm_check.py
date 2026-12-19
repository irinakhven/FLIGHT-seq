"""
ed9_fsm_check.py
================
Check: do the organoid-vs-retina calls depend on how organoid junction counts are derived?

nova04 counts an organoid junction as the UMIs of every splice chain that contains it. Chain counts include reads
assigned as 5'-truncated suffixes (ism_suffix) or 3'-truncated / internal fragments (fb_3p_trunc, fb_internal): such a
read is credited with all junctions of its chain, also those it does not span. Here junction counts are rebuilt from
the per-library assignment-reason tables of the joint chain matrix, twice:
  ALL  every assigned spliced read (fsm_exact + ism_suffix + fb_3p_trunc + fb_internal)  ~ what nova04 uses
  FSM  fsm_exact reads only: the read's intron chain equals the chain's, so it spans every junction credited to it
Both arms are reads over all barcodes of a library (the reason tables are not per cell), so both use the same
reference PSI: w38 organoids, no composition matching. The nova04 rule is then applied to each arm (testable: >= 20 reads
at the junction pair in retina and in w38 organoids, reference PSI >= 0.05; organoid-biased: retina PSI < reference / 4,
one-sided binomial, BH q < 0.05; used in retina: retina PSI >= reference / 2) and the outcomes compared:
  1. organoid PSI, FSM vs ALL, and ALL vs nova04 (matrix-based)
  2. classes of the 4,338 key junctions (Extended Data Fig. 9b), ALL vs FSM
  3. Fig. 5c gene groups (nova07 MH test) with gene flags from each arm
Outputs (OUT): fsm_check_junctions.tsv.gz, fsm_check_key_classes.tsv, fsm_check_genesets.tsv, fsm_check_summary.json
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from pathlib import Path

ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
AN = Path(os.environ.get("ANALYSIS_DIR", ROOT / "organoid_vs_retina_all19"))
# ============================== CONFIG ======================================
CONFIG = {
    "SAMPLES_DIR": Path(os.environ.get("SAMPLES_DIR", ROOT / "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial/samples")),
    "R4_DIR": Path(os.environ.get("R4_DIR", AN / "results")),
    "NOVA_DIR": Path(os.environ.get("NOVA_DIR", ROOT / "novel_isoforms_all19")),
    "RV_DIR": Path(os.environ.get("RV_DIR", f"{_FLIGHTSEQ_DATA}/all19_retina_validation")),
    "SCRIPTS": Path(os.environ.get("FIG5_SCRIPTS", Path(__file__).resolve().parents[1] / "scripts")),
    "OUT": Path(os.environ.get("ED9_CHECK", Path(__file__).resolve().parent / "data/fsm_check")),
    "LIBS": ["BD174a", "BD180c", "BD201c", "BD67", "BD14", "BD166b", "BD206a", "BD207a", "BD208a", "BD70", "BD45_FS_ctrl",
             "BD46", "BD117c", "BD154", "BD132", "BD176c", "BD178b", "BD209c"],
    "REF_LIBS": ["BD132", "BD176c", "BD178b", "BD209c"],          # w38
    "SPLICED_REASONS": ["fsm_exact", "ism_suffix", "fb_3p_trunc", "fb_internal"],
    "MIN_COV": 20, "MIN_PSI_REF": 0.05, "BIAS_FOLD": 4, "SUPPORT_FOLD": 2, "FDR": 0.05,
    "CLASSES": ["retina_supported", "reduced", "organoid_biased", "untestable"],
}
# ============================================================================
import json
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(CONFIG["SCRIPTS"]))
import nova07_genesets as n7  # noqa: E402


def chain_introns(cfg, ids):
    st = pd.read_csv(cfg["NOVA_DIR"] / "chain_structures.tsv.gz", sep="\t")
    st = st[st.chain_id.isin(ids)]
    out = {}
    for r in st.itertuples():
        s = [int(x) for x in str(r.starts).split(",")]; e = [int(x) for x in str(r.ends).split(",")]
        ex = sorted(zip(s, e))
        out[r.chain_id] = [f"{r.chrom}:{ex[i][1] + 1}-{ex[i + 1][0] - 1}({r.strand})" for i in range(len(ex) - 1)]
    return out


def junction_counts(cfg, needed):
    """reads per junction (rows) x library x arm, for the junctions in `needed`"""
    tabs = {}
    for lib in cfg["LIBS"]:
        t = pd.read_csv(cfg["SAMPLES_DIR"] / lib / f"{lib}_joint_isoform_reason_counts.tsv", sep="\t",
                        usecols=["transcript_id"] + cfg["SPLICED_REASONS"])
        t = t[t[cfg["SPLICED_REASONS"]].sum(axis=1) > 0]
        tabs[lib] = t.set_index("transcript_id")
    ids = set().union(*[t.index for t in tabs.values()])
    intr = chain_introns(cfg, ids)
    from scipy import sparse
    chains = sorted(intr); ci = {c: i for i, c in enumerate(chains)}
    jl = sorted(needed); ji = {j: i for i, j in enumerate(jl)}
    r_, c_ = [], []
    for c, js in intr.items():
        for j in js:
            if j in ji:
                r_.append(ji[j]); c_.append(ci[c])
    M = sparse.csr_matrix((np.ones(len(r_)), (r_, c_)), shape=(len(jl), len(chains)))
    rows = []
    for lib, t in tabs.items():
        t = t.reindex(chains).fillna(0)
        a_ = M @ t[cfg["SPLICED_REASONS"]].sum(axis=1).to_numpy(); f_ = M @ t["fsm_exact"].to_numpy()
        rows.append(pd.DataFrame({"junction": jl, "lib": lib, "ALL": a_, "FSM": f_}))
    return pd.concat(rows)


def classify(n_org, c_org, ret_n, ret_c, cfg):
    ref = np.where(n_org + c_org >= cfg["MIN_COV"], n_org / np.maximum(n_org + c_org, 1), np.nan)
    N = ret_n + ret_c
    pr = np.where(N >= cfg["MIN_COV"], ret_n / np.maximum(N, 1), np.nan)
    testable = (N >= cfg["MIN_COV"]) & ~np.isnan(ref) & (np.nan_to_num(ref) >= cfg["MIN_PSI_REF"])
    p = np.full(len(ref), np.nan)
    p[testable] = stats.binom.cdf(ret_n[testable], N[testable], ref[testable] / cfg["BIAS_FOLD"])
    q = n7.bh(p)
    cls = np.full(len(ref), "untestable", dtype=object)
    cls[testable] = "reduced"
    cls[testable & (pr >= ref / cfg["SUPPORT_FOLD"])] = "retina_supported"
    cls[testable & (q < cfg["FDR"]) & (pr < ref / cfg["BIAS_FOLD"])] = "organoid_biased"
    return ref, cls


def main(cfg=CONFIG):
    out = cfg["OUT"]; out.mkdir(parents=True, exist_ok=True)
    P = pd.read_csv(cfg["R4_DIR"] / "retina_novel_junction_fidelity.tsv.gz", sep="\t")
    P = P[P.shared_site_annotated_control.notna()].copy()
    needed = set(P.junction) | set(P.shared_site_annotated_control)
    C = junction_counts(cfg, needed)
    ref = C[C.lib.isin(cfg["REF_LIBS"])].groupby("junction")[["ALL", "FSM"]].sum()
    tot = C.groupby("junction")[["ALL", "FSM"]].sum()
    S = {}
    for arm in ["ALL", "FSM"]:
        P[f"n_{arm}"] = ref[arm].reindex(P.junction).fillna(0).to_numpy()
        P[f"c_{arm}"] = ref[arm].reindex(P.shared_site_annotated_control).fillna(0).to_numpy()
        P[f"psi_{arm}"], P[f"cls_{arm}"] = classify(P[f"n_{arm}"].to_numpy(), P[f"c_{arm}"].to_numpy(),
                                                   P.ret_n.fillna(0).to_numpy(), P.ret_c.fillna(0).to_numpy(), cfg)
        P[f"novel_reads_all_libs_{arm}"] = tot[arm].reindex(P.junction).fillna(0).to_numpy()
    P["nonfsm_frac"] = 1 - P.novel_reads_all_libs_FSM / P.novel_reads_all_libs_ALL.replace(0, np.nan)
    ok = P.psi_ALL.notna() & P.psi_FSM.notna()
    S["psi_spearman_FSM_vs_ALL"] = float(stats.spearmanr(P.psi_ALL[ok], P.psi_FSM[ok])[0])
    S["psi_median_abs_diff_FSM_vs_ALL"] = float((P.psi_FSM - P.psi_ALL)[ok].abs().median())
    ok2 = P.psi_ALL.notna() & P.psi_org_adult.notna()
    S["psi_spearman_ALL_vs_nova04_w38"] = float(stats.spearmanr(P.psi_ALL[ok2], P.psi_org_adult[ok2])[0])
    S["nonfsm_frac_median_by_type"] = P.groupby("atlas_junction_type").nonfsm_frac.median().round(3).to_dict()
    # key junctions (Extended Data Fig. 9b): high/medium-confidence chains, distinct key junctions
    CS = pd.read_csv(cfg["R4_DIR"] / "retina_chain_status.tsv.gz", sep="\t", low_memory=False)
    K = CS[CS.key_junction.notna() & CS.confidence.isin(["high", "medium"])].drop_duplicates("key_junction")
    K = K[["key_junction", "retina_chain_class", "event_type"]].merge(
        P[["junction", "atlas_junction_type", "psi_org_adult", "psi_ret", "psi_ALL", "psi_FSM", "cls_ALL", "cls_FSM",
           "nonfsm_frac"]], left_on="key_junction", right_on="junction", how="left")
    main4 = ["retina_supported", "partly_supported", "reduced", "organoid_biased", "early_only"]
    Kt = K[K.retina_chain_class.isin(main4)]
    S["key_junctions_nova04_testable"] = int(len(Kt))
    tab = pd.crosstab(Kt.cls_ALL.fillna("untestable"), Kt.cls_FSM.fillna("untestable"))
    tab.to_csv(out / "fsm_check_key_classes.tsv", sep="\t")
    for arm in ["ALL", "FSM"]:
        v = Kt[f"cls_{arm}"].fillna("untestable").value_counts()
        t = v.drop("untestable", errors="ignore").sum()
        S[f"key_{arm}"] = dict(testable=int(t), used=round(float(v.get("retina_supported", 0) / t), 3),
                               biased=round(float(v.get("organoid_biased", 0) / t), 3))
    both = Kt[(Kt.cls_ALL.fillna("untestable") != "untestable") & (Kt.cls_FSM.fillna("untestable") != "untestable")]
    S["key_class_agreement"] = round(float((both.cls_ALL == both.cls_FSM).mean()), 3)
    b = Kt[Kt.cls_ALL == "organoid_biased"]
    S["key_biased_ALL_n"] = int(len(b))
    S["key_biased_ALL_still_biased_FSM"] = int((b.cls_FSM == "organoid_biased").sum())
    S["key_biased_ALL_untestable_FSM"] = int(b.cls_FSM.isna().sum() + (b.cls_FSM == "untestable").sum())
    S["key_biased_ALL_FSM_by_event"] = pd.crosstab(b.event_type.fillna("none"), b.cls_FSM.fillna("untestable")).to_dict(orient="index")
    # gene groups: nova07 test with flags from each arm
    sets = n7.read_gmt(n7.CONFIG["GMT"])
    gs4 = pd.read_csv(cfg["R4_DIR"] / "retina_gene_status.tsv", sep="\t")
    sym2key = dict(zip(gs4.gene, gs4.gene_key)); umi = gs4.set_index("gene").gene_umi
    sets["HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY"] = ("HPO", {sym2key[s] for s in n7.ird_symbols(n7.CONFIG) if s in sym2key})
    focus = ["GOBP_CELL_JUNCTION_ORGANIZATION", "GOBP_FOCAL_ADHESION_ASSEMBLY", "GOBP_REGULATION_OF_CELL_SUBSTRATE_ADHESION",
             "GOCC_SYNAPSE", "GOBP_SYNAPSE_ASSEMBLY", "REACTOME_EPH_EPHRIN_SIGNALING",
             "GOBP_TRANSMEMBRANE_RECEPTOR_PROTEIN_TYROSINE_KINASE_SIGNALING_PATHWAY", "REACTOME_NERVOUS_SYSTEM_DEVELOPMENT",
             "GOCC_MICROTUBULE", "GOBP_PHOTOTRANSDUCTION", "GOCC_PHOTORECEPTOR_OUTER_SEGMENT", "GOCC_PHOTORECEPTOR_CONNECTING_CILIUM",
             "GOCC_CILIUM", "HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY", "REACTOME_TRANSLATION",
             "GOCC_RIBONUCLEOPROTEIN_COMPLEX", "GOCC_MITOCHONDRION"]
    res = []
    for arm in ["ALL", "FSM"]:
        T = P[P[f"cls_{arm}"] != "untestable"]
        G = T.groupby("gene").agg(gene_key=("gene_key", "first"), n_testable=("junction", "size"),
                                  flag=(f"cls_{arm}", lambda s: int((s == "organoid_biased").any()))).reset_index().dropna(subset=["gene_key"])
        G["gene_umi"] = umi.reindex(G.gene).fillna(0).to_numpy()
        E = n7.mh(G.gene_key.tolist(), G.flag.to_numpy(), n7.strata(G.n_testable, G.gene_umi), sets, n7.CONFIG)
        res.append(E[E.gene_set.isin(focus)].assign(arm=arm))
        S[f"genes_{arm}"] = dict(universe=int(len(G)), flagged=int(G.flag.sum()))
    R = pd.concat(res)[["arm", "gene_set", "n_genes", "n_flagged", "expected", "mh_odds_ratio", "q_enriched"]]
    R.to_csv(out / "fsm_check_genesets.tsv", sep="\t", index=False)
    P.to_csv(out / "fsm_check_junctions.tsv.gz", sep="\t", index=False)
    json.dump(S, open(out / "fsm_check_summary.json", "w"), indent=1)
    print(json.dumps(S, indent=1)); print(tab)
    print(R.pivot_table(index="gene_set", columns="arm", values=["mh_odds_ratio", "q_enriched"], sort=False).round(3).to_string())


if __name__ == "__main__":
    main()
