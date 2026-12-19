"""
ed9_span_followup.py
====================
Follow-up of ed9_span_audit.py: the downstream numbers of the Fig. 5 text recomputed with spanning-read calls.
  novel   fetal absence / organoid-like use and Iso-Seq use among organoid-biased key junctions that stay organoid-biased
          with spanning reads; nova07 MH test with gene flags from spanning-read classes (pooled reference)
  switch  Iso-Seq verdict and fetal side of switches confirmed by spanning reads; nova07 MH test of genes with a confirmed
          switch (universe and strata as nova07 B)
Outputs (OUT): span_followup.json, span_genesets.tsv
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
    "OUT": Path(os.environ.get("ED9_CHECK", HERE / "data/fsm_check")),
    "R4_DIR": Path(os.environ.get("R4_DIR", AN / "results")),
    "RK_DIR": Path(os.environ.get("RK_DIR", AN / "results_known_isoforms")),
    "RH_DIR": Path(os.environ.get("RH_DIR", AN / "results_highlights")),
    "SCRIPTS": Path(os.environ.get("FIG5_SCRIPTS", Path(__file__).resolve().parents[1] / "scripts")),
    "MIN_RET_READS": 500,
    "FOCUS": ["GOBP_CELL_JUNCTION_ORGANIZATION", "GOBP_FOCAL_ADHESION_ASSEMBLY", "GOBP_REGULATION_OF_CELL_SUBSTRATE_ADHESION",
              "GOCC_SYNAPSE", "GOBP_SYNAPSE_ASSEMBLY", "REACTOME_EPH_EPHRIN_SIGNALING",
              "GOBP_TRANSMEMBRANE_RECEPTOR_PROTEIN_TYROSINE_KINASE_SIGNALING_PATHWAY", "REACTOME_NERVOUS_SYSTEM_DEVELOPMENT",
              "GOCC_MICROTUBULE", "GOBP_PHOTOTRANSDUCTION", "GOCC_PHOTORECEPTOR_OUTER_SEGMENT",
              "GOCC_PHOTORECEPTOR_CONNECTING_CILIUM", "GOCC_CILIUM", "HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY",
              "REACTOME_TRANSLATION", "GOCC_RIBONUCLEOPROTEIN_COMPLEX", "GOCC_MITOCHONDRION"],
}
# ============================================================================
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, str(CONFIG["SCRIPTS"]))
import nova07_genesets as n7  # noqa: E402


def sets_with_hpo(sym2key):
    sets = n7.read_gmt(n7.CONFIG["GMT"])
    sets["HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY"] = ("HPO", {sym2key[s] for s in n7.ird_symbols(n7.CONFIG) if s in sym2key})
    return sets


def main(cfg=CONFIG):
    out = cfg["OUT"]; S = {}; res = []
    # ---------------- novel
    Kspan = pd.read_csv(out / "span_key_junctions.tsv", sep="\t")
    K = pd.read_csv(cfg["RK_DIR"] / "fetal/novel_key_junctions_fetal_psi.tsv.gz", sep="\t")
    I = pd.read_csv(cfg["RH_DIR"] / "novel_chains_isoseq_check.tsv.gz", sep="\t")
    nm = pd.read_csv(cfg["R4_DIR"] / "chain_names.tsv", sep="\t").set_index("chain_name").chain_id
    K["chain_id"] = K.chain_name.map(nm)
    K = K.merge(I[["chain_id", "isoseq_key_psi", "isoseq_key_denominator"]], on="chain_id", how="left")
    K = K.merge(Kspan[["key_junction", "cls_span"]], on="key_junction", how="left")
    d = K[(K.retina_chain_class == "organoid_biased") & (K.cls_span == "organoid_biased")]
    f = d[d.fetal_call != "no_fetal_coverage"]; iso = d[d.isoseq_key_denominator >= 10]
    S["novel_biased_span_confirmed"] = dict(n=int(len(d)), fetal_covered=int(len(f)),
        fetal_absent=round(float((f.fetal_all_psi <= 0.02).mean()), 3), fetal_organoid_like=round(float((f.fetal_call == "fetal_shared").mean()), 3),
        isoseq_covered=int(len(iso)), isoseq_used=round(float((iso.isoseq_key_psi > 0.1).mean()), 3))
    P = pd.read_csv(out / "span_novel_junctions.tsv.gz", sep="\t")
    gs4 = pd.read_csv(cfg["R4_DIR"] / "retina_gene_status.tsv", sep="\t")
    sym2key = dict(zip(gs4.gene, gs4.gene_key)); umi = gs4.set_index("gene").gene_umi
    g5 = pd.read_csv(cfg["RK_DIR"] / "known_isoform_gene_summary.tsv.gz", sep="\t")
    sym2key.update(dict(zip(g5.gene, g5.gene_key)))
    sets = sets_with_hpo(sym2key)
    for arm in ["mat", "span"]:
        T = P[P[f"cls_{arm}"] != "untestable"]
        G = T.groupby("gene").agg(gene_key=("gene_key", "first"), n_testable=("junction", "size"),
                                  flag=(f"cls_{arm}", lambda s: int((s == "organoid_biased").any()))).reset_index().dropna(subset=["gene_key"])
        G["gene_umi"] = umi.reindex(G.gene).fillna(0).to_numpy()
        E = n7.mh(G.gene_key.tolist(), G.flag.to_numpy(), n7.strata(G.n_testable, G.gene_umi), sets, n7.CONFIG)
        res.append(E[E.gene_set.isin(cfg["FOCUS"])].assign(analysis=f"novel_{arm}"))
        S[f"novel_genes_{arm}"] = dict(universe=int(len(G)), flagged=int(G.flag.sum()))
    # ---------------- switches
    W = pd.read_csv(out / "span_switches.tsv", sep="\t")
    F = pd.read_csv(cfg["RK_DIR"] / "fetal/known_switches_fetal.tsv", sep="\t")[["gene_key", "fetal_side"]]
    W = W.merge(F, on="gene_key", how="left")
    cov = W[W.psi_ret_junction_span.notna()]
    for nm_, sub in [("confirmed", cov[cov.holds_span]), ("not_confirmed", cov[~cov.holds_span])]:
        lr = sub.longread_verdict.value_counts(); fs = sub.fetal_side.value_counts()
        dec = lr.get("supports_retina_top", 0) + lr.get("supports_organoid_top", 0) + lr.get("tie", 0)
        fd = fs.get("adult_like", 0) + fs.get("organoid_like (developmental)", 0)
        S[f"switch_{nm_}"] = dict(n=int(len(sub)), isoseq_covered=int(dec),
            isoseq_supports_retina=round(float(lr.get("supports_retina_top", 0) / max(dec, 1)), 3),
            fetal_covered=int(fd), fetal_adult_like=round(float(fs.get("adult_like", 0) / max(fd, 1)), 3),
            genes=sorted(sub.gene.astype(str))[:400] if nm_ == "confirmed" else None)
    U5 = g5[g5.identifiable & (g5.ret_reads >= cfg["MIN_RET_READS"])].copy()
    for nm_, keep in [("switch_all588", set(W.gene_key) | set(pd.read_csv(cfg["RK_DIR"] / "known_isoform_switches.tsv", sep="\t").query("identifiable_and_covered and category != '3prime_bias_risk'").gene_key)),
                      ("switch_span_confirmed", set(cov[cov.holds_span].gene_key))]:
        U = U5.copy(); U["flag"] = U.gene_key.isin(keep).astype(int)
        if nm_ == "switch_span_confirmed":   # genes with a switch that failed or was not testable leave the universe
            drop = set(pd.read_csv(cfg["RK_DIR"] / "known_isoform_switches.tsv", sep="\t").query("identifiable_and_covered and category != '3prime_bias_risk'").gene_key) - keep
            U = U[~U.gene_key.isin(drop)]
        E = n7.mh(U.gene_key.tolist(), U.flag.to_numpy(), n7.strata(U.n_chains, U.ret_reads), sets, n7.CONFIG)
        res.append(E[E.gene_set.isin(cfg["FOCUS"])].assign(analysis=nm_))
        S[f"{nm_}_genes"] = dict(universe=int(len(U)), flagged=int(U.flag.sum()))
    R = pd.concat(res)[["analysis", "gene_set", "n_genes", "n_flagged", "expected", "mh_odds_ratio", "q_enriched"]]
    R.to_csv(out / "span_genesets.tsv", sep="\t", index=False)
    json.dump(S, open(out / "span_followup.json", "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in S.items()}, indent=1, default=str)[:3000])
    print(R.pivot_table(index="gene_set", columns="analysis", values=["mh_odds_ratio", "q_enriched"], sort=False).round(3).to_string())


if __name__ == "__main__":
    main()
