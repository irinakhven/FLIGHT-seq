"""
ed9_data.py
===========
Extended Data Fig. 9 (organoid vs adult and fetal retina): computes and saves every table the figure plots.
The figure script (ed9_figure.py) only loads these tables.

  a  pc1_by_age.tsv          annotated-site PC1 (Fig. 5a PCA) per library, with age (fetal: days / 7; organoids: weeks)
  b  key_junction_classes.tsv  novel key junctions (one per novel isoform) by nova04 retina class, with
                               Iso-Seq use (c) and fetal-retina use (d)
  e  switches.tsv            annotated-isoform switches by category: confirmation by spanning reads; Iso-Seq verdict
                             and fetal side of the confirmed switches (needs ed9_switch_confirmed.py)
  f  geneset_robustness.tsv  nova07 Mantel-Haenszel odds ratios for the Fig. 5c gene groups (novel organoid-biased
                             genes), main analysis and four alternative definitions of an organoid-biased gene

Alternative definitions (each re-runs nova07.mh on the novel-isoform universe with nova07.strata):
  fetal       flagged genes with an organoid-biased key junction used in fetal retina (pooled PSI > FETAL_ABSENT)
              are removed from the universe
  isoseq      flagged genes with an organoid-biased key junction used in Iso-Seq adult retina (PSI > ISOSEQ_USED)
              are removed from the universe
  internal    junctions to unannotated terminal exons (novel-exon junctions that are the first or last intron of
              every novel chain carrying them) are dropped before flags and universe are recomputed
  allstudies  a junction counts as organoid-biased only if it is depleted in every retina study covering it (>= 2)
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
    "R4_DIR": Path(os.environ.get("R4_DIR", AN / "results")),                        # nova04
    "RK_DIR": Path(os.environ.get("RK_DIR", AN / "results_known_isoforms")),         # nova05 / fig08 / nova10
    "RH_DIR": Path(os.environ.get("RH_DIR", AN / "results_highlights")),             # nova08
    "NOVA_DIR": Path(os.environ.get("NOVA_DIR", ROOT / "novel_isoforms_all19")),     # chain_structures.tsv.gz
    "RV_DIR": Path(os.environ.get("RV_DIR", f"{_FLIGHTSEQ_DATA}/all19_retina_validation")),
    "SCRIPTS": Path(os.environ.get("FIG5_SCRIPTS", Path(__file__).resolve().parents[1] / "scripts")),                 # nova07_genesets.py
    "OUT": Path(os.environ.get("ED9_DATA", Path(__file__).resolve().parent / "data")),
    "SWITCHES_SPANNING": Path(os.environ.get("SWITCHES_SPANNING", Path(__file__).resolve().parent / "data/switches_spanning.tsv")),
    "CLASSES": ["retina_supported", "partly_supported", "reduced", "organoid_biased", "early_only"],
    "FETAL_USED": 0.1, "FETAL_ABSENT": 0.02,       # fetal PSI bins (as fig10 / nova10)
    "ISOSEQ_USED": 0.1,                            # Iso-Seq PSI for "used" (as nova08)
    "SWITCH_CATEGORIES": ["internal_switch", "internal_unresolved", "alt_first_exon", "alt_last_exon", "3prime_bias_risk"],
}
# ============================================================================
import json
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(CONFIG["SCRIPTS"]))
import nova07_genesets as n7  # noqa: E402

PAT = re.compile(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)")


def panel_a(cfg):
    p = pd.read_csv(cfg["RK_DIR"] / "figure_isoform_fidelity/fidelity_pc1_by_age.tsv", sep="\t", index_col=0)
    p.index.name = "library"
    return p[["PC1", "kind", "stage", "week", "study"]].rename(columns={"week": "age_weeks"})


def panel_bcd(cfg):
    K = pd.read_csv(cfg["RK_DIR"] / "fetal/novel_key_junctions_fetal_psi.tsv.gz", sep="\t")
    K = K[K.retina_chain_class.isin(cfg["CLASSES"])]
    I = pd.read_csv(cfg["RH_DIR"] / "novel_chains_isoseq_check.tsv.gz", sep="\t")
    nm = pd.read_csv(cfg["R4_DIR"] / "chain_names.tsv", sep="\t").set_index("chain_name").chain_id
    K["chain_id"] = K.chain_name.map(nm)
    K = K.merge(I[["chain_id", "isoseq_key_psi", "isoseq_key_denominator"]], on="chain_id", how="left")
    rows = []
    for c in cfg["CLASSES"]:
        d = K[K.retina_chain_class == c]
        f = d.fetal_all_psi[d.fetal_all_psi.notna()]
        iso = d[d.isoseq_key_denominator >= 10].isoseq_key_psi
        rows.append(dict(cls=c, key_junctions=len(d),
                         isoseq_covered=len(iso), isoseq_used=int((iso > cfg["ISOSEQ_USED"]).sum()),
                         fetal_covered=len(f), fetal_used=int((f >= cfg["FETAL_USED"]).sum()),
                         fetal_low=int(((f > cfg["FETAL_ABSENT"]) & (f < cfg["FETAL_USED"])).sum()),
                         fetal_absent=int((f <= cfg["FETAL_ABSENT"]).sum()),
                         fetal_organoid_like=int((d.fetal_call == "fetal_shared").sum())))
    return pd.DataFrame(rows), K


def panel_e(cfg):
    """switches by category: spanning-read confirmation (all identifiable switches), then Iso-Seq verdict and fetal
    side among confirmed switches (ed9_switch_confirmed.py -> switches_spanning.tsv)"""
    S = pd.read_csv(cfg["SWITCHES_SPANNING"], sep="\t")
    st = S.groupby(["category", "span_status"]).size().unstack(fill_value=0)
    st["untestable"] = st.get("no_junction_pair", 0) + st.get("low_coverage", 0)
    C = S[S.span_status == "confirmed"]
    iso = C.groupby(["category", "longread_verdict"]).size().unstack(fill_value=0)
    fet = C.groupby(["category", "fetal_side"]).size().unstack(fill_value=0)
    fet.columns = [c.split(" ")[0] for c in fet.columns]
    T = st[["confirmed", "not_confirmed", "untestable"]].join(iso, how="left").join(fet.add_prefix("fetal_"), how="left")
    T = T.reindex(cfg["SWITCH_CATEGORIES"]).fillna(0).astype(int)
    for c in ["supports_retina_top", "tie", "supports_organoid_top", "fetal_adult_like", "fetal_organoid_like"]:
        if c not in T:
            T[c] = 0
    T["switches"] = S.category.value_counts().reindex(T.index).fillna(0).astype(int)
    return T.reset_index().rename(columns={"index": "category"})


def terminal_novel_junctions(cfg, J):
    """novel-exon junctions that are the first or last intron of every novel chain carrying them"""
    st = pd.read_csv(cfg["NOVA_DIR"] / "chain_structures.tsv.gz", sep="\t")
    st = st[st.chain_id.isin(set(J.chain_id))]
    pos = {}
    for r in st.itertuples():
        s = [int(x) for x in str(r.starts).split(",")]; e = [int(x) for x in str(r.ends).split(",")]
        ex = sorted(zip(s, e))
        intr = [f"{r.chrom}:{ex[i][1] + 1}-{ex[i + 1][0] - 1}({r.strand})" for i in range(len(ex) - 1)]
        for i, j in enumerate(intr):
            pos.setdefault((r.chain_id, j), (i == 0) or (i == len(intr) - 1))
    J = J.assign(terminal=[pos.get((c, j)) for c, j in zip(J.chain_id, J.junction)])
    t = J.dropna(subset=["terminal"]).groupby("junction").terminal.all()
    return set(t.index[t])


def panel_f(cfg, K):
    sets = n7.read_gmt(n7.CONFIG["GMT"])
    gs4 = pd.read_csv(cfg["R4_DIR"] / "retina_gene_status.tsv", sep="\t")
    sym2key = dict(zip(gs4.gene, gs4.gene_key))
    sets["HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY"] = ("HPO", {sym2key[s] for s in n7.ird_symbols(n7.CONFIG) if s in sym2key})
    P = pd.read_csv(cfg["R4_DIR"] / "retina_novel_junction_fidelity.tsv.gz", sep="\t")
    T4 = ["organoid_biased", "early_only", "reduced", "retina_supported"]
    umi = gs4.set_index("gene").gene_umi

    def universe(Pj, biased_col="retina_class"):
        T = Pj[Pj.retina_class.isin(T4)]
        G = T.groupby("gene").agg(gene_key=("gene_key", "first"), n_testable=("junction", "size"),
                                  n_biased=(biased_col, lambda s: int((s == "organoid_biased").sum()))).reset_index()
        G["gene_umi"] = umi.reindex(G.gene).to_numpy()
        return G.dropna(subset=["gene_key"])

    base = gs4.dropna(subset=["gene_key"]).copy()
    # check: universe rebuilt from the junction table equals nova04's gene table
    chk = universe(P).set_index("gene")
    assert (chk.n_biased.reindex(base.gene).fillna(-1).to_numpy() == base.n_biased.to_numpy()).all()
    bias_genes = lambda q: set(K[(K.retina_chain_class == "organoid_biased") & q].associated_gene)
    variants = {"main": (base, set())}
    variants["fetal"] = (base, bias_genes(K.fetal_all_psi > cfg["FETAL_ABSENT"]))
    variants["isoseq"] = (base, bias_genes((K.isoseq_key_denominator >= 10) & (K.isoseq_key_psi > cfg["ISOSEQ_USED"])))
    J = pd.read_csv(cfg["RV_DIR"] / "all19_novel_junctions_retina_evidence.tsv.gz", sep="\t", usecols=["chain_id", "junction"])
    term = terminal_novel_junctions(cfg, J)
    Pi = P[~(P.junction.isin(term) & (P.atlas_junction_type == "novel_exon_junction"))]
    variants["internal"] = (universe(Pi), set())
    Pa = P.copy()
    weak = (Pa.retina_class == "organoid_biased") & ((Pa.bias_studies < Pa.covered_studies) | (Pa.covered_studies < 2))
    Pa.loc[weak, "retina_class"] = "reduced"
    variants["allstudies"] = (universe(Pa), set())
    focus = pd.read_csv(cfg["RK_DIR"] / "figure_isoform_fidelity/pathway_panel_values.tsv", sep="\t")
    focus = focus[focus.analysis == "novel"][["gene_set", "label", "block"]]
    out, meta = [], {}
    for v, (U, drop) in variants.items():
        U = U.copy(); U["flag"] = (U.n_biased > 0).astype(int)
        U = U[~((U.flag == 1) & U.gene.isin(drop))]
        U["stratum"] = n7.strata(U.n_testable, U.gene_umi)
        E = n7.mh(U.gene_key.tolist(), U.flag.to_numpy(), U.stratum.to_numpy(), sets, n7.CONFIG)
        out.append(focus.merge(E, on="gene_set", how="left").assign(variant=v))
        meta[v] = dict(universe=int(len(U)), flagged=int(U.flag.sum()), removed=int(len(drop & set(base.gene[base.n_biased > 0]))),
                       terminal_junctions_dropped=int(len(P) - len(Pi)) if v == "internal" else 0)
    R = pd.concat(out)
    return R[["variant", "gene_set", "label", "block", "n_genes", "n_flagged", "expected", "mh_odds_ratio", "q_enriched"]], meta


def main(cfg=CONFIG):
    out = cfg["OUT"]; out.mkdir(parents=True, exist_ok=True)
    a = panel_a(cfg); a.to_csv(out / "pc1_by_age.tsv", sep="\t")
    b, K = panel_bcd(cfg); b.to_csv(out / "key_junction_classes.tsv", sep="\t", index=False)
    e = panel_e(cfg); e.to_csv(out / "switches.tsv", sep="\t", index=False)
    f, meta = panel_f(cfg, K); f.to_csv(out / "geneset_robustness.tsv", sep="\t", index=False)
    json.dump(meta, open(out / "geneset_robustness_meta.json", "w"), indent=1)
    print(b.to_string(index=False)); print(e.to_string(index=False)); print(json.dumps(meta, indent=1))
    print(f.pivot_table(index="label", columns="variant", values="mh_odds_ratio", sort=False).round(2).to_string())


if __name__ == "__main__":
    main()
