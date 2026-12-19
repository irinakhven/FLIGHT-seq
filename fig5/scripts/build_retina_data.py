"""Builds page/retina.json (atlas page, retina section) from nova04_retina outputs and the page's core.json chain order.

  RES_DIR   nova04 outputs            PAGE_OUT  folder with core.json (atlas page); retina.json is written there
  RV_DIR    retina validation folder (all19_novel_junctions_retina_evidence.tsv.gz)
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
RES = Path(os.environ.get("RES_DIR", ROOT / "organoid_vs_retina_all19/results"))
PAGE = Path(os.environ.get("PAGE_OUT", ROOT / "organoid_vs_retina_all19/page"))
RV_DIR = Path(os.environ.get("RV_DIR", f"{_FLIGHTSEQ_DATA}/all19_retina_validation"))
CHAIN_CODES = ["retina_supported", "partly_supported", "reduced", "early_only", "organoid_biased",
               "known_path_coobserved", "known_path_not_coobserved", "untestable"]
JX_CODES = ["retina_supported", "reduced", "early_only", "organoid_biased", "untestable_low_organoid_psi",
            "untestable_retina_coverage", "untestable_no_partner"]
TESTABLE = ["retina_supported", "reduced", "early_only", "organoid_biased"]
BANDS = [0, .02, .05, .1, .2, .3, .5, .7, .9, 1.0001]


def r3(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), 3)


def pretty(n):
    p, rest = n.split("_", 1)
    rest = rest.replace("_", " ").lower()
    return f"{rest[0].upper()}{rest[1:]}", {"GOBP": "GO BP", "GOCC": "GO CC", "GOMF": "GO MF", "REACTOME": "Reactome",
                                           "KEGG": "KEGG"}.get(p, p)


def main():
    core = json.load(open(PAGE / "core.json"))
    ids = core["cat"]["id"]
    S = json.load(open(RES / "retina_summary.json"))
    P = pd.read_csv(RES / "retina_novel_junction_fidelity.tsv.gz", sep="\t")
    A = pd.read_csv(RES / "retina_annotated_pair_baseline.tsv.gz", sep="\t")
    CH = pd.read_csv(RES / "retina_chain_status.tsv.gz", sep="\t", low_memory=False)
    E = pd.read_csv(RES / "retina_geneset_enrichment.tsv", sep="\t")
    F = pd.read_csv(RES / "retina_focus_sets.tsv", sep="\t")
    I = pd.read_csv(RES / "retina_ird_genes.tsv", sep="\t")
    J = pd.read_csv(RV_DIR / "all19_novel_junctions_retina_evidence.tsv.gz",
                    sep="\t", usecols=["chain_id", "junction"])
    studies = [c.replace("psi_ret_", "") for c in P.columns if c.startswith("psi_ret_")]

    # ---- per-band retina PSI (median, IQR), novel vs annotated
    def bands(T):
        ok = T.psi_org_all.notna() & T.psi_ret.notna()
        b = pd.cut(T.psi_org_all[ok], BANDS, right=False, labels=False)
        out = []
        for k in range(len(BANDS) - 1):
            v = T.psi_ret[ok][b == k]
            out.append(None if len(v) < 15 else [r3(v.quantile(.25)), r3(v.median()), r3(v.quantile(.75)), int(len(v))])
        return out
    tst = P[P.retina_class.isin(TESTABLE)]
    summ = dict(
        studies=studies,
        n_libs=43,
        psi=dict(novel=S["novel_psi_spearman"], annotated=S["annotated_psi_spearman"]),
        bands=dict(edges=BANDS[:-1] + [1], novel=bands(P), annotated=bands(A)),
        detection=S["detection_by_organoid_umis"],
        jx_classes=P.retina_class.value_counts().to_dict(),
        ann_classes=S.get("annotated_junction_classes"),
        testable=int(len(tst)),
        by_type=pd.crosstab(tst.atlas_junction_type, tst.retina_class).reindex(columns=TESTABLE, fill_value=0)
                  .to_dict(orient="index"),
        chain_classes=S["chain_classes"], chain_classes_high=S["chain_classes_high_conf"],
        genes_testable=S["genes_testable"], genes_biased=S["genes_biased"],
        ird_n=S["ird_genes_with_novel_junctions"], ird_jx=S["ird_junction_classes"],
        ird_fisher=S["ird_gene_bias_fisher"],
    )

    # ---- enrichment: non-redundant significant themes + focus sets
    sig = E[(E.q_enriched < 0.05)].sort_values("p_enriched")
    chosen, gsets = [], []
    for _, r in sig.iterrows():
        g = set(str(r.flagged_genes).split(";"))
        if any(len(g & h) / len(g | h) > 0.45 for h in gsets):
            continue
        chosen.append(r); gsets.append(g)
        if len(chosen) >= 14:
            break

    def erow(r, focus=False):
        nm, coll = pretty(r.gene_set)
        genes = [x for x in str(r.flagged_genes).split(";") if x and x != "nan"]
        return dict(id=r.gene_set, name=nm, coll=coll, n=int(r.n_genes), k=int(r.n_flagged), exp=r3(r.expected),
                    OR=r3(min(r.mh_odds_ratio, 99)), q=float(f"{r.q_enriched:.3g}"), genes=genes[:60], focus=focus,
                    fb=r3(r.get("frac_biased", np.nan)) if focus else None, fs=r3(r.get("frac_supported", np.nan)) if focus else None,
                    jn=int(r.junctions) if focus else None)
    enr = [erow(r) for r in chosen]
    Ef = F.dropna(subset=["n_genes"])
    Ef = Ef[~Ef.gene_set.isin([r.gene_set for r in chosen])]
    focus = [erow(r, True) for _, r in Ef.iterrows()]
    rest = dict(fb=r3(F.frac_biased_rest.iloc[0]), fs=r3(F.frac_supported_rest.iloc[0]))

    # ---- IRD rows
    ird = I[I.retina_class.isin(TESTABLE)].copy()
    ird["o"] = ird.retina_class.map({"organoid_biased": 0, "early_only": 1, "reduced": 2, "retina_supported": 3})
    ird = ird.sort_values(["o", "psi_ref"], ascending=[True, False])
    pos = {c: i for i, c in enumerate(ids)}
    ird_rows = [dict(g=r.gene, d=r.disease, j=r.junction, t=r.atlas_junction_type, c=r.retina_class,
                     pe=r3(r.psi_org_early), pi=r3(r.psi_org_intermediate), pa=r3(r.psi_org_adult), pm=r3(r.psi_match),
                     pr=r3(r.psi_ret), rn=int(r.ret_n or 0), rc=int(r.ret_c or 0), ci=pos.get(r.chain_id, -1))
                for r in ird.itertuples()]

    # ---- per chain
    cc = dict(zip(CH.chain_id, CH.retina_chain_class))
    rc = [CHAIN_CODES.index(cc.get(c, "untestable")) if cc.get(c, "untestable") in CHAIN_CODES else 7 for c in ids]
    idset = set(ids)
    J = J[J.chain_id.isin(idset)]
    Pj = P.set_index("junction")
    jl = sorted(set(J.junction) & set(Pj.index))
    jpos = {j: k for k, j in enumerate(jl)}
    jt = []
    for j in jl:
        r = Pj.loc[j]
        jt.append([j, r.atlas_junction_type, JX_CODES.index(r.retina_class), r3(r.psi_org_early), r3(r.psi_org_intermediate),
                   r3(r.psi_org_adult), r3(r.psi_match), r3(r.psi_ret), (None if pd.isna(r.ret_n) else int(r.ret_n)), (None if pd.isna(r.ret_c) else int(r.ret_c))] +
                  [r3(r[f"psi_ret_{s}"]) for s in studies] + [r3(r.q_bias)])
    cj = {}
    for c, d in J.groupby("chain_id"):
        cj[c] = [jpos[j] for j in d.junction if j in jpos]
    chain_jx = [cj.get(c, []) for c in ids]
    kp = dict(zip(CH.chain_id, CH.diagnostic_path_coobserved_studies_ge3))
    out = dict(summary=summ, enrich=enr, focus=focus, focus_rest=rest, ird=ird_rows, chain_codes=CHAIN_CODES,
               jx_codes=JX_CODES, rc=rc, cjx=chain_jx, jx=jt,
               kpath=[None if pd.isna(kp.get(c)) else int(kp.get(c)) for c in ids])
    json.dump(out, open(PAGE / "retina.json", "w"), separators=(",", ":"), default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print("retina.json", (PAGE / "retina.json").stat().st_size / 1e6, "MB;", len(jt), "junctions;", len(enr), "themes")


if __name__ == "__main__":
    main()
