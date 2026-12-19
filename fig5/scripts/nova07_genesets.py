"""
nova07_genesets.py
==================
Step 7 (all19 organoid vs adult retina): which gene groups carry organoid-enriched isoforms?

Gene flags (each tested against its own universe, Mantel-Haenszel stratified by isoform complexity x expression):
  A  novel      nova04: gene has >= 1 organoid-biased novel junction        universe: genes with >= 1 testable novel junction
  B  known      nova05: dominant-isoform switch (organoid top != retina top), universe: junction-identifiable genes with
                3'-bias-risk calls excluded                                          >= MIN_RET_READS retina junction reads
  B2 known, strict  internal or last-exon switches whose Iso-Seq verdict does not favour the organoid isoform
  C  combined   A or B                                                       universe: union of both universes
Gene groupings: MSigDB 7.5.1 GO BP/CC/MF, Reactome, KEGG (Ensembl ids); HPO retinal dystrophy / pigmentary
retinopathy genes; organoid cell-type programs (gene's expression share concentrated in one cell type, w26-38 atlas).
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from pathlib import Path

ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
HERE = Path(os.environ.get("ANALYSIS_DIR", ROOT / "organoid_vs_retina_all19"))
# ============================== CONFIG ======================================
CONFIG = {
    "R4_DIR": Path(os.environ.get("R4_DIR", HERE / "results")),                       # nova04 outputs
    "R5_DIR": Path(os.environ.get("R5_DIR", HERE / "results_known_isoforms")),        # nova05 outputs
    "OUT_DIR": Path(os.environ.get("OUT_DIR", ROOT / "novel_isoforms_all19")),        # chains.tsv.gz, pb_lib_celltype.npz
    "GMT": Path(os.environ.get("GMT", Path(_FLIGHTSEQ_DATA) / "fig5/resources/msigdb_7.5.1_go_reactome_kegg_ensembl.gmt.gz")),
    "HPO_DIR": Path(os.environ.get("HPO_DIR", Path(_FLIGHTSEQ_DATA) / "fig5/resources/hpo")),
    "RES_DIR": Path(os.environ.get("RES_DIR", HERE / "results_genesets")),
    "IRD_TERMS": ["HP:0000556", "HP:0000580"],
    "MIN_RET_READS": 500,
    "GS_MIN": 5, "GS_MAX": 1500, "FDR": 0.05, "JACCARD_COLLAPSE": 0.5,
    "STAGES_EXCLUDED_FOR_PROGRAMS": ["BD174a", "BD180c", "BD201c", "BD180c_ribodepleted"],   # programs from w26-38
    "PROGRAM_CELLTYPES": ["Progenitors", "Cycling_cells", "Precursors", "Rod_photoreceptors", "Cone_photoreceptors",
                          "Bipolar_cells", "Amacrine_cells", "Horizontal_cells", "Muller_glia", "RPE_cells"],
    "PROGRAM_MIN_SHARE": 0.4, "PROGRAM_MIN_UMI": 200,
    "FOCUS_SETS": ["GOBP_DETECTION_OF_LIGHT_STIMULUS", "GOBP_PHOTOTRANSDUCTION", "GOCC_PHOTORECEPTOR_OUTER_SEGMENT",
                   "GOCC_PHOTORECEPTOR_CONNECTING_CILIUM", "GOCC_CILIUM", "GOBP_CILIUM_ASSEMBLY", "GOCC_SYNAPSE",
                   "GOCC_PHOTORECEPTOR_RIBBON_SYNAPSE", "GOBP_CELL_JUNCTION_ORGANIZATION", "GOBP_BIOLOGICAL_ADHESION",
                   "GOBP_MRNA_SPLICING_VIA_SPLICEOSOME", "GOBP_CELL_CYCLE", "GOCC_MITOCHONDRION", "GOBP_VISUAL_PERCEPTION",
                   "GOBP_EYE_DEVELOPMENT", "REACTOME_NERVOUS_SYSTEM_DEVELOPMENT", "HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY"],
}
# ============================================================================

import collections
import gzip
import json

import numpy as np
import pandas as pd
from scipy import sparse, stats


def opentext(p):
    p = Path(p)
    if not p.exists() and Path(str(p) + ".gz").exists():
        p = Path(str(p) + ".gz")
    return gzip.open(p, "rt") if p.suffix == ".gz" else open(p)


def bh(p):
    p = np.asarray(p, float); q = np.full(len(p), np.nan); ok = ~np.isnan(p)
    if ok.sum():
        pp = p[ok]; o = np.argsort(pp); r = pp[o] * ok.sum() / np.arange(1, ok.sum() + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]; qq = np.empty_like(r); qq[o] = np.minimum(r, 1); q[ok] = qq
    return q


def read_gmt(path):
    sets = {}
    for line in opentext(path):
        x = line.rstrip("\n").split("\t")
        sets[x[0]] = (x[1], set(x[2:]))
    return sets


def mh(genes, flag, strata, sets, cfg):
    """Mantel-Haenszel test of set membership vs flag across strata (as nova04)"""
    gi = {g: i for i, g in enumerate(genes)}
    names, cats, cols = [], [], []
    for n, (cat, s) in sets.items():
        idx = [gi[g] for g in s if g in gi]
        if cfg["GS_MIN"] <= len(idx) <= cfg["GS_MAX"]:
            names.append(n); cats.append(cat); cols.append(idx)
    rows = np.concatenate([np.array(c, int) for c in cols]); cid = np.repeat(np.arange(len(cols)), [len(c) for c in cols])
    Mem = sparse.csr_matrix((np.ones(len(rows)), (rows, cid)), shape=(len(genes), len(cols)))
    flag = np.asarray(flag, float)
    A = np.zeros(len(cols)); E = np.zeros(len(cols)); V = np.zeros(len(cols)); num = np.zeros(len(cols)); den = np.zeros(len(cols))
    for s in np.unique(strata):
        sel = strata == s; Ns = sel.sum()
        if Ns < 2:
            continue
        m1 = flag[sel].sum(); Ms = Mem[sel]; n1 = np.asarray(Ms.sum(0)).ravel(); a = Ms.T @ flag[sel]
        b = n1 - a; c = m1 - a; d = Ns - n1 - c
        A += a; E += n1 * m1 / Ns; V += n1 * (Ns - n1) * m1 * (Ns - m1) / (Ns ** 2 * (Ns - 1))
        num += a * d / Ns; den += b * c / Ns
    z = (A - E) / np.sqrt(np.maximum(V, 1e-12))
    res = pd.DataFrame(dict(gene_set=names, collection=cats, n_genes=np.asarray(Mem.sum(0)).ravel(), n_flagged=A, expected=E,
                            mh_odds_ratio=num / np.maximum(den, 1e-12), z=z, p_enriched=stats.norm.sf(z), p_depleted=stats.norm.cdf(z)))
    res["q_enriched"] = bh(res.p_enriched); res["q_depleted"] = bh(res.p_depleted)
    fl = set(np.asarray(genes)[flag > 0])
    res["flagged_genes"] = [";".join(sorted(genes[i] for i in c if genes[i] in fl)) for c in cols]
    return res.sort_values("p_enriched").reset_index(drop=True)


def strata(n_iso, expr):
    nb = pd.cut(pd.Series(n_iso).astype(float), [0, 2, 4, 8, 16, np.inf], labels=False).fillna(0).to_numpy()
    eq = pd.qcut(pd.Series(expr).rank(method="first"), 4, labels=False).to_numpy()
    return (nb * 4 + eq).astype(int)


def ird_symbols(cfg):
    par = collections.defaultdict(set); cur = None
    for l in opentext(cfg["HPO_DIR"] / "hp.obo"):
        l = l.rstrip("\n")
        if l == "[Term]":
            cur = None
        elif l.startswith("id: HP:"):
            cur = l[4:]
        elif l.startswith("is_a: ") and cur:
            par[cur].add(l[6:16])
    kids = collections.defaultdict(set)
    for c, ps in par.items():
        for p in ps:
            kids[p].add(c)
    terms = set(cfg["IRD_TERMS"]); st = list(terms)
    while st:
        for k in kids[st.pop()]:
            if k not in terms:
                terms.add(k); st.append(k)
    g2p = pd.read_csv(opentext(cfg["HPO_DIR"] / "genes_to_phenotype.txt"), sep="\t", low_memory=False)
    return set(g2p[g2p.hpo_id.isin(terms)].gene_symbol)


def celltype_programs(cfg):
    """gene -> organoid cell type holding >= PROGRAM_MIN_SHARE of its per-cell-normalised expression (w26-38)"""
    ch = pd.read_csv(cfg["OUT_DIR"] / "chains.tsv.gz", sep="\t", usecols=["chain_id", "gene_key"], low_memory=False)
    pb = sparse.load_npz(cfg["OUT_DIR"] / "pb_lib_celltype.npz").tocsr().astype(np.float64)
    grp = pd.read_csv(cfg["OUT_DIR"] / "pb_lib_celltype_groups.tsv", sep="\t")
    gk = pd.Categorical(ch.gene_key.astype(str))
    Gm = sparse.csr_matrix((np.ones(len(ch)), (np.arange(len(ch)), gk.codes)), shape=(len(ch), len(gk.categories)))
    keep = ~grp["sample"].isin(cfg["STAGES_EXCLUDED_FOR_PROGRAMS"])
    prof = {}
    for ct in cfg["PROGRAM_CELLTYPES"]:
        sel = np.where(keep & (grp.cell_type == ct))[0]
        if len(sel):
            v = np.asarray((pb[sel].sum(0) @ Gm)).ravel(); prof[ct] = v / max(v.sum(), 1) * 1e6
    P = pd.DataFrame(prof, index=gk.categories)
    raw = pd.Series(np.asarray((pb[np.where(keep)[0]].sum(0) @ Gm)).ravel(), index=gk.categories)
    share = P.div(P.sum(1).replace(0, np.nan), axis=0).fillna(0)
    top = share.idxmax(1); val = share.max(1)
    ok = (val >= cfg["PROGRAM_MIN_SHARE"]) & (raw >= cfg["PROGRAM_MIN_UMI"])
    return {f"ORGANOID_PROGRAM_{ct.upper()}": ("CELLTYPE", set(top.index[ok & (top == ct)])) for ct in cfg["PROGRAM_CELLTYPES"]}, top.where(ok)


def collapse(E, cfg):
    """greedy: keep the most significant set, drop later sets whose flagged genes overlap it (Jaccard >= threshold)"""
    out, kept = [], []
    for r in E[E.q_enriched < cfg["FDR"]].itertuples():
        g = set(r.flagged_genes.split(";")) if r.flagged_genes else set()
        if any(len(g & k) / max(len(g | k), 1) >= cfg["JACCARD_COLLAPSE"] for k in kept):
            continue
        kept.append(g); out.append(r.Index)
    return E.loc[out]


def main(cfg=CONFIG):
    res = cfg["RES_DIR"]; res.mkdir(parents=True, exist_ok=True)
    sets = read_gmt(cfg["GMT"])
    gs4 = pd.read_csv(cfg["R4_DIR"] / "retina_gene_status.tsv", sep="\t")
    g5 = pd.read_csv(cfg["R5_DIR"] / "known_isoform_gene_summary.tsv.gz", sep="\t")
    sw = pd.read_csv(cfg["R5_DIR"] / "known_isoform_switches.tsv", sep="\t")
    sym2key = dict(zip(g5.gene, g5.gene_key)); sym2key.update(dict(zip(gs4.gene, gs4.gene_key)))
    key2sym = {v: k for k, v in sym2key.items()}
    ird = ird_symbols(cfg)
    sets["HPO_RETINAL_DYSTROPHY_OR_PIGMENTARY_RETINOPATHY"] = ("HPO", {sym2key[s] for s in ird if s in sym2key})
    prog, top = celltype_programs(cfg); sets.update(prog)
    # universes and flags
    A = gs4.dropna(subset=["gene_key"]).copy(); A["flag"] = (A.n_biased > 0).astype(int)
    A["stratum"] = strata(A.n_testable, A.gene_umi)
    U5 = g5[g5.identifiable & (g5.ret_reads >= cfg["MIN_RET_READS"])].copy()
    s = sw[sw.identifiable_and_covered & (sw.category != "3prime_bias_risk")]
    strict = s[s.category.isin(["internal_switch", "alt_last_exon"]) & (s.longread_verdict != "supports_organoid_top")]
    U5["flag"] = U5.gene_key.isin(s.gene_key).astype(int); U5["flag_strict"] = U5.gene_key.isin(strict.gene_key).astype(int)
    U5["stratum"] = strata(U5.n_chains, U5.ret_reads)
    UC = pd.DataFrame({"gene_key": sorted(set(A.gene_key) | set(U5.gene_key))})
    nA, eA = A.set_index("gene_key").n_testable, A.set_index("gene_key").gene_umi
    nB, eB = U5.set_index("gene_key").n_chains, U5.set_index("gene_key").ret_reads
    UC["flag"] = (UC.gene_key.isin(A.gene_key[A.flag == 1]) | UC.gene_key.isin(s.gene_key)).astype(int)
    UC["stratum"] = strata([nB.get(g, nA.get(g, 1)) for g in UC.gene_key],
                           [eB.get(g, np.nan) if g in eB.index else eA.get(g, 0) for g in UC.gene_key])
    runs = {"A_novel_organoid_biased": (A, "flag"), "B_known_switch": (U5, "flag"),
            "B2_known_switch_strict": (U5, "flag_strict"), "C_combined": (UC, "flag")}
    summ, focus = {}, []
    for nm, (T, fl) in runs.items():
        E = mh(T.gene_key.tolist(), T[fl].to_numpy(), T.stratum.to_numpy(), sets, cfg)
        E["flagged_genes"] = [";".join(sorted(key2sym.get(x, x) for x in v.split(";") if x)) for v in E.flagged_genes]
        E.to_csv(res / f"genesets_{nm}.tsv", sep="\t", index=False)
        Ec = collapse(E, cfg); Ec.to_csv(res / f"genesets_{nm}_collapsed.tsv", sep="\t", index=False)
        F = E[E.gene_set.isin(cfg["FOCUS_SETS"]) | E.gene_set.str.startswith("ORGANOID_PROGRAM_")].assign(analysis=nm)
        focus.append(F)
        summ[nm] = dict(universe=int(len(T)), flagged=int(T[fl].sum()), sets_fdr=int((E.q_enriched < cfg["FDR"]).sum()),
                        sets_fdr_collapsed=int(len(Ec)), depleted_fdr=int((E.q_depleted < cfg["FDR"]).sum()))
        print(f"\n== {nm}: {summ[nm]}")
        print(Ec[["gene_set", "n_genes", "n_flagged", "expected", "mh_odds_ratio", "q_enriched"]].head(20).round(3).to_string(index=False))
    FOC = pd.concat(focus)
    FOC.to_csv(res / "genesets_focus_and_celltype_programs.tsv", sep="\t", index=False)
    pd.Series(top).rename("organoid_program").to_csv(res / "gene_celltype_program.tsv", sep="\t")
    json.dump(summ, open(res / "genesets_summary.json", "w"), indent=1)
    return summ, FOC


if __name__ == "__main__":
    main()
