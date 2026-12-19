"""
nova04_retina.py
================
Step 4 (all19 splice-chain atlas): do the organoid novel splice junctions behave like adult human retina?

Inputs
  OUT_DIR        outputs of steps 0-2 (chains.tsv.gz, chain_structures.tsv.gz, pb_lib_celltype.npz + groups)
  RV_DIR         retina validation folder (recount3 junction counts in 43 adult neural-retina bulk libraries,
                 3 studies; per-junction / per-chain evidence tables)
  GMT            gene sets keyed by Ensembl gene id (MSigDB 7.5.1 GO BP/CC/MF, Reactome, KEGG)
  HPO_DIR        hp.obo, genes_to_phenotype.txt, phenotype.hpoa (HPO release; inherited retinal disease genes)

What it does
  1. Organoid junction UMIs per library x cell type (chain pseudobulk x junction incidence).
  2. Junction usage (PSI) of every novel junction against its annotated shared-site partner, in retina and in
     organoids: pooled, per stage, and composition-matched to adult retina (cell-type weights, per-cell rates).
     The same for annotated alternative pairs (two annotated junctions sharing a site) as the baseline.
  3. Fidelity: PSI correlation novel vs annotated; retina detection vs organoid expression, novel vs annotated.
  4. Per-junction retina class
       organoid_biased     retina PSI significantly < PSI_ref / BIAS_FOLD (one-sided binomial, BH q < FDR),
                           PSI_ref = min(composition-matched PSI, adult-organoid PSI)  -> not explained by
                           cell composition or by developmental stage
       early_only          not organoid_biased vs PSI_ref, but would be vs early-organoid PSI
       retina_supported    retina PSI >= PSI_ref / 2
       reduced             testable, in between
       untestable_*        shared-site partner not covered in retina / too few organoid UMIs / no partner
  5. Chains and genes: a chain is organoid_biased when any of its novel junctions is; genes likewise.
  6. Gene-set enrichment of organoid-biased genes among genes with >= 1 testable novel junction
     (Mantel-Haenszel, strata = number of testable junctions x organoid expression quartile).
  7. Inherited retinal disease genes (HPO 'Retinal dystrophy' or 'Pigmentary retinopathy' and descendants)
     with organoid-biased or retina-supported novel junctions.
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
    "OUT_DIR": Path(os.environ.get("OUT_DIR", ROOT / "novel_isoforms_all19")),   # inputs: steps 0-2 of the novel-isoform atlas
    "RES_DIR": Path(os.environ.get("RES_DIR", HERE / "results")),               # outputs of this step
    "RV_DIR": Path(os.environ.get("RV_DIR", f"{_FLIGHTSEQ_DATA}/all19_retina_validation")),
    "GMT": Path(os.environ.get("GMT", Path(_FLIGHTSEQ_DATA) / "fig5/resources/msigdb_7.5.1_go_reactome_kegg_ensembl.gmt.gz")),
    "HPO_DIR": Path(os.environ.get("HPO_DIR", Path(_FLIGHTSEQ_DATA) / "fig5/resources/hpo")),
    "STAGES": {
        "early": ["BD174a", "BD180c", "BD201c"],
        "adult": ["BD132", "BD176c", "BD178b", "BD209c"],
    },                                            # everything else (minus EXCLUDE_LIBS) = intermediate
    "EXCLUDE_LIBS": ["BD180c_ribodepleted"],
    # adult neural retina composition (approx. fractions of cells; Rods dominate bulk retina)
    "MATCH_WEIGHTS": {"Rod_photoreceptors": 0.70, "Cone_photoreceptors": 0.04, "Bipolar_cells": 0.10,
                      "Muller_glia": 0.07, "Amacrine_cells": 0.07, "Horizontal_cells": 0.01},
    "MATCH_STAGES": ["intermediate", "adult"],
    "MIN_COV": 20,             # reads/UMIs at the junction pair (novel + partner) to estimate PSI
    "MIN_PSI_REF": 0.05,       # organoid PSI needed for a junction to be testable for depletion
    "BIAS_FOLD": 4,
    "SUPPORT_FOLD": 2,
    "FDR": 0.05,
    "STUDY_MIN_COV": 10,
    "SR_READS": 3,             # retina detection = >= SR_READS reads in one library, in >= 2 studies
    "IRD_TERMS": ["HP:0000556", "HP:0000580"],   # Retinal dystrophy, Pigmentary retinopathy (+ descendants)
    "GS_MIN": 5, "GS_MAX": 1500,
    "FOCUS_SETS": [
        "GOCC_CILIUM", "GOBP_CILIUM_ASSEMBLY", "GOBP_CILIUM_ORGANIZATION", "GOCC_CILIARY_BASAL_BODY",
        "GOCC_CILIARY_TRANSITION_ZONE", "GOCC_AXONEME", "GOCC_CILIARY_TIP", "GOCC_BBSOME",
        "REACTOME_INTRAFLAGELLAR_TRANSPORT", "GOCC_PHOTORECEPTOR_CONNECTING_CILIUM",
        "GOCC_PHOTORECEPTOR_OUTER_SEGMENT", "GOCC_PHOTORECEPTOR_INNER_SEGMENT", "GOCC_CENTROSOME",
        "GOBP_DETECTION_OF_LIGHT_STIMULUS", "GOCC_PHOTORECEPTOR_RIBBON_SYNAPSE", "GOCC_SYNAPSE",
        "GOBP_MRNA_SPLICING_VIA_SPLICEOSOME", "GOBP_CELL_CYCLE", "GOCC_MITOCHONDRION",
    ],
}
# ============================================================================

import collections
import json
import re
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse, stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nova_classify import parse_structures, introns  # noqa: E402

PAT = re.compile(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)")


def log(*a):
    print(*a, flush=True)


def jkey(s):
    """retina 'chr:start-end(strand)' (1-based intron) -> (chrom, strand, a, b) with a = last exon base"""
    m = PAT.match(s)
    c, a, b, st = m.groups()
    return (c, st, int(a) - 1, int(b))


def bh(p):
    p = np.asarray(p, float); q = np.full(len(p), np.nan); ok = ~np.isnan(p)
    if ok.sum():
        pp = p[ok]; o = np.argsort(pp); r = pp[o] * ok.sum() / np.arange(1, ok.sum() + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]; qq = np.empty_like(r); qq[o] = np.minimum(r, 1); q[ok] = qq
    return q


def psi(n, c, min_cov):
    n = np.asarray(n, float); c = np.asarray(c, float); t = n + c
    return np.where(t >= min_cov, n / np.maximum(t, 1e-12), np.nan)


def spearman(x, y):
    ok = ~(np.isnan(x) | np.isnan(y))
    return (float(stats.spearmanr(x[ok], y[ok])[0]) if ok.sum() > 10 else np.nan), int(ok.sum())


# ----------------------------------------------------------------------------- inputs
def load_retina(cfg):
    rv = cfg["RV_DIR"]
    J = pd.read_csv(rv / "all19_novel_junctions_retina_evidence.tsv.gz", sep="\t", low_memory=False)
    J["k"] = J.junction.map(jkey)
    J["ck"] = J.shared_site_annotated_control.map(lambda s: jkey(s) if isinstance(s, str) else None)
    cnt = pd.read_csv(rv / "all19_junction_counts_by_retina_library.tsv.gz", sep="\t", low_memory=False)
    cnt["k"] = list(zip(cnt.chrom, cnt.strand, cnt.intron_start_1based - 1, cnt.intron_end_1based))
    libs = pd.read_csv(rv / "retina_libraries.tsv", sep="\t")
    rl = [c for c in cnt.columns if c.startswith("SRR")]
    study = dict(zip(libs.external_id.astype(str), libs.project.astype(str)))
    R = cnt.set_index("k")[rl].astype(float)
    R = R.groupby(level=0).max()
    C = pd.read_csv(rv / "all19_chains_retina_evidence.tsv.gz", sep="\t", low_memory=False)
    return J, R, study, C


def organoid_junctions(cfg, keys):
    out = cfg["OUT_DIR"]
    ch = pd.read_csv(out / "chains.tsv.gz", sep="\t", low_memory=False)
    pb = sparse.load_npz(out / "pb_lib_celltype.npz").tocsr()
    grp = pd.read_csv(out / "pb_lib_celltype_groups.tsv", sep="\t")
    st = pd.read_csv(out / "chain_structures.tsv.gz", sep="\t")
    structs = parse_structures(st)
    jidx = {k: i for i, k in enumerate(keys)}
    rows, cols = [], []
    for ci, cid in enumerate(ch.chain_id):
        s = structs.get(cid)
        if s is None:
            continue
        c, strand, ex = s
        for a, b in introns(ex):
            i = jidx.get((c, strand, a, b))
            if i is not None:
                rows.append(i); cols.append(ci)
    M = sparse.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=(len(keys), len(ch)))
    GJ = (pb @ M.T).T.tocsr()                       # junction x (lib|cell_type) UMIs
    annotated = set()
    ann_chain = ch.chain_class.isin(["gencode", "shared"]).to_numpy()
    for cid in ch.chain_id[ann_chain]:
        s = structs.get(cid)
        if s is not None:
            c, strand, ex = s
            annotated.update((c, strand, a, b) for a, b in introns(ex))
    return GJ, grp, annotated


def organoid_tables(cfg, GJ, grp, keys):
    stage_of = {l: s for s, ls in cfg["STAGES"].items() for l in ls}
    grp = grp.copy()
    grp["stage"] = [stage_of.get(s, "intermediate") for s in grp["sample"]]
    keep = ~grp["sample"].isin(cfg["EXCLUDE_LIBS"]).to_numpy()
    cols = {}
    cols["org_all"] = np.asarray(GJ[:, np.where(keep)[0]].sum(1)).ravel()
    for s in ["early", "intermediate", "adult"]:
        sel = np.where(keep & (grp.stage == s).to_numpy())[0]
        cols[f"org_{s}"] = np.asarray(GJ[:, sel].sum(1)).ravel()
    # composition-matched: per-cell rate per cell type, weighted
    mt = np.zeros(GJ.shape[0])
    for ct, w in cfg["MATCH_WEIGHTS"].items():
        sel = np.where(keep & grp.stage.isin(cfg["MATCH_STAGES"]).to_numpy() & (grp.cell_type == ct).to_numpy())[0]
        if len(sel):
            ncell = grp.n_cells.to_numpy()[sel].sum()
            mt += w * np.asarray(GJ[:, sel].sum(1)).ravel() / max(ncell, 1)
    cols["org_match_rate"] = mt
    # libraries observed (>= 1 UMI)
    libs = [l for l in grp["sample"].unique() if l not in cfg["EXCLUDE_LIBS"]]
    L = sparse.csr_matrix((np.ones(keep.sum()), (pd.Index(libs).get_indexer(grp["sample"][keep]), np.where(keep)[0])),
                          shape=(len(libs), len(grp)))
    lib_umis = (GJ @ L.T).toarray()
    cols["org_libs"] = (lib_umis > 0).sum(1)
    O = pd.DataFrame(cols, index=pd.MultiIndex.from_tuples(keys))
    cellsum = {ct: grp.n_cells[keep & grp.stage.isin(cfg["MATCH_STAGES"]) & (grp.cell_type == ct)].sum()
               for ct in cfg["MATCH_WEIGHTS"]}
    return O, cellsum


def retina_tables(R, study, keys, cfg):
    Rk = R.reindex(pd.MultiIndex.from_tuples(keys)).fillna(0)
    out = pd.DataFrame(index=Rk.index)
    out["ret_all"] = Rk.sum(axis=1).to_numpy()
    studies = sorted(set(study.values()))
    det = np.zeros(len(Rk), int)
    for s in studies:
        cs = [c for c in Rk.columns if study.get(c) == s]
        out[f"ret_{s}"] = Rk[cs].sum(axis=1).to_numpy()
        det += (Rk[cs] >= cfg["SR_READS"]).any(axis=1).to_numpy()
    out["ret_studies_detected"] = det
    return out, studies


# ----------------------------------------------------------------------------- pairs
def pair_table(pairs, O, RT, studies, cfg):
    """pairs: DataFrame with k (junction) and ck (partner); adds PSI columns"""
    mc = cfg["MIN_COV"]
    P = pairs.copy()
    a = O.reindex(pd.MultiIndex.from_tuples(P.k.tolist())); b = O.reindex(pd.MultiIndex.from_tuples(P.ck.tolist()))
    ra = RT.reindex(pd.MultiIndex.from_tuples(P.k.tolist())); rb = RT.reindex(pd.MultiIndex.from_tuples(P.ck.tolist()))
    for s in ["all", "early", "intermediate", "adult"]:
        P[f"org_n_{s}"] = a[f"org_{s}"].to_numpy(); P[f"org_c_{s}"] = b[f"org_{s}"].to_numpy()
        P[f"psi_org_{s}"] = psi(P[f"org_n_{s}"], P[f"org_c_{s}"], mc)
    rn, rc = a.org_match_rate.to_numpy(), b.org_match_rate.to_numpy()
    P["psi_match"] = np.where((P.org_n_intermediate + P.org_c_intermediate + P.org_n_adult + P.org_c_adult) >= mc,
                              rn / np.maximum(rn + rc, 1e-12), np.nan)
    P["ret_n"] = ra.ret_all.to_numpy(); P["ret_c"] = rb.ret_all.to_numpy()
    P["psi_ret"] = psi(P.ret_n, P.ret_c, mc)
    for s in studies:
        P[f"psi_ret_{s}"] = psi(ra[f"ret_{s}"].to_numpy(), rb[f"ret_{s}"].to_numpy(), cfg["STUDY_MIN_COV"])
    P["ret_studies_detected"] = ra.ret_studies_detected.to_numpy()
    return P


def annotated_pairs(O, annotated, RT):
    """each annotated junction paired with the most used annotated junction that shares one of its sites"""
    ann = [k for k in O.index if k in annotated]
    tot = O.org_all
    by_site = collections.defaultdict(list)
    for k in ann:
        c, s, a, b = k
        by_site[(c, s, "a", a)].append(k); by_site[(c, s, "b", b)].append(k)
    rows = []
    for site, ks in by_site.items():
        if len(ks) < 2:
            continue
        major = max(ks, key=lambda x: tot.get(x, 0))
        for k in ks:
            if k != major:
                rows.append((k, major))
    P = pd.DataFrame(rows, columns=["k", "ck"]).drop_duplicates("k")
    return P


# ----------------------------------------------------------------------------- classification
def classify_junctions(P, studies, cfg):
    f, mc = cfg["BIAS_FOLD"], cfg["MIN_COV"]
    ref = np.fmin(P.psi_match.to_numpy(), P.psi_org_adult.to_numpy())
    ref = np.where(np.isnan(P.psi_org_adult), np.nan, ref)
    P["psi_ref"] = ref
    N = (P.ret_n + P.ret_c).to_numpy()
    testable = (N >= mc) & ~np.isnan(ref) & (ref >= cfg["MIN_PSI_REF"])
    p = np.full(len(P), np.nan)
    p[testable] = stats.binom.cdf(P.ret_n.to_numpy()[testable], N[testable], ref[testable] / f)
    P["p_bias"] = p; P["q_bias"] = bh(p)
    # early-organoid comparison (developmental isoforms)
    pe = P.psi_org_early.to_numpy()
    te = (N >= mc) & ~np.isnan(pe) & (pe >= cfg["MIN_PSI_REF"])
    p2 = np.full(len(P), np.nan)
    p2[te] = stats.binom.cdf(P.ret_n.to_numpy()[te], N[te], pe[te] / f)
    P["q_bias_early"] = bh(p2)
    pr = P.psi_ret.to_numpy()
    # per-study consistency of the depletion
    n_ok = np.zeros(len(P), int); n_cov = np.zeros(len(P), int)
    for s in studies:
        v = P[f"psi_ret_{s}"].to_numpy(); cov = ~np.isnan(v)
        n_cov += cov; n_ok += cov & (v < ref / f)
    P["bias_studies"] = n_ok; P["covered_studies"] = n_cov
    cls = np.full(len(P), "untestable_no_partner", dtype=object)
    has_partner = P.ck.notna().to_numpy()
    cls[has_partner & (N < mc)] = "untestable_retina_coverage"
    cls[has_partner & (N >= mc) & (np.isnan(ref) | (ref < cfg["MIN_PSI_REF"]))] = "untestable_low_organoid_psi"
    biased = testable & (P.q_bias.to_numpy() < cfg["FDR"]) & (pr < ref / f)
    supported = testable & (pr >= ref / cfg["SUPPORT_FOLD"])
    cls[testable] = "reduced"
    cls[supported] = "retina_supported"
    cls[biased] = "organoid_biased"
    early = (~testable | ~biased) & te & (P.q_bias_early.to_numpy() < cfg["FDR"]) & (pr < pe / f) & ~biased
    cls[early & (cls != "retina_supported")] = "early_only"
    P["retina_class"] = cls
    P["log2_ret_over_org"] = np.log2((pr + 1e-3) / (ref + 1e-3))
    return P


# ----------------------------------------------------------------------------- gene sets
def resolve(path):
    """path or path.gz"""
    path = Path(path)
    if path.exists():
        return path
    gz = path.with_name(path.name + ".gz")
    if gz.exists():
        return gz
    raise FileNotFoundError(path)


def opentext(path):
    import gzip
    p = resolve(path)
    return gzip.open(p, "rt") if p.suffix == ".gz" else open(p)


def read_gmt(path):
    sets = {}
    for line in opentext(path):
        x = line.rstrip("\n").split("\t")
        sets[x[0]] = (x[1], set(x[2:]))
    return sets


def mh_enrichment(genes, flag, strata, sets, cfg):
    """Mantel-Haenszel test of set membership vs flag across strata (vectorised over sets)"""
    g_index = {g: i for i, g in enumerate(genes)}
    names, cats, cols = [], [], []
    for n, (cat, s) in sets.items():
        idx = [g_index[g] for g in s if g in g_index]
        if cfg["GS_MIN"] <= len(idx) <= cfg["GS_MAX"]:
            names.append(n); cats.append(cat); cols.append(idx)
    rows = np.concatenate([np.array(c, int) for c in cols]); colid = np.repeat(np.arange(len(cols)), [len(c) for c in cols])
    Mem = sparse.csr_matrix((np.ones(len(rows)), (rows, colid)), shape=(len(genes), len(cols)))
    flag = np.asarray(flag, float)
    A = np.zeros(len(cols)); E = np.zeros(len(cols)); V = np.zeros(len(cols)); num = np.zeros(len(cols)); den = np.zeros(len(cols))
    for s in np.unique(strata):
        sel = strata == s
        Ns = sel.sum()
        if Ns < 2:
            continue
        m1 = flag[sel].sum()
        Ms = Mem[sel]
        n1 = np.asarray(Ms.sum(0)).ravel()
        a = Ms.T @ flag[sel]
        b = n1 - a; c = m1 - a; d = Ns - n1 - c
        A += a; E += n1 * m1 / Ns
        V += n1 * (Ns - n1) * m1 * (Ns - m1) / (Ns ** 2 * (Ns - 1))
        num += a * d / Ns; den += b * c / Ns
    z = (A - E) / np.sqrt(np.maximum(V, 1e-12))
    p_enr = stats.norm.sf(z); p_dep = stats.norm.cdf(z)
    n_in = np.asarray(Mem.sum(0)).ravel()
    res = pd.DataFrame(dict(gene_set=names, collection=cats, n_genes=n_in, n_flagged=A, expected=E,
                            mh_odds_ratio=num / np.maximum(den, 1e-12), z=z, p_enriched=p_enr, p_depleted=p_dep))
    res["q_enriched"] = bh(res.p_enriched); res["q_depleted"] = bh(res.p_depleted)
    flagged = np.asarray(genes)[flag > 0]
    fl = set(flagged)
    res["flagged_genes"] = [";".join(sorted(genes[i] for i in c if genes[i] in fl)) for c in cols]
    return res.sort_values("p_enriched")


def ird_genes(cfg):
    hd = cfg["HPO_DIR"]
    par = collections.defaultdict(set); cur = None
    for l in opentext(hd / "hp.obo"):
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
    terms = set()
    for t in cfg["IRD_TERMS"]:
        st = [t]; terms.add(t)
        while st:
            x = st.pop()
            for c in kids[x]:
                if c not in terms:
                    terms.add(c); st.append(c)
    g2p = pd.read_csv(resolve(hd / "genes_to_phenotype.txt"), sep="\t", low_memory=False)
    hit = g2p[g2p.hpo_id.isin(terms)]
    ph = pd.read_csv(resolve(hd / "phenotype.hpoa"), sep="\t", comment="#", low_memory=False)
    dname = dict(zip(ph.database_id, ph.disease_name))
    dis = hit.groupby("gene_symbol").disease_id.apply(lambda s: sorted(set(s)))
    out = {g: "; ".join(sorted({dname.get(d, d) for d in ds})[:4]) for g, ds in dis.items()}
    log(f"  IRD genes (HPO {', '.join(cfg['IRD_TERMS'])} + descendants): {len(out):,}")
    return out


# ----------------------------------------------------------------------------- main
def main(cfg=CONFIG):
    t0 = time.time()
    res = cfg["RES_DIR"]; res.mkdir(parents=True, exist_ok=True)
    J, R, study, C = load_retina(cfg)
    keys = sorted(set(J.k) | set(J.ck.dropna()) | set(R.index))
    log(f"novel junction rows {len(J):,}; junctions considered {len(keys):,}")
    GJ, grp, annotated = organoid_junctions(cfg, keys)
    O, cellsum = organoid_tables(cfg, GJ, grp, keys)
    RT, studies = retina_tables(R, study, keys, cfg)
    log(f"organoid / retina junction tables ({time.time() - t0:.0f}s); matched cell counts {cellsum}")

    # ---- novel pairs
    ev = J.drop_duplicates("k")[["k", "ck", "gene", "junction", "atlas_junction_type", "atlas_motif",
                                 "retina_status", "shared_site_annotated_control"]]
    P = pair_table(ev.reset_index(drop=True), O, RT, studies, cfg)
    P = classify_junctions(P, studies, cfg)
    novel_keys = set(J.k)
    # ---- annotated baseline pairs
    A = annotated_pairs(O, annotated - novel_keys, RT)
    A = pair_table(A, O, RT, studies, cfg)
    A = classify_junctions(A, studies, cfg)          # same rules, annotated baseline

    # ---- fidelity summary
    S = {}
    for name, T in [("novel", P), ("annotated", A)]:
        r, n = spearman(T.psi_org_all.to_numpy(), T.psi_ret.to_numpy())
        rm, nm = spearman(T.psi_match.to_numpy(), T.psi_ret.to_numpy())
        S[f"{name}_psi_spearman"] = dict(pooled=r, n=n, matched=rm, n_matched=nm)
        for s in ["early", "intermediate", "adult"]:
            S[f"{name}_psi_spearman"][s] = spearman(T[f"psi_org_{s}"].to_numpy(), T.psi_ret.to_numpy())[0]
        band = (T.psi_org_all >= 0.02) & (T.psi_org_all <= 0.5)
        S[f"{name}_psi_spearman"]["band_0.02_0.5"] = spearman(T.psi_org_all[band].to_numpy(), T.psi_ret[band].to_numpy())
        ok = ~(T.psi_org_all.isna() | T.psi_ret.isna())
        bins = pd.cut(T.psi_org_all[ok], [0, .02, .05, .1, .2, .3, .5, .7, .9, 1.0001], right=False)
        S[f"{name}_ret_psi_by_org_psi"] = {str(b): round(float(v), 3) for b, v in T.psi_ret[ok].groupby(bins, observed=True).median().items()}
    S["novel_psi_spearman_by_type"] = {t: spearman(d.psi_org_all.to_numpy(), d.psi_ret.to_numpy())
                                       for t, d in P.groupby("atlas_junction_type")}
    # detection calibration (all junctions in the retina count table)
    D = pd.DataFrame(dict(org=O.org_all.to_numpy(), det=(RT.ret_studies_detected >= 2).to_numpy()), index=O.index)
    D["kind"] = np.where([k in novel_keys for k in D.index], "novel",
                         np.where([k in annotated for k in D.index], "annotated", "other"))
    D = D[D.kind != "other"]
    D["bin"] = pd.cut(D.org, [20, 50, 100, 300, 1000, np.inf], right=False)
    cal = D.dropna(subset=["bin"]).groupby(["bin", "kind"], observed=True).det.agg(["mean", "size"]).unstack()
    S["detection_by_organoid_umis"] = {str(b): {k: [round(float(cal.loc[b, ("mean", k)]), 3), int(cal.loc[b, ("size", k)])]
                                                 for k in ["novel", "annotated"]} for b in cal.index}
    S["novel_junction_classes"] = P.retina_class.value_counts().to_dict()
    S["annotated_junction_classes"] = A.retina_class.value_counts().to_dict()
    S["novel_junction_classes_by_type"] = pd.crosstab(P.atlas_junction_type, P.retina_class).to_dict(orient="index")

    # ---- chains
    jcls = dict(zip(P.k, P.retina_class))
    jx = J[["chain_id", "k"]].copy(); jx["cls"] = jx.k.map(jcls)
    order = {"organoid_biased": 0, "early_only": 1, "reduced": 2, "retina_supported": 3}

    def chain_status(cl):
        cl = list(cl)
        t = [c for c in cl if c in order]
        if not t:
            return "untestable"
        if "organoid_biased" in t:
            return "organoid_biased"
        if all(c == "retina_supported" for c in t) and len(t) == len(cl):
            return "retina_supported"
        if "early_only" in t:
            return "early_only"
        if "retina_supported" in t and "reduced" not in t:
            return "partly_supported"
        return "reduced"

    cs = jx.groupby("chain_id").cls.apply(chain_status).rename("retina_chain_class")
    jj = J[["chain_id", "junction", "k"]].merge(P[["k", "retina_class", "psi_ref", "psi_ret", "psi_org_early",
                                                     "psi_org_adult"]], on="k", how="left")
    worst = jj.assign(o=jj.retina_class.map(order).fillna(9)).sort_values(["chain_id", "o", "psi_ref"],
                                                                         ascending=[True, True, False]).drop_duplicates("chain_id")
    keepc = ["chain_id", "associated_gene", "gene_key", "umi", "share_all", "early::share", "intermediate::share",
             "adult::share", "confidence", "primary_event", "event_type", "event_novelty", "event_detail",
             "microexon", "frame_preserving",
             "celltype_specific", "celltype_dpsi", "stage_shift_celltype", "stage_shift_dpsi", "stage_shift_up_in",
             "n_stages_reproducible", "splice_test", "diagnostic_path_coobserved_studies_ge3"]
    CH = C[[c for c in keepc if c in C.columns]].merge(cs, left_on="chain_id", right_index=True, how="left")
    kn = CH.splice_test.eq("known_junction_path") & CH.retina_chain_class.isna()
    CH.loc[kn, "retina_chain_class"] = np.where(CH.loc[kn, "diagnostic_path_coobserved_studies_ge3"].fillna(0) >= 2,
                                                "known_path_coobserved", "known_path_not_coobserved")
    CH["retina_chain_class"] = CH.retina_chain_class.fillna("untestable")
    CH = CH.merge(worst[["chain_id", "junction", "retina_class", "psi_ref", "psi_ret", "psi_org_early", "psi_org_adult"]]
                  .rename(columns={"junction": "key_junction", "retina_class": "key_junction_class"}),
                  on="chain_id", how="left")
    names_f = next((p for p in [res / "chain_names.tsv", cfg["OUT_DIR"] / "chain_names.tsv"] if p.exists()), res / "chain_names.tsv")           # nova_names.py (GENE_NIC1-style names)
    names = pd.read_csv(names_f, sep="\t").set_index("chain_id").chain_name if names_f.exists() else pd.Series(dtype=str)
    CH.insert(1, "chain_name", CH.chain_id.map(names))
    S["chain_classes"] = CH.retina_chain_class.value_counts().to_dict()
    S["chain_classes_high_conf"] = CH[CH.confidence.eq("high")].retina_chain_class.value_counts().to_dict()
    S["chain_classes_by_event"] = pd.crosstab(CH.event_type, CH.retina_chain_class).to_dict(orient="index")

    # ---- genes
    gk = C.drop_duplicates("associated_gene").set_index("associated_gene").gene_key
    gene_expr = C.drop_duplicates("associated_gene").set_index("associated_gene").gene_umi
    P["gene_key"] = P.gene.map(gk)
    T = P[P.retina_class.isin(list(order))]
    G = T.groupby("gene").agg(gene_key=("gene_key", "first"), n_testable=("k", "size"),
                              n_biased=("retina_class", lambda s: (s == "organoid_biased").sum()),
                              n_supported=("retina_class", lambda s: (s == "retina_supported").sum()),
                              n_early_only=("retina_class", lambda s: (s == "early_only").sum()),
                              max_psi_ref_biased=("psi_ref", "max"))
    G["max_psi_ref_biased"] = T[T.retina_class == "organoid_biased"].groupby("gene").psi_ref.max().reindex(G.index)
    G["gene_umi"] = gene_expr.reindex(G.index).to_numpy()
    G["biased"] = (G.n_biased > 0).astype(int)
    G = G.reset_index()
    nb = pd.cut(G.n_testable, [0, 1, 2, 4, 8, np.inf], labels=False)
    eq = pd.qcut(G.gene_umi.rank(method="first"), 4, labels=False)
    G["stratum"] = (nb * 4 + eq).astype(int)
    S["genes_testable"] = int(len(G)); S["genes_biased"] = int(G.biased.sum())

    sets = read_gmt(cfg["GMT"])
    E = mh_enrichment(G.gene_key.fillna("").tolist(), G.biased.to_numpy(), G.stratum.to_numpy(), sets, cfg)
    sym = dict(zip(G.gene_key, G.gene))
    E["flagged_genes"] = [";".join(sorted(sym.get(x, x) for x in s.split(";") if x)) for s in E.flagged_genes]
    # junction-level rates for the focus sets
    jrate = []
    for name in cfg["FOCUS_SETS"]:
        if name not in sets:
            continue
        mem = T.gene_key.isin(sets[name][1])
        jrate.append(dict(gene_set=name, junctions=int(mem.sum()),
                          frac_biased=float((T.retina_class[mem] == "organoid_biased").mean()) if mem.any() else np.nan,
                          frac_biased_rest=float((T.retina_class[~mem] == "organoid_biased").mean()),
                          frac_supported=float((T.retina_class[mem] == "retina_supported").mean()) if mem.any() else np.nan,
                          frac_supported_rest=float((T.retina_class[~mem] == "retina_supported").mean())))
    FJ = pd.DataFrame(jrate).merge(E[["gene_set", "n_genes", "n_flagged", "expected", "mh_odds_ratio", "p_enriched",
                                      "q_enriched", "p_depleted", "flagged_genes"]], on="gene_set", how="left")

    # ---- IRD genes
    ird = ird_genes(cfg)
    T2 = P[P.gene.isin(ird.keys())].copy()
    top_chain = jj.merge(CH[["chain_id", "umi", "confidence", "primary_event", "event_detail",
                             "celltype_specific", "share_all", "adult::share"]], on="chain_id")
    top_chain = top_chain.sort_values("umi", ascending=False).drop_duplicates("k")
    T2 = T2.merge(top_chain[["k", "chain_id", "umi", "confidence", "primary_event", "event_detail",
                             "celltype_specific", "share_all", "adult::share"]], on="k", how="left")
    T2["disease"] = T2.gene.map(ird)
    T2["chain_name"] = T2.chain_id.map(names)
    IRD = T2[["gene", "chain_name", "disease", "junction", "atlas_junction_type", "retina_class", "psi_org_early", "psi_org_intermediate",
              "psi_org_adult", "psi_match", "psi_ref", "psi_ret", "ret_n", "ret_c", "org_n_all", "bias_studies",
              "covered_studies", "q_bias", "chain_id", "umi", "confidence", "primary_event", "event_detail",
              "celltype_specific", "share_all", "adult::share"]]
    IRD = IRD.sort_values(["retina_class", "psi_ref"], ascending=[True, False])
    S["ird_genes_with_novel_junctions"] = int(T2.gene.nunique())
    S["ird_junction_classes"] = T2.retina_class.value_counts().to_dict()
    S["ird_genes_biased"] = sorted(T2[T2.retina_class == "organoid_biased"].gene.unique().tolist())
    S["ird_genes_biased_psi10"] = sorted(T2[(T2.retina_class == "organoid_biased") & (T2.psi_ref >= 0.1)].gene.unique().tolist())
    S["ird_genes_supported_psi10"] = sorted(T2[(T2.retina_class == "retina_supported") & (T2.psi_ref >= 0.1)].gene.unique().tolist())
    ird_bg = G.gene.isin(ird.keys())
    S["ird_gene_bias_fisher"] = list(map(float, stats.fisher_exact(pd.crosstab(ird_bg, G.biased).to_numpy())))

    # ---- write
    pcols = ["gene", "gene_key", "junction", "shared_site_annotated_control", "atlas_junction_type", "atlas_motif",
             "retina_status", "retina_class", "org_n_all", "org_c_all", "psi_org_all", "psi_org_early",
             "psi_org_intermediate", "psi_org_adult", "psi_match", "psi_ref", "ret_n", "ret_c", "psi_ret"] + \
            [f"psi_ret_{s}" for s in studies] + ["ret_studies_detected", "bias_studies", "covered_studies", "p_bias",
                                                 "q_bias", "q_bias_early", "log2_ret_over_org"]
    P[pcols].to_csv(res / "retina_novel_junction_fidelity.tsv.gz", sep="\t", index=False)
    A.assign(junction=[f"{k[0]}:{k[2] + 1}-{k[3]}({k[1]})" for k in A.k],
             partner=[f"{k[0]}:{k[2] + 1}-{k[3]}({k[1]})" for k in A.ck]).drop(columns=["k", "ck"]) \
        .to_csv(res / "retina_annotated_pair_baseline.tsv.gz", sep="\t", index=False)
    CH.to_csv(res / "retina_chain_status.tsv.gz", sep="\t", index=False)
    G.drop(columns=["stratum"]).to_csv(res / "retina_gene_status.tsv", sep="\t", index=False)
    E.to_csv(res / "retina_geneset_enrichment.tsv", sep="\t", index=False)
    FJ.to_csv(res / "retina_focus_sets.tsv", sep="\t", index=False)
    IRD.to_csv(res / "retina_ird_genes.tsv", sep="\t", index=False)
    D.reset_index(drop=True).to_csv(res / "retina_detection_calibration.tsv.gz", sep="\t", index=False)
    json.dump(S, open(res / "retina_summary.json", "w"), indent=1, default=str)
    log(json.dumps({k: S[k] for k in ["novel_psi_spearman", "annotated_psi_spearman", "novel_junction_classes",
                                      "chain_classes", "genes_testable", "genes_biased"]}, indent=1, default=str))
    log(f"done ({time.time() - t0:.0f}s) -> {res}")
    return P, A, CH, G, E, FJ, IRD, S


if __name__ == "__main__":
    main()
