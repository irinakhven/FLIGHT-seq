"""
nova05_known_isoforms.py
========================
Step 5 (all19 splice-chain atlas): do organoids use the same KNOWN isoforms as adult human retina?

No long reads exist for our retina samples, so isoform shares in retina are estimated from junction reads alone
(recount3, the same 43 adult neural-retina bulk libraries as nova04), and checked against an independent long-read
retina dataset (Riepe et al. 2024, PacBio Iso-Seq of 3 donors, IsoQuant transcript models + counts, Zenodo 10371395).

Inputs
  OUT_DIR        steps 0-1 of the novel-isoform atlas: chains.tsv.gz, chain_structures.tsv.gz,
                 pb_lib_celltype.npz, pb_lib_celltype_groups.tsv
  RECOUNT_DIR    recount3 junction matrices (sra.junctions.<SRP>.ALL.{RR,MM,ID}.gz)
  RETINA_LIBS    retina_libraries.tsv (43 libraries: project, external_id, matrix_col)
  RIEPE_GTF / RIEPE_COUNTS   IsoQuant transcript models and grouped counts (s1-s3) of Riepe et al. 2024

What it does
  1. Junction clusters: junctions of candidate chains within SHIFT_NT on both ends are one junction (the organoid
     catalogue merges models within 5 nt, so smaller shifts are not resolvable on the organoid side). Retina and
     Riepe junctions are mapped to the nearest cluster member within SHIFT_NT.
  2. Candidate isoforms per gene = splice chains (cluster level) of GENCODE + organoid chains (gencode, shared,
     fc_FSM, fc_ISM, fc_NIC, fc_NNC; fc chains need >= MIN_FC_UMI organoid UMIs). Chains identical after
     clustering are merged.
  3. Fragments: a GENCODE-only or fc_ISM chain whose junction chain is a contiguous strict sub-chain of an
     organoid-supported chain (shared / fc_FSM / fc_NIC / fc_NNC) is a fragment. Its organoid UMIs (FSM-exact
     matches of truncated reads) are given to its supported super-chains in proportion to their UMIs, and it is
     not a retina candidate.
  4. Organoid shares: composition-matched to adult retina (same weights as nova04, w26-38 libraries).
  5. Retina shares: Poisson junction-mixture EM (exposure = junctions per chain), pooled and per study.
     Identifiability: the same EM on organoid junction counts derived from the organoid shares must recover the
     organoid top chain and its share within IDENT_TOL.
  6. Dominant isoform per gene; switch = organoid top >= TOP_MIN, retina top >= TOP_MIN, organoid top <= OLD_MAX
     in retina, retina top = top in >= MIN_STUDIES studies.
     Switch type from the junction chains ordered 5'->3': differences confined to the 5' end = alt_first_exon,
     3' end = alt_last_exon, otherwise internal; retina top a junction subset of the organoid top =
     3prime_bias_risk. Evidence: best shared-site junction pair (retina-top-only vs organoid-top-only junction),
     retina PSI - organoid PSI >= LOCAL_DPSI with >= MIN_PAIR_READS reads.
  7. Riepe long-read check: IsoQuant models matched to candidate chains by cluster-level junction chain; per gene
     long-read top chain; for switches, long-read shares of the organoid top and the retina top.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from pathlib import Path

ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
HERE = Path(os.environ.get("ANALYSIS_DIR", ROOT / "organoid_vs_retina_all19"))
RV = Path(os.environ["RV_BASE"]) if "RV_BASE" in os.environ else None
RECOUNT_DIR = RV / "work/retina_shortread_validation/recount3" if RV else Path(_FLIGHTSEQ_DATA) / "retina_shortread_validation/recount3"
RV_DIR = RV / "outputs/all19_retina_validation" if RV else Path(_FLIGHTSEQ_DATA) / "all19_retina_validation"
# ============================== CONFIG ======================================
CONFIG = {
    "OUT_DIR": Path(os.environ.get("OUT_DIR", ROOT / "novel_isoforms_all19")),
    "RES_DIR": Path(os.environ.get("RES_DIR", HERE / "results_known_isoforms")),
    "RECOUNT_DIR": Path(os.environ.get("RECOUNT_DIR", RECOUNT_DIR)),
    "RETINA_LIBS": Path(os.environ.get("RETINA_LIBS", Path(os.environ.get("RV_DIR", RV_DIR)) / "retina_libraries.tsv")),
    "RIEPE_GTF": Path(os.environ.get("RIEPE_GTF", f"{_FLIGHTSEQ_DATA}/references/riepe2024/isoquant_aln.sorted.transcript_models.gtf")),
    "RIEPE_COUNTS": Path(os.environ.get("RIEPE_COUNTS", f"{_FLIGHTSEQ_DATA}/references/riepe2024/isoquant_aln.sorted.transcript_model_grouped_counts.tsv")),
    "STAGES": {"early": ["BD174a", "BD180c", "BD201c"], "adult": ["BD132", "BD176c", "BD178b", "BD209c"]},
    "EXCLUDE_LIBS": ["BD180c_ribodepleted"],
    "MATCH_WEIGHTS": {"Rod_photoreceptors": 0.70, "Cone_photoreceptors": 0.04, "Bipolar_cells": 0.10,
                      "Muller_glia": 0.07, "Amacrine_cells": 0.07, "Horizontal_cells": 0.01},
    "MATCH_STAGES": ["intermediate", "adult"],
    "CAND_CLASSES": ["gencode", "shared", "fc_FSM", "fc_ISM", "fc_NIC", "fc_NNC"],
    "SUPPORTED_CLASSES": ["shared", "fc_FSM", "fc_NIC", "fc_NNC"],   # organoid-observed full models
    "FRAG_CLASSES": ["gencode", "fc_ISM"],                           # may be fragments of supported chains
    "KNOWN_CLASSES": ["gencode", "shared", "fc_FSM"],
    "MIN_FC_UMI": 5,
    "SHIFT_NT": 6,
    "MIN_GENE_ORG_UMI": 200,      # w26-38 organoid UMIs of the gene's candidate chains
    "MIN_GENE_RET_READS": 200,    # to run the EM
    "MIN_GENE_RET_READS_SUMMARY": 500,
    "MIN_STUDY_READS": 50,
    "MAX_CHAINS": 400,
    "EM_ITERS": 1000, "EM_TOL": 1e-6,
    "IDENT_TOL": 0.1,
    "TOP_MIN": 0.4, "OLD_MAX": 0.2, "MIN_STUDIES": 2,
    "LOCAL_DPSI": 0.3, "MIN_PAIR_READS": 20,
    "RIEPE_MIN_GENE_READS": 20,
    "CHROMS": [f"chr{x}" for x in (*range(1, 23), "X", "Y")],
    "STUDIES": ["SRP015336", "SRP098761", "SRP222833"],
}
# ============================================================================

import bisect
import json
import re
import time
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import sparse


def log(*a):
    print(*a, flush=True)


# ----------------------------------------------------------------------------- inputs
def load_chains(cfg):
    o = cfg["OUT_DIR"]
    ch = pd.read_csv(o / "chains.tsv.gz", sep="\t", low_memory=False)
    st = pd.read_csv(o / "chain_structures.tsv.gz", sep="\t").set_index("chain_id").reindex(ch.chain_id)
    intr = []
    for s, e in zip(st.starts, st.ends):
        if not isinstance(s, str):
            intr.append(()); continue
        ex = sorted(zip(map(int, s.split(",")), map(int, e.split(","))))
        intr.append(tuple((ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)))   # recount3 1-based intron
    ch["introns"] = intr
    return ch


def organoid_aggregates(cfg, ch):
    o = cfg["OUT_DIR"]
    pb = sparse.load_npz(o / "pb_lib_celltype.npz").tocsr()
    grp = pd.read_csv(o / "pb_lib_celltype_groups.tsv", sep="\t")
    so = {l: s for s, ls in cfg["STAGES"].items() for l in ls}
    grp["stage"] = [so.get(s, "intermediate") for s in grp["sample"]]
    keep = ~grp["sample"].isin(cfg["EXCLUDE_LIBS"]).to_numpy()

    def colsum(sel):
        return np.asarray(pb[np.where(sel)[0]].sum(0)).ravel().astype(np.float64)
    for s in ["early", "intermediate", "adult"]:
        ch[f"org_{s}"] = colsum(keep & (grp.stage == s).to_numpy())
    mt = np.zeros(pb.shape[1])
    for ct, w in cfg["MATCH_WEIGHTS"].items():
        sel = keep & grp.stage.isin(cfg["MATCH_STAGES"]).to_numpy() & (grp.cell_type == ct).to_numpy()
        mt += w * colsum(sel) / max(grp.n_cells[sel].sum(), 1)
    ch["org_match"] = mt
    ch["org_mid"] = ch.org_intermediate + ch.org_adult
    ch["org_all"] = ch.org_early + ch.org_mid
    return ch


def load_recount(cfg):
    libs = pd.read_csv(cfg["RETINA_LIBS"], sep="\t")
    out = []
    for proj in cfg["STUDIES"]:
        stem = cfg["RECOUNT_DIR"] / f"sra.junctions.{proj}.ALL"
        rr = pd.read_csv(f"{stem}.RR.gz", sep="\t", usecols=[0, 1, 2, 4], low_memory=False)
        rr.columns = ["chrom", "start", "end", "strand"]
        cols = libs[libs.project == proj].matrix_col.to_numpy()
        mm = pd.read_csv(f"{stem}.MM.gz", sep=r"\s+", comment="%", header=None, names=["r", "c", "v"]).iloc[1:]
        mm = mm[mm.c.isin(cols)]
        tot = np.bincount(mm.r.to_numpy() - 1, weights=mm.v.to_numpy(float), minlength=len(rr))
        rr[proj] = tot
        out.append(rr[rr[proj] > 0])
    R = pd.concat(out).fillna(0).groupby(["chrom", "strand", "start", "end"]).sum().reset_index()
    for p in cfg["STUDIES"]:
        R[p] = R[p].fillna(0)
    R["all"] = R[cfg["STUDIES"]].sum(1)
    log(f"recount3: {len(R):,} junctions, {R['all'].sum():,.0f} reads in {len(libs)} libraries")
    return R


def load_riepe(cfg):
    tx = {}
    pat_t = re.compile(r'transcript_id "([^"]+)"'); pat_g = re.compile(r'gene_id "([^"]+)"')
    with open(cfg["RIEPE_GTF"]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if f[2] != "exon":
                continue
            t = pat_t.search(f[8]).group(1)
            d = tx.setdefault(t, [f[0], f[6], pat_g.search(f[8]).group(1), []])
            d[3].append((int(f[3]), int(f[4])))
    cnt = pd.read_csv(cfg["RIEPE_COUNTS"], sep="\t").rename(columns={"#feature_id": "transcript_id"})
    cnt["reads"] = cnt[[c for c in cnt.columns if c != "transcript_id"]].sum(1)
    rows = []
    for t, (c, s, g, ex) in tx.items():
        ex = sorted(ex)
        rows.append((t, c, s, g, tuple((ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1))))
    T = pd.DataFrame(rows, columns=["transcript_id", "chrom", "strand", "riepe_gene", "introns"])
    T = T.merge(cnt, on="transcript_id", how="left").fillna({"reads": 0})
    log(f"Riepe: {len(T):,} transcript models, {T.reads.sum():,.0f} reads")
    return T


# ----------------------------------------------------------------------------- junction clusters
class Clusters:
    """single-linkage clusters of junctions within SHIFT_NT on both ends, per chrom/strand"""

    def __init__(self, junctions, shift):
        self.shift = shift
        by = defaultdict(list)
        for c, s, a, b in junctions:
            by[c, s].append((a, b))
        self.cid, self.idx = {}, {}
        n = 0
        for cs, js in by.items():
            js = sorted(set(js))
            parent = list(range(len(js)))

            def find(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]; x = parent[x]
                return x
            for i in range(len(js)):
                j = i + 1
                while j < len(js) and js[j][0] - js[i][0] <= shift:
                    if abs(js[j][1] - js[i][1]) <= shift:
                        parent[find(j)] = find(i)
                    j += 1
            roots = {}
            for i, (a, b) in enumerate(js):
                r = find(i)
                if r not in roots:
                    roots[r] = n; n += 1
                self.cid[(cs[0], cs[1], a, b)] = roots[r]
            self.idx[cs] = ([a for a, _ in js], js)
        self.n = n

    def lookup(self, c, s, a, b):
        k = self.cid.get((c, s, a, b))
        if k is not None:
            return k
        ix = self.idx.get((c, s))
        if ix is None:
            return None
        A, js = ix
        lo, hi = bisect.bisect_left(A, a - self.shift), bisect.bisect_right(A, a + self.shift)
        best = None
        for i in range(lo, hi):
            d = abs(js[i][0] - a) + abs(js[i][1] - b)
            if abs(js[i][1] - b) <= self.shift and (best is None or d < best[0]):
                best = (d, js[i])
        return None if best is None else self.cid[(c, s, best[1][0], best[1][1])]


def contiguous_in(x, y):
    n = len(x)
    return n < len(y) and any(y[i:i + n] == x for i in range(len(y) - n + 1))


# ----------------------------------------------------------------------------- EM
def em(A, y, iters, tol):
    nj = A.sum(1); th = np.full(A.shape[0], 1.0 / A.shape[0])
    for _ in range(iters):
        mu = th @ A
        r = np.divide(y, mu, out=np.zeros_like(y), where=mu > 0)
        new = th * (A @ r) / nj; s = new.sum()
        if s <= 0:
            return th
        new /= s
        if np.abs(new - th).max() < tol:
            return new
        th = new
    return th


# ----------------------------------------------------------------------------- switch description
def ordered(chain, strand):
    return list(chain) if strand == "+" else list(chain)[::-1]      # 5' -> 3'


def switch_type(org, ret, strand):
    o, r = ordered(org, strand), ordered(ret, strand)
    if set(r) <= set(o):
        return "3prime_bias_risk" if set(r) < set(o) else "identical"
    p = 0
    while p < min(len(o), len(r)) and o[p] == r[p]:
        p += 1
    s = 0
    while s < min(len(o), len(r)) - p and o[-1 - s] == r[-1 - s]:
        s += 1
    if p == 0 and s > 0:
        return "alt_first_exon"
    if s == 0 and p > 0:
        return "alt_last_exon"
    if p > 0 and s > 0:
        return "internal"
    return "both_ends"


# ----------------------------------------------------------------------------- main
def main(cfg=CONFIG):
    t0 = time.time()
    res = cfg["RES_DIR"]; res.mkdir(parents=True, exist_ok=True)
    ch = organoid_aggregates(cfg, load_chains(cfg))
    ch["n_intr"] = ch.introns.map(len)
    c = ch[ch.chrom.isin(cfg["CHROMS"]) & ch.strand.isin(["+", "-"]) & ch.chain_class.isin(cfg["CAND_CLASSES"])
           & (ch.n_intr > 0)]
    c = c[~c.chain_class.str.startswith("fc_") | (c.org_all >= cfg["MIN_FC_UMI"])].copy()
    gmid = c.groupby("gene_key").org_mid.sum()
    c = c[c.gene_key.isin(gmid.index[gmid >= cfg["MIN_GENE_ORG_UMI"]])].copy()
    log(f"candidate chains {len(c):,} in {c.gene_key.nunique():,} genes ({time.time() - t0:.0f}s)")

    CL = Clusters({(r.chrom, r.strand, a, b) for r in c.itertuples() for a, b in r.introns}, cfg["SHIFT_NT"])
    c["cchain"] = [tuple(sorted(CL.cid[(r.chrom, r.strand, a, b)] for a, b in r.introns)) for r in c.itertuples()]
    log(f"junction clusters {CL.n:,} ({time.time() - t0:.0f}s)")

    R = load_recount(cfg)
    ret = {k: defaultdict(float) for k in ["all", *cfg["STUDIES"]]}
    mapped = 0
    for r in R.itertuples(index=False):
        k = CL.lookup(r.chrom, r.strand, r.start, r.end)
        if k is None:
            continue
        mapped += r.all
        for col in ret:
            ret[col][k] += getattr(r, col)
    log(f"retina reads on candidate junction clusters: {mapped:,.0f} ({time.time() - t0:.0f}s)")

    RP = load_riepe(cfg)
    rp_chain = {}
    for r in RP.itertuples(index=False):
        if not r.introns or r.reads <= 0:
            continue
        ks = [CL.lookup(r.chrom, r.strand, a, b) for a, b in r.introns]
        if all(k is not None for k in ks):
            key = tuple(sorted(ks))
            rp_chain[key] = rp_chain.get(key, 0.0) + r.reads
    RP_total = RP.reads.sum()

    sup, frag_cls, known_cls = set(cfg["SUPPORTED_CLASSES"]), set(cfg["FRAG_CLASSES"]), set(cfg["KNOWN_CLASSES"])
    cols = ["org_match", "org_early", "org_intermediate", "org_adult"]
    gene_rows, chain_rows, sw_rows = [], [], []
    n_frag = 0
    for gk, d in c.groupby("gene_key", sort=False):
        strand, chrom, gene = d.strand.iloc[0], d.chrom.iloc[0], d.associated_gene.iloc[0]
        # merge chains identical at cluster level (representative = most organoid UMIs)
        d = d.sort_values("org_all", ascending=False)
        agg = d.groupby("cchain", sort=False).agg(
            chain_id=("chain_id", "first"), chain_class=("chain_class", "first"),
            classes=("chain_class", lambda s: ",".join(sorted(set(s)))), n_members=("chain_id", "size"),
            **{k: (k, "sum") for k in cols}).reset_index()
        agg["supported"] = [bool(set(x.split(",")) & sup) for x in agg.classes]
        agg["known"] = [bool(set(x.split(",")) & known_cls) for x in agg.classes]
        # fragments
        chains = agg.cchain.tolist()
        sup_idx = [i for i in range(len(agg)) if agg.supported[i]]
        frag = np.zeros(len(agg), bool)
        parents = {}
        for i in range(len(agg)):
            if agg.supported[i] or not (set(agg.classes[i].split(",")) <= frag_cls):
                continue
            ps = [j for j in sup_idx if contiguous_in(chains[i], chains[j])]
            if ps:
                frag[i] = True; parents[i] = ps
        for i, ps in parents.items():
            for k in cols:
                w = agg.loc[ps, k].to_numpy(float)
                w = w / w.sum() if w.sum() > 0 else np.full(len(ps), 1.0 / len(ps))
                agg.loc[ps, k] = agg.loc[ps, k].to_numpy() + agg.at[i, k] * w
        n_frag += frag.sum()
        a = agg[~frag].reset_index(drop=True)
        if len(a) > cfg["MAX_CHAINS"]:
            continue
        J = sorted({j for t in a.cchain for j in t}); ji = {j: i for i, j in enumerate(J)}
        A = np.zeros((len(a), len(J)))
        for i, t in enumerate(a.cchain):
            A[i, [ji[j] for j in t]] = 1
        y = np.array([ret["all"].get(j, 0.0) for j in J])
        if y.sum() < cfg["MIN_GENE_RET_READS"]:
            continue
        om = a.org_match.to_numpy()
        if om.sum() <= 0:
            continue
        org = om / om.sum()
        yo = org @ A
        th_r = em(A, y, cfg["EM_ITERS"], cfg["EM_TOL"])
        th_o = em(A, yo * 1e4, cfg["EM_ITERS"], cfg["EM_TOL"])
        th_s, ys = {}, {}
        for p in cfg["STUDIES"]:
            ys[p] = np.array([ret[p].get(j, 0.0) for j in J])
            th_s[p] = em(A, ys[p], cfg["EM_ITERS"], cfg["EM_TOL"]) if ys[p].sum() >= cfg["MIN_STUDY_READS"] else None
        stage_sh = {}
        for s in ["early", "intermediate", "adult"]:
            v = a[f"org_{s}"].to_numpy(float); stage_sh[s] = v / v.sum() if v.sum() > 0 else np.full(len(a), np.nan)
        lr = np.array([rp_chain.get(t, 0.0) for t in a.cchain])
        lr_sh = lr / lr.sum() if lr.sum() > 0 else np.full(len(a), np.nan)

        t, rr_ = int(org.argmax()), int(th_r.argmax())
        ident = int(th_o.argmax()) == t and abs(th_o[t] - org[t]) < cfg["IDENT_TOL"]
        st_tops = [int(v.argmax()) for v in th_s.values() if v is not None]
        g = dict(gene_key=gk, gene=gene, chrom=chrom, strand=strand, n_chains=len(a), n_fragments=int(frag.sum()),
                 n_junction_clusters=len(J), ret_reads=y.sum(), **{f"reads_{p}": ys[p].sum() for p in ys},
                 identifiable=ident, org_top=a.chain_id[t], org_top_class=a.classes[t], org_top_known=a.known[t],
                 org_top_share=org[t], ret_top=a.chain_id[rr_], ret_top_class=a.classes[rr_],
                 ret_top_known=a.known[rr_], ret_top_share=th_r[rr_], ret_share_of_org_top=th_r[t],
                 org_share_of_ret_top=org[rr_], same_top=t == rr_,
                 n_studies=len(st_tops), n_studies_ret_top=sum(x == rr_ for x in st_tops),
                 n_studies_org_top=sum(x == t for x in st_tops),
                 lr_reads=lr.sum(), lr_top=a.chain_id[int(np.nanargmax(lr_sh))] if lr.sum() > 0 else "",
                 lr_share_org_top=lr_sh[t], lr_share_ret_top=lr_sh[rr_],
                 org_top_share_w20=stage_sh["early"][t], org_top_share_w38=stage_sh["adult"][t],
                 ret_top_share_org_w20=stage_sh["early"][rr_], ret_top_share_org_w38=stage_sh["adult"][rr_])
        g["lr_top_is_org_top"] = g["lr_top"] == g["org_top"] if lr.sum() > 0 else np.nan
        g["lr_top_is_ret_top"] = g["lr_top"] == g["ret_top"] if lr.sum() > 0 else np.nan
        gene_rows.append(g)
        for i in range(len(a)):
            if org[i] >= 0.01 or th_r[i] >= 0.01 or (lr.sum() > 0 and lr_sh[i] >= 0.01):
                chain_rows.append(dict(gene_key=gk, gene=gene, chain_id=a.chain_id[i], classes=a.classes[i],
                                       n_merged=a.n_members[i], known=a.known[i], org_share=org[i],
                                       org_share_w20=stage_sh["early"][i], org_share_w26_32=stage_sh["intermediate"][i],
                                       org_share_w38=stage_sh["adult"][i], org_em_share=th_o[i], ret_share=th_r[i],
                                       **{f"ret_share_{p}": (th_s[p][i] if th_s[p] is not None else np.nan) for p in th_s},
                                       lr_reads=lr[i], lr_share=lr_sh[i]))
        # switch
        if (t != rr_ and org[t] >= cfg["TOP_MIN"] and th_r[rr_] >= cfg["TOP_MIN"] and th_r[t] <= cfg["OLD_MAX"]
                and g["n_studies_ret_top"] >= cfg["MIN_STUDIES"]):
            ct, cr = a.cchain[t], a.cchain[rr_]
            only_r, only_t = set(cr) - set(ct), set(ct) - set(cr)
            best = None
            rep = {}
            for r in d.itertuples():          # a representative junction coordinate per cluster
                for (x0, x1) in r.introns:
                    rep.setdefault(CL.cid[(chrom, strand, x0, x1)], (x0, x1))
            for jr in only_r:
                for jt in only_t:
                    (a0, b0), (a1, b1) = rep[jr], rep[jt]
                    if abs(a0 - a1) > cfg["SHIFT_NT"] and abs(b0 - b1) > cfg["SHIFT_NT"]:
                        continue                                  # no shared splice site
                    n_r = y[ji[jr]] + y[ji[jt]]; n_o = yo[ji[jr]] + yo[ji[jt]]
                    if n_r < cfg["MIN_PAIR_READS"] or n_o <= 0:
                        continue
                    pr, po = y[ji[jr]] / n_r, yo[ji[jr]] / n_o
                    if best is None or pr - po > best[0]:
                        best = (pr - po, pr, po, n_r, f"{chrom}:{a0}-{b0}({strand})", f"{chrom}:{a1}-{b1}({strand})")
            stype = switch_type(ct, cr, strand)
            local = best is not None and best[0] >= cfg["LOCAL_DPSI"]
            sw_rows.append(dict(**g, switch_type=stype, local_pair_evidence=local,
                                n_junctions_org_top=len(ct), n_junctions_ret_top=len(cr),
                                n_only_ret_top=len(only_r), n_only_org_top=len(only_t),
                                pair_dpsi=best[0] if best else np.nan, pair_psi_ret=best[1] if best else np.nan,
                                pair_psi_org=best[2] if best else np.nan, pair_ret_reads=best[3] if best else np.nan,
                                ret_top_junction=best[4] if best else "", org_top_junction=best[5] if best else "",
                                max_reads_ret_only_junction=max([y[ji[j]] for j in only_r], default=0)))
    G = pd.DataFrame(gene_rows); CH = pd.DataFrame(chain_rows); SW = pd.DataFrame(sw_rows)
    log(f"genes analysed {len(G):,}; fragments merged {n_frag:,} ({time.time() - t0:.0f}s)")

    # ---- categories
    def category(r):
        if r.switch_type == "3prime_bias_risk":
            return "3prime_bias_risk"
        if r.switch_type in ("alt_first_exon", "alt_last_exon"):
            return r.switch_type
        return "internal_switch" if r.local_pair_evidence else "internal_unresolved"
    if len(SW):
        SW["category"] = SW.apply(category, axis=1)
        SW["identifiable_and_covered"] = SW.identifiable & (SW.ret_reads >= cfg["MIN_GENE_RET_READS_SUMMARY"])
        lrok = SW.lr_reads >= cfg["RIEPE_MIN_GENE_READS"]
        SW["longread_verdict"] = np.select(
            [~lrok, SW.lr_share_ret_top > SW.lr_share_org_top, SW.lr_share_ret_top < SW.lr_share_org_top],
            ["no_longread_coverage", "supports_retina_top", "supports_organoid_top"], "tie")

    # ---- summary
    S = {"genes_analysed": int(len(G)), "fragments_merged": int(n_frag),
         "riepe_reads_total": float(RP_total), "riepe_reads_matched_to_candidates": float(sum(rp_chain.values()))}
    S["identifiable_fraction"] = float(G.identifiable.mean())
    E = G[G.identifiable & (G.ret_reads >= cfg["MIN_GENE_RET_READS_SUMMARY"])]
    S["genes_identifiable_covered"] = int(len(E))
    S["same_dominant_fraction"] = float(E.same_top.mean())
    S["same_dominant_fraction_known_org_top"] = float(E[E.org_top_known].same_top.mean())
    L = E[E.lr_reads >= cfg["RIEPE_MIN_GENE_READS"]]
    S["longread_genes"] = int(len(L))
    S["longread_top_is_org_top"] = float(L.lr_top_is_org_top.astype(float).mean())
    S["longread_top_is_shortread_ret_top"] = float(L.lr_top_is_ret_top.astype(float).mean())
    S["longread_top_is_org_top_when_same"] = float(L[L.same_top].lr_top_is_org_top.astype(float).mean())
    cc = CH[CH.gene_key.isin(E.gene_key) & (CH.org_share >= 0.05)]
    S["chain_share_pearson_org_vs_ret"] = float(np.corrcoef(cc.org_share, cc.ret_share)[0, 1])
    S["chain_share_n"] = int(len(cc))
    cl = CH[CH.gene_key.isin(L.gene_key) & (CH.org_share >= 0.05)]
    S["chain_share_pearson_ret_vs_longread"] = float(np.corrcoef(cl.ret_share, cl.lr_share)[0, 1])
    S["chain_share_pearson_org_vs_longread"] = float(np.corrcoef(cl.org_share, cl.lr_share)[0, 1])
    S["chain_share_longread_n"] = int(len(cl))
    if len(SW):
        T = SW[SW.identifiable_and_covered]
        S["switches"] = int(len(T))
        S["switch_categories"] = T.category.value_counts().to_dict()
        S["switch_categories_known_to_known"] = T[T.org_top_known & T.ret_top_known].category.value_counts().to_dict()
        S["switch_longread_by_category"] = pd.crosstab(T.category, T.longread_verdict).to_dict(orient="index")

    # ---- write
    G.to_csv(res / "known_isoform_gene_summary.tsv.gz", sep="\t", index=False)
    CH.to_csv(res / "known_isoform_chain_shares.tsv.gz", sep="\t", index=False)
    if len(SW):
        SW.sort_values(["identifiable_and_covered", "category", "ret_reads"], ascending=[False, True, False]) \
          .to_csv(res / "known_isoform_switches.tsv", sep="\t", index=False)
    json.dump(S, open(res / "known_isoform_summary.json", "w"), indent=1, default=str)
    log(json.dumps(S, indent=1, default=str))
    log(f"done ({time.time() - t0:.0f}s) -> {res}")
    return G, CH, SW, S


if __name__ == "__main__":
    main()
