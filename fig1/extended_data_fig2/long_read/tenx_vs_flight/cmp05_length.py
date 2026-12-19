#!/usr/bin/env python3
"""
cmp05_length.py — isoform quantification vs transcript length, 10x-PacBio vs
FLIGHT-seq (GENCODE matrices).

Length = annotated GENCODE transcript length (sum of exons) of the isoform a
read was assigned to.

A  assignment by length (assignment_by_length.csv)
   Per length bin, the share of reads assigned by an exact GENCODE splice chain
   (fsm_exact) vs the bestmatch fallback, from *_gencode_isoform_reason_counts.tsv
   (all barcodes). Multi-exon isoforms only, where "exact chain" is meaningful.
B  molecule length profile (umi_length_profile.csv)
   Share of called-cell isoform UMIs per length bin, all UMIs and the
   exact-chain part (UMI x the isoform's exact share).
C  detection by length at matched depth (detection_by_length.csv)
   Called-cell pseudobulk thinned (binomial) to the same total UMIs in every
   sample; isoforms with >= DETECT_MIN UMIs, and with >= DETECT_MIN exact-chain
   UMIs, per length bin.
D  isoform-usage concordance by length (usage_concordance.csv)
   Within-gene isoform fractions for genes with >= USAGE_MIN_GENE_UMI in both
   samples of a pair; Pearson r per isoform length bin. Pairs: within FLIGHT-seq,
   within 10x (10x_SC/10x_FL are the same cDNA - a sequencing replicate, so its
   r is an upper bound), and across platforms. Computed twice: on all UMIs and
   on exact-chain UMIs only (UMI x the isoform's exact-chain read share).
E  length bias of abundance (abundance_ratio_by_length.csv)
   log2 CPM(10x) / CPM(FLIGHT-seq reference) per isoform, binned by length,
   for all UMIs and for exact-chain UMIs.

    python cmp05_length.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import itertools
import numpy as np
import pandas as pd
import scipy.sparse as sp

# =============================================================================
# CONFIG
# =============================================================================
OUT_DIR = os.environ.get("CMP_OUT", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_embedding_explorer/tenx_vs_flight")
LEN_BINS = [0, 1000, 2000, 3000, 4000, 5000, 7000, np.inf]
LEN_LABELS = ["<1 kb", "1-2 kb", "2-3 kb", "3-4 kb", "4-5 kb", "5-7 kb", ">7 kb"]
EXACT = ["fsm_exact", "monoexon"]
BESTMATCH = ["fb_bestmatch"]
DETECT_MIN = 10
THIN_TOTAL = None                 # None = smallest called-cell isoform total of all samples
USAGE_MIN_GENE_UMI = 200
USAGE_MIN_ISO_PER_BIN = 200
FLIGHT_REFERENCE = ["BD67", "BD70"]   # same organoid batch as the 10x cDNA (LU-31)
TENX = ["10x_SC", "10x_FL"]
SEED = 0


# =============================================================================
def lbin(x):
    return pd.cut(pd.to_numeric(x, errors="coerce"), LEN_BINS, labels=LEN_LABELS, right=False)


def load(s):
    import anndata as ad
    a = ad.read_h5ad(os.path.join(OUT_DIR, "cells", f"{s}_iso.h5ad"))
    umi = pd.Series(np.asarray(sp.csr_matrix(a.X).sum(0)).ravel(), index=a.var_names)
    var = a.var.copy()
    r = pd.read_csv(os.path.join(OUT_DIR, "assignment", f"{s}_gencode_isoform_reason_counts.tsv"),
                    sep="\t", index_col=0)
    t = var[["associated_gene", "transcript_type", "length", "exons", "mane_select"]].copy()
    t["length"] = pd.to_numeric(t["length"], errors="coerce")
    t["exons"] = pd.to_numeric(t["exons"], errors="coerce")
    t["umi"] = umi
    rr = r.reindex(t.index).fillna(0)
    tot = rr["total"].replace(0, np.nan)
    t["exact_share"] = (rr[EXACT].sum(1) / tot).fillna(0)
    t["bm_share"] = (rr[BESTMATCH].sum(1) / tot).fillna(0)
    t["umi_exact"] = t["umi"] * t["exact_share"]
    t["bin"] = lbin(t["length"])
    # reads by reason for every transcript (not only those in called cells)
    meta_len = t["length"]
    r = r.join(meta_len, how="left")
    return t, r


def part_a(s, plat, r, lengths):
    r = r.copy()
    r["length"] = lengths.reindex(r.index)
    r = r.dropna(subset=["length"])
    r["bin"] = lbin(r["length"])
    rows = []
    for multi in (True, False):
        sub = r if not multi else r[r.index.isin(MULTI_EXON)]
        g = sub.groupby("bin", observed=False)[["total"] + EXACT + BESTMATCH].sum()
        for b, x in g.iterrows():
            rows.append(dict(sample=s, platform=plat, isoforms="multi-exon" if multi else "all",
                             bin=b, reads=x["total"],
                             share_exact=(x[EXACT].sum() / x["total"]) if x["total"] else np.nan,
                             share_bestmatch=(x[BESTMATCH].sum() / x["total"]) if x["total"] else np.nan))
    return rows


def thin(counts, total, rng):
    p = min(1.0, total / counts.sum())
    return pd.Series(rng.binomial(counts.round().astype(np.int64).to_numpy(), p), index=counts.index)


def usage(t, col="umi"):
    g = t.groupby("associated_gene")[col].transform("sum")
    return t[col] / g, g


def main():
    global MULTI_EXON
    f = pd.read_csv(os.path.join(OUT_DIR, "cmp_sample_factors.csv"), index_col=0)
    samples, plat = list(f.index), f["platform"].to_dict()
    out = os.path.join(OUT_DIR, "length")
    os.makedirs(out, exist_ok=True)
    T, R = {}, {}
    for s in samples:
        T[s], R[s] = load(s)
    # transcript lengths/exons from any sample's metadata (GENCODE v49, identical)
    allvar = pd.concat([T[s][["length", "exons"]] for s in samples])
    allvar = allvar[~allvar.index.duplicated()]
    MULTI_EXON = set(allvar.index[allvar["exons"] > 1])
    lengths = allvar["length"]

    # ---- A
    A = sum((part_a(s, plat[s], R[s], lengths) for s in samples), [])
    pd.DataFrame(A).to_csv(os.path.join(out, "assignment_by_length.csv"), index=False)

    # ---- B
    B = []
    for s in samples:
        t = T[s]
        for col in ("umi", "umi_exact"):
            g = t.groupby("bin", observed=False)[col].sum()
            for b, v in (g / g.sum()).items():
                B.append(dict(sample=s, platform=plat[s], umis="exact-chain" if col == "umi_exact" else "all",
                              bin=b, share=v, umis_in_bin=g[b]))
    pd.DataFrame(B).to_csv(os.path.join(out, "umi_length_profile.csv"), index=False)

    # ---- C
    rng = np.random.default_rng(SEED)
    total = THIN_TOTAL or int(min(T[s]["umi"].sum() for s in samples))
    C = []
    for s in samples:
        t = T[s]
        th = thin(t["umi"], total, rng)
        th_ex = th * t["exact_share"]
        for b in LEN_LABELS:
            m = (t["bin"] == b).to_numpy()
            C.append(dict(sample=s, platform=plat[s], bin=b, thinned_total=total,
                          detected=int((th[m] >= DETECT_MIN).sum()),
                          detected_exact=int((th_ex[m] >= DETECT_MIN).sum())))
    pd.DataFrame(C).to_csv(os.path.join(out, "detection_by_length.csv"), index=False)

    # ---- D
    flight = [s for s in samples if plat[s] != "10x"]
    pairs = ([(a, b, "FLIGHT-seq vs FLIGHT-seq") for a, b in itertools.combinations(flight, 2)]
             + [(TENX[0], TENX[1], "10x vs 10x (same cDNA)")]
             + [(a, b, "FLIGHT-seq vs 10x") for a in flight for b in TENX])
    D = []
    for (a, b, kind), col in itertools.product(pairs, ["umi", "umi_exact"]):
        ua, ga = usage(T[a], col)
        ub, gb = usage(T[b], col)
        j = pd.DataFrame(dict(ua=ua, ga=ga)).join(pd.DataFrame(dict(ub=ub, gb=gb)), how="outer")
        j[["ua", "ub"]] = j[["ua", "ub"]].fillna(0)
        gene = pd.concat([T[a]["associated_gene"], T[b]["associated_gene"]])
        gene = gene[~gene.index.duplicated()].reindex(j.index)
        gtot_a = T[a].groupby("associated_gene")[col].sum()
        gtot_b = T[b].groupby("associated_gene")[col].sum()
        niso = gene.map(gene.value_counts())
        ok = ((gene.map(gtot_a).fillna(0) >= USAGE_MIN_GENE_UMI)
              & (gene.map(gtot_b).fillna(0) >= USAGE_MIN_GENE_UMI) & (niso >= 2)).to_numpy()
        j = j[ok]
        j["bin"] = lbin(lengths.reindex(j.index))
        for bname, sub in [("all", j)] + list(j.groupby("bin", observed=False)):
            if len(sub) < USAGE_MIN_ISO_PER_BIN:
                continue
            D.append(dict(a=a, b=b, kind=kind, umis="exact-chain" if col == "umi_exact" else "all",
                          bin=bname, n_isoforms=len(sub),
                          pearson_r=float(np.corrcoef(sub["ua"], sub["ub"])[0, 1]),
                          mean_abs_diff=float((sub["ua"] - sub["ub"]).abs().mean())))
    pd.DataFrame(D).to_csv(os.path.join(out, "usage_concordance.csv"), index=False)

    # ---- E
    E = []
    ref = pd.concat([T[s][["umi", "umi_exact"]] for s in FLIGHT_REFERENCE]).groupby(level=0).sum()
    for s in samples:
        if s in FLIGHT_REFERENCE:
            continue
        x = T[s][["umi", "umi_exact"]]
        for col, lab in (("umi", "all"), ("umi_exact", "exact-chain")):
            j = pd.DataFrame(dict(x=x[col], r=ref[col])).fillna(0)
            cpm = j / j.sum() * 1e6
            ok = (cpm["x"] + cpm["r"]) / 2 >= 10
            lr = np.log2((cpm["x"][ok] + 1) / (cpm["r"][ok] + 1))
            bins = lbin(lengths.reindex(lr.index))
            for b, v in lr.groupby(bins, observed=False):
                E.append(dict(sample=s, platform=plat[s], umis=lab, bin=b, n=len(v),
                              median_log2_ratio=float(v.median()) if len(v) else np.nan,
                              q25=float(v.quantile(.25)) if len(v) else np.nan,
                              q75=float(v.quantile(.75)) if len(v) else np.nan))
    pd.DataFrame(E).to_csv(os.path.join(out, "abundance_ratio_by_length.csv"), index=False)

    # ---- quick print
    a = pd.DataFrame(A)
    print(a[a.isoforms == "multi-exon"].pivot_table(index="sample", columns="bin",
          values="share_exact", observed=False).round(2).to_string())
    d = pd.DataFrame(D)
    print(d.groupby(["umis", "kind", "bin"], observed=False)["pearson_r"].median().unstack().round(3).to_string())


if __name__ == "__main__":
    main()
