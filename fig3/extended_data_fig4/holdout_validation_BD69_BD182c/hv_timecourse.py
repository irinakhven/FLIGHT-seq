#!/usr/bin/env python3
"""Stage `timecourse`: catalogue-chain replication and developmental placement of the hold-outs.

Uses the QC-cell pseudobulks from `libraries` (same QC for every library).

Replication (detection.tsv, detection_curves.tsv)
  A catalogue chain counts as detected in a library at >= DETECT_MIN_UMI UMIs. Chains are binned by
  their mean CPM in the in-sample intermediate libraries, and split into reference chains (GENCODE
  chain, with or without a flightcollapse model) and flightcollapse-only chains (NIC, NNC, other novel).
  Hold-out: bins from all in-sample intermediates. Comparator: each independent in-sample intermediate,
  thinned (binomial) to the hold-out's UMI depth, with bins from the OTHER intermediates, so neither side's
  own counts define the expression bin. (The in-sample libraries still helped build the catalogue; the
  hold-outs did not.)

Placement (maturation.tsv)
  gene score    150 up + 150 down genes that separate every early anchor from every adult anchor
                (log2 CPM of gene pseudobulk); 0 = early-anchor mean, 1 = adult-anchor mean.
  isoform index chains whose within-gene usage separates every early anchor from every adult anchor by
                >= ISO_MIN_DELTA while the gene changes < 1.5-fold; median position between the anchor
                means (0 = early, 1 = adult).
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hv_config import CONFIG, PATHS  # noqa: E402


def chain_class(ann):
    src = ann.source.fillna("")
    nov = ann.novelty_class.fillna("")
    cls = np.where(src.isin(["gencode", "shared"]), "reference",
          np.where(nov.eq("novel_in_catalog"), "NIC",
          np.where(nov.eq("novel_not_in_catalog"), "NNC", "other_novel")))
    return pd.Series(cls, index=ann.chain)


def detection(pb, qc, ann):
    rng = np.random.default_rng(CONFIG["SEED"])
    cls = chain_class(ann)
    W = pb.pivot_table(index="chain", columns="library", values="umi", fill_value=0, aggfunc="sum")
    lib = qc.set_index("library")
    inter = [l for l in lib.index if lib.loc[l, "role"] == "in_sample" and lib.loc[l, "stage"] == "intermediate"
             and lib.loc[l, "independent"] and l in W.columns]
    cpm = W / W.sum() * 1e6
    bins = CONFIG["EXPR_BINS"]
    labels = [f"{bins[i]:g}-{bins[i + 1]:g}" if bins[i + 1] < 1e8 else f">{bins[i]:g}" for i in range(len(bins) - 1)]
    rows = []

    def tally(name, role, counts, binning, depth_from=None):
        det = counts >= CONFIG["DETECT_MIN_UMI"]
        b = pd.cut(binning, bins, labels=labels, right=False)
        expressed = binning > 0
        for c in ["reference", "NIC", "NNC", "other_novel"]:
            sel = expressed & cls.reindex(counts.index).eq(c).to_numpy()
            g = pd.DataFrame(dict(bin=b[sel], det=det[sel]))
            for bl, gg in g.groupby("bin", observed=False):
                rows.append(dict(library=name, role=role, chain_class=c, expr_bin=bl, chains=len(gg),
                                 detected=int(gg.det.sum()), frac_detected=gg.det.mean() if len(gg) else np.nan,
                                 thinned_from=depth_from or ""))

    for s in CONFIG["HOLDOUTS"]:
        if s not in W.columns:
            continue
        tally(s, "holdout", W[s], cpm[inter].mean(axis=1).to_numpy())
        target = W[s].sum()
        for l in inter:
            others = [o for o in inter if o != l]
            p = min(1.0, target / W[l].sum())
            thin = pd.Series(rng.binomial(W[l].to_numpy().astype(np.int64), p), index=W.index)
            tally(l, f"in_sample_thinned_to_{s}", thin, cpm[others].mean(axis=1).to_numpy(), depth_from=s)
    curves = pd.DataFrame(rows)
    curves.to_csv(f"{PATHS['timecourse']}/detection_curves.tsv", sep="\t", index=False, float_format="%.4f")
    tot = (curves.groupby(["library", "role", "chain_class"])[["chains", "detected"]].sum()
           .assign(frac_detected=lambda d: d.detected / d.chains).reset_index())
    tot.to_csv(f"{PATHS['timecourse']}/detection.tsv", sep="\t", index=False, float_format="%.4f")
    return curves


def maturation(pb, qc, ann):
    E, A = CONFIG["EARLY_ANCHORS"], CONFIG["ADULT_ANCHORS"]
    gene_of = ann.set_index("chain").associated_gene.fillna("").str.split(",").str[0]
    pb = pb.assign(gene=pb.chain.map(gene_of).fillna(""))
    pb = pb[pb.gene.ne("") & ~pb.gene.str.startswith("MT-")]
    G = pb.pivot_table(index="gene", columns="library", values="umi", aggfunc="sum", fill_value=0)
    cpm = G / G.sum() * 1e6
    L = np.log2(cpm[cpm.mean(axis=1) >= CONFIG["GENE_MIN_CPM"]] + 1)
    n = CONFIG["MATURATION_N_GENES"]
    d = L[A].mean(axis=1) - L[E].mean(axis=1)
    up = d[L[A].min(axis=1) > L[E].max(axis=1)].sort_values().index[-n:]
    dn = d[L[A].max(axis=1) < L[E].min(axis=1)].sort_values().index[:n]
    raw = L.loc[up].mean() - L.loc[dn].mean()
    gene_score = (raw - raw[E].mean()) / (raw[A].mean() - raw[E].mean())

    C = pb.pivot_table(index="chain", columns="library", values="umi", aggfunc="sum", fill_value=0)
    gch = pb.drop_duplicates("chain").set_index("chain").gene.reindex(C.index)
    gtot = C.groupby(gch).transform("sum")
    ok_gene = (C.groupby(gch).sum()[E + A] >= CONFIG["ISO_MIN_GENE_UMI"]).all(axis=1)
    sel = gch.isin(ok_gene[ok_gene].index).to_numpy()
    U = (C[sel] / gtot[sel]).fillna(0)
    lg = np.log2(cpm.reindex(gch[sel].to_numpy()).set_axis(U.index) + 1)
    gene_fc = lg[A].mean(axis=1) - lg[E].mean(axis=1)
    du = U[A].mean(axis=1) - U[E].mean(axis=1)
    sep_up = U[A].min(axis=1) > U[E].max(axis=1)
    sep_dn = U[A].max(axis=1) < U[E].min(axis=1)
    pick = (du.abs() >= CONFIG["ISO_MIN_DELTA"]) & (sep_up | sep_dn) & (gene_fc.abs() < CONFIG["ISO_GENE_STABLE_LOG2FC"])
    P = U[pick].sub(U.loc[pick, E].mean(axis=1), axis=0).div(du[pick], axis=0)
    iso_index = P.median()
    out = qc.set_index("library")[["role", "age_week", "stage", "organoid_batch", "condition"]].copy()
    out["gene_maturation_score"] = gene_score.reindex(out.index)
    out["isoform_maturation_index"] = iso_index.reindex(out.index)
    out["isoform_index_iqr_lo"] = P.quantile(0.25).reindex(out.index)
    out["isoform_index_iqr_hi"] = P.quantile(0.75).reindex(out.index)
    out["anchor"] = ["early" if l in E else "adult" if l in A else "" for l in out.index]
    out.attrs.update(n_up=len(up), n_down=len(dn), n_iso_chains=int(pick.sum()))
    U.loc[pick].assign(delta=du[pick], gene_log2fc=gene_fc[pick]).to_csv(
        f"{PATHS['timecourse']}/maturation_isoform_chains.tsv.gz", sep="\t", float_format="%.4f")
    out.to_csv(f"{PATHS['timecourse']}/maturation.tsv", sep="\t", float_format="%.4f")
    print(f"[timecourse] maturation genes {len(up)} up / {len(dn)} down; isoform chains {int(pick.sum())}")
    return out


def main():
    os.makedirs(PATHS["timecourse"], exist_ok=True)
    pb = pd.read_csv(f"{PATHS['libs']}/pseudobulk.tsv.gz", sep="\t")
    qc = pd.read_csv(f"{PATHS['libs']}/library_qc.tsv", sep="\t")
    ann = pd.read_csv(f"{PATHS['libs']}/chain_annotation.tsv.gz", sep="\t", dtype=str)
    m = maturation(pb, qc, ann)
    print(m[["role", "age_week", "gene_maturation_score", "isoform_maturation_index"]].sort_values("age_week").to_string())
    detection(pb, qc, ann)
    print(pd.read_csv(f"{PATHS['timecourse']}/detection.tsv", sep="\t").pivot_table(
        index=["library", "role"], columns="chain_class", values="frac_detected").round(3).to_string())
    print(f"[timecourse] done -> {PATHS['timecourse']}")


if __name__ == "__main__":
    main()
