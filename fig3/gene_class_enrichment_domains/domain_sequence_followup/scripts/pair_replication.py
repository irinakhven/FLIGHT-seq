#!/usr/bin/env python3
"""
pair_replication.py
===================

Replication of the cell-type isoform switches used in the pair analysis.
  (1) std13 atlas: usage of the cell-type isoform in its cell type vs the rest
      (standard chemistry only; independent of the 6 extra all19 samples).
  (2) per sample (all19): within-sample usage difference, cell type vs other
      cell types; fraction of informative samples with the same sign.
Both use raw UMI sums from the exported pseudobulk.
  (3) sign test across informative samples (H0: direction random, p = 0.5) and a
      'strict' flag: all19 delta usage >= STRICT_MIN_DELTA_USAGE and sign-test
      p < STRICT_MAX_SIGN_P. Used as a sensitivity set downstream.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import numpy as np
from scipy.stats import binomtest
import pandas as pd

CONFIG = {
    "EXPORT_DIR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export",
    "EVENTS": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/isoform_pairs.tsv.gz",
    "OUT": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/pair_replication.tsv",
    "EXCLUDE_CELLTYPES": ["Unresolved", "RGC-like", "Vascular"],
    "MIN_GENE_UMI_SAMPLE": 10,   # per sample x cell type x gene (i + partner)
    # strict candidate = reproducible AND not a small shift
    "STRICT_MIN_DELTA_USAGE": 0.2,
    "STRICT_MAX_SIGN_P": 1e-3,
}


def usage_delta(pb, i, j, c, key_cols=()):
    s = pb[pb.transcript_id.isin([i, j])]
    tab = s.pivot_table(index=["cell_type", *key_cols], columns="transcript_id",
                        values="sum_counts", aggfunc="sum", fill_value=0)
    for t in (i, j):
        if t not in tab.columns:
            tab[t] = 0
    return tab


def main():
    ev = pd.read_csv(CONFIG["EVENTS"], sep="\t", usecols=["cell_type", "gene", "transcript_id",
                                                           "partner_id", "group", "mechanism_class",
                                                           "usage_in", "usage_rest", "ev_microexon_inc",
                                                           "ev_microexon_skip"])
    std = pd.read_csv(f"{CONFIG['EXPORT_DIR']}/pseudobulk_std13_celltype.tsv.gz", sep="\t")
    smp = pd.read_csv(f"{CONFIG['EXPORT_DIR']}/pseudobulk_all19_sample_celltype.tsv.gz", sep="\t")
    std = std[~std.cell_type.isin(CONFIG["EXCLUDE_CELLTYPES"])]
    smp = smp[~smp.cell_type.isin(CONFIG["EXCLUDE_CELLTYPES"])]
    std_by = dict(tuple(std[std.transcript_id.isin(set(ev.transcript_id) | set(ev.partner_id))]
                        .groupby("transcript_id")))
    smp_by = dict(tuple(smp.groupby("transcript_id")))
    rows = []
    for r in ev.itertuples():
        i, j, c = r.transcript_id, r.partner_id, r.cell_type
        d = dict(cell_type=c, gene=r.gene, transcript_id=i, partner_id=j, group=r.group,
                 mechanism_class=r.mechanism_class, all19_delta=r.usage_in - r.usage_rest,
                 microexon=(r.ev_microexon_inc + r.ev_microexon_skip) > 0)
        # pair-restricted usage: i / (i + j)
        if i in std_by and j in std_by:
            s = pd.concat([std_by[i], std_by[j]])
            t = s.pivot_table(index="cell_type", columns="transcript_id", values="sum_counts",
                              aggfunc="sum", fill_value=0)
            if c in t.index and t.shape[1] == 2:
                inn = t.loc[c]
                rest = t.drop(index=c).sum()
                if inn.sum() > 0 and rest.sum() > 0:
                    d["std13_pair_usage_in"] = inn[i] / inn.sum()
                    d["std13_pair_usage_rest"] = rest[i] / rest.sum()
        if i in smp_by and j in smp_by:
            s = pd.concat([smp_by[i], smp_by[j]])
            t = s.pivot_table(index=["sample", "cell_type"], columns="transcript_id",
                              values="sum_counts", aggfunc="sum", fill_value=0)
            if t.shape[1] == 2:
                signs = []
                for sm, sub in t.groupby(level="sample"):
                    sub = sub.droplevel("sample")
                    if c not in sub.index:
                        continue
                    inn, rest = sub.loc[c], sub.drop(index=c).sum()
                    if inn.sum() < CONFIG["MIN_GENE_UMI_SAMPLE"] or rest.sum() < CONFIG["MIN_GENE_UMI_SAMPLE"]:
                        continue
                    signs.append(np.sign(inn[i] / inn.sum() - rest[i] / rest.sum()))
                if signs:
                    d["n_informative_samples"] = len(signs)
                    d["frac_samples_same_sign"] = float(np.mean(np.array(signs) > 0))
        rows.append(d)
    R = pd.DataFrame(rows)
    R["std13_pair_delta"] = R.std13_pair_usage_in - R.std13_pair_usage_rest
    n = R.n_informative_samples.fillna(0).astype(int)
    k = (R.frac_samples_same_sign.fillna(0) * n).round().astype(int)
    R["sign_test_p"] = [binomtest(a, b, 0.5, alternative="greater").pvalue if b > 0 else np.nan
                        for a, b in zip(k, n)]
    R["strict"] = (R.all19_delta >= CONFIG["STRICT_MIN_DELTA_USAGE"]) & (R.sign_test_p < CONFIG["STRICT_MAX_SIGN_P"])
    R.to_csv(CONFIG["OUT"], sep="\t", index=False)
    c = R[R.group == "candidate"]
    print("candidate events:", len(c), " with std13 estimate:", c.std13_pair_delta.notna().sum())
    print("std13 same direction (delta>0):", (c.std13_pair_delta > 0).mean().round(3),
          " delta>0.1:", (c.std13_pair_delta > 0.1).mean().round(3))
    print("median frac samples same sign:", c.frac_samples_same_sign.median(),
          " events with >=3 informative samples:", (c.n_informative_samples >= 3).sum())
    print("candidate events sign-test p<0.05:", (c.sign_test_p < 0.05).mean().round(3),
          " strict:", int(c.strict.sum()), "events /", c[c.strict].gene.nunique(), "genes")
    m = c[c.microexon]
    print("microexon candidate events:", len(m), " std13 delta>0:", (m.std13_pair_delta > 0).mean().round(3),
          " median frac same sign:", m.frac_samples_same_sign.median(),
          " median n samples:", m.n_informative_samples.median())
    print(c.groupby("mechanism_class").agg(n=("std13_pair_delta", "size"),
                                           std13_pos=("std13_pair_delta", lambda x: (x > 0).mean()),
                                           samples_same=("frac_samples_same_sign", "median")))
    return R


if __name__ == "__main__":
    main()
