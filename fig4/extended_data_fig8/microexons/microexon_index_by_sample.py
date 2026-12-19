#!/usr/bin/env python3
"""
microexon_index_by_sample.py
============================

Per-sample x cell-type microexon inclusion index (pseudobulk UMIs of the
microexon-including vs -skipping isoform over all isoform-specific microexon pairs)
and its relation to organoid age. Each sample is an independent replicate.

Outputs: microexon_index_by_sample.tsv, microexon_index_paired_tests.tsv,
         figF_microexon_index_by_sample.pdf/.png
Edit CONFIG, then: python microexon_index_by_sample.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CONFIG = {
    "PAIRS": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables/isoform_pairs.tsv.gz",
    "SAMPLE_PSEUDOBULK": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export/pseudobulk_all19_sample_celltype.tsv.gz",
    "SAMPLE_DESIGN": f"{_FLIGHTSEQ_DATA}/all19_atlas/release/sample_design.tsv",
    "AGE_COL": "age_week",
    "OUT_DIR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/figures",
    "TABLE_DIR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables",
    "MIN_UMIS": 200,       # inc + skip UMIs per sample x cell type
    "MIN_CELLS": 20,
    "ORDER": ["Cone_photoreceptors", "Rod_photoreceptors", "Precursors", "Amacrine_cells",
              "Bipolar_cells", "Horizontal_cells", "Progenitors", "Cycling_cells", "Glia",
              "Muller_glia", "RPE_cells"],
    "COMPARISONS": [("Cone_photoreceptors", "Rod_photoreceptors"), ("Rod_photoreceptors", "Precursors"),
                    ("Precursors", "Progenitors"), ("Precursors", "Amacrine_cells"),
                    ("Amacrine_cells", "Muller_glia"), ("Progenitors", "Muller_glia")],
}
NEUR = {"Cone_photoreceptors": "#257de0", "Rod_photoreceptors": "#0b3d91", "Precursors": "#8fb3e8",
        "Amacrine_cells": "#6a4ce2", "Bipolar_cells": "#00b894", "Horizontal_cells": "#008a17"}
plt.rcParams.update({"pdf.fonttype": 42, "font.size": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "font.family": "DejaVu Sans"})


def main():
    P = pd.read_csv(CONFIG["PAIRS"], sep="\t", low_memory=False)
    c = P[(P.group == "candidate") & ((P.ev_microexon_inc > 0) ^ (P.ev_microexon_skip > 0))]
    pairs = c.drop_duplicates(["transcript_id", "partner_id"])
    inc = {r.transcript_id if r.ev_microexon_inc > 0 else r.partner_id for r in pairs.itertuples()}
    exc = {r.partner_id if r.ev_microexon_inc > 0 else r.transcript_id for r in pairs.itertuples()}
    sc = pd.read_csv(CONFIG["SAMPLE_PSEUDOBULK"], sep="\t")
    sc["role"] = np.where(sc.transcript_id.isin(inc), "inc", np.where(sc.transcript_id.isin(exc), "skip", None))
    ncell = sc.groupby(["sample", "cell_type"]).n_cells.max()
    t = sc.dropna(subset=["role"]).pivot_table(index=["sample", "cell_type"], columns="role",
                                               values="sum_counts", aggfunc="sum", fill_value=0)
    t["n_cells"] = ncell.reindex(t.index)
    t = t[(t.inc + t.skip >= CONFIG["MIN_UMIS"]) & (t.n_cells >= CONFIG["MIN_CELLS"])]
    t["index"] = t.inc / (t.inc + t.skip)
    d = t.reset_index()
    sd = pd.read_csv(CONFIG["SAMPLE_DESIGN"], sep="\t")
    d["age_week"] = d["sample"].map(dict(zip(sd["sample"], sd[CONFIG["AGE_COL"]])))
    d.to_csv(f"{CONFIG['TABLE_DIR']}/microexon_index_by_sample.tsv", sep="\t", index=False)
    pv = d.pivot(index="sample", columns="cell_type", values="index")
    rows = []
    for a, b in CONFIG["COMPARISONS"]:
        x = pv[[a, b]].dropna()
        if len(x) >= 5:
            rows.append(dict(a=a, b=b, n_samples=len(x), median_diff=(x[a] - x[b]).median(),
                             frac_a_higher=(x[a] > x[b]).mean(), wilcoxon_p=wilcoxon(x[a], x[b]).pvalue))
    for ct in CONFIG["ORDER"]:
        x = d[d.cell_type == ct]
        if len(x) >= 6:
            r = spearmanr(x.age_week, x["index"])
            rows.append(dict(a=ct, b="age_week", n_samples=len(x), spearman_rho=r.statistic, spearman_p=r.pvalue))
    T = pd.DataFrame(rows)
    T.to_csv(f"{CONFIG['TABLE_DIR']}/microexon_index_paired_tests.tsv", sep="\t", index=False)
    print(T.round(4).to_string())

    order = [c for c in CONFIG["ORDER"] if c in pv.columns]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.0), gridspec_kw={"width_ratios": [1.5, 1], "wspace": 0.3})
    x = np.arange(len(order))
    for s, row in pv[order].iterrows():
        a1.plot(x, row.values, color="#d0d0d0", lw=0.6, zorder=1)
    for i, ct in enumerate(order):
        v = pv[ct].dropna()
        a1.scatter(np.full(len(v), i) + np.random.default_rng(i).uniform(-0.12, 0.12, len(v)), v, s=9,
                   color=NEUR.get(ct, "#f47230"), edgecolor="white", lw=0.3, zorder=2)
        a1.plot([i - 0.25, i + 0.25], [v.median()] * 2, color="#191919", lw=1.2, zorder=3)
    a1.set_xticks(x)
    a1.set_xticklabels([c.replace("_", " ") for c in order], rotation=45, ha="right")
    a1.set_ylabel("microexon inclusion index")
    a1.set_ylim(0, 1)
    a1.set_title(f"per sample (lines connect cell types of one sample; n = {pv.shape[0]} samples)",
                 loc="left", fontsize=7.5)
    for ct in ["Cone_photoreceptors", "Rod_photoreceptors", "Precursors", "Amacrine_cells", "Muller_glia"]:
        v = d[d.cell_type == ct].sort_values("age_week")
        med = v.groupby("age_week")["index"].median()
        a2.plot(med.index, med.values, "-o", ms=3, lw=1, color=NEUR.get(ct, "#f47230"),
                label=ct.replace("_", " "))
    a2.set_xlabel("organoid age (weeks)")
    a2.set_ylabel("median index across samples")
    a2.set_ylim(0, 1)
    a2.legend(frameon=False, fontsize=6, loc="center right")
    a2.set_title("age", loc="left", fontsize=7.5)
    os.makedirs(CONFIG["OUT_DIR"], exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(f"{CONFIG['OUT_DIR']}/figF_microexon_index_by_sample.{ext}", dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()
