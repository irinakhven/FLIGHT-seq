"""Compare the timecourse calls of the three pooled groupings (std11, std13, std19).

    python compare_groupings.py      (after lr_isoform_timecourse.py for every group)

The groupings share most samples (std11 and std13 share 10, both sit inside std19) and each has its
own pooled catalogue, so chain ids differ. Isoforms are matched by gene + chain name (named after
the GENCODE v49 transcript the chain contains); unnamed / novel chains match only when the
name is identical. Per unit and pair of groupings:
  - isoforms tested in both, Spearman of the fitted w20 -> w38 usage change
  - moving isoforms (FDR or candidate tier) in A: share also moving in B, share same sign in B
Plus the tracked isoforms (TRACK) in every group and unit, and per sample the drop-one results.
Writes ROOT/comparison/*.csv and comparison.json (read by the page builder).
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import itertools
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

# =============================================================================
# CONFIG
# =============================================================================
ROOT = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled"
GROUPS = ["std11", "std13", "std19"]
OUT = os.path.join(ROOT, "comparison")
UNITS = ["All_cells", "Photoreceptor_lineage", "Photoreceptor_precursors", "Rod_photoreceptors",
         "Cone_photoreceptors", "Bipolar_cells", "Amacrine_cells", "Muller_glia", "Progenitor_glia",
         "Interneurons"]
TRACK = ["GNB5-201", "GNB5-202", "SNAP25-201", "SNAP25-202", "REEP6-201", "REEP6-202", "FDX2-202",
         "FDX2-203", "RHO-201", "OPA1-201"]
# =============================================================================


def load(group, unit):
    p = os.path.join(ROOT, group, "results", "units", f"{unit}_isoform_usage_timecourse.csv.gz")
    if not os.path.exists(p):
        return None
    d = pd.read_csv(p, low_memory=False)
    d["key"] = d["gene"].astype(str) + "|" + d["transcript_name"].astype(str)
    return d.drop_duplicates("key").set_index("key")


def main():
    os.makedirs(OUT, exist_ok=True)
    rows, track, counts = [], [], []
    tabs = {(g, u): load(g, u) for g in GROUPS for u in UNITS}
    for u in UNITS:
        for g in GROUPS:
            d = tabs[(g, u)]
            if d is None:
                continue
            counts.append(dict(unit=u, group=g, tested=len(d), fdr=int((d.tier == "fdr").sum()),
                               candidate=int((d.tier == "candidate").sum()),
                               usage_only_genes=int(d[d["class"] == "usage_only"].gene.nunique()),
                               pi0=round(min(1.0, (d.p > 0.5).mean() / 0.5), 3)))
            for name in TRACK:
                m = d[d.transcript_name == name]
                if len(m):
                    r = m.iloc[0]
                    us = {c[6:]: (None if pd.isna(r[c]) else round(float(r[c]), 4))
                          for c in d.columns if c.startswith("usage_")}
                    track.append(dict(unit=u, group=g, transcript_name=name, gene=r.gene,
                                      delta=float(r.delta_usage_w20_w38), p=float(r.p), fdr=float(r.fdr),
                                      tier=r.tier, gene_log2fc=float(r.gene_log2fc), gene_status=r.gene_status,
                                      usage=us))
        for a, b in itertools.permutations(GROUPS, 2):
            A, B = tabs[(a, u)], tabs[(b, u)]
            if A is None or B is None:
                continue
            both = A.index.intersection(B.index)
            mov = A.index[A.tier != "ns"]
            movb = mov.intersection(B.index)
            same = np.sign(A.loc[movb, "delta_usage_w20_w38"]) == np.sign(B.loc[movb, "delta_usage_w20_w38"])
            rho = stats.spearmanr(A.loc[both, "delta_usage_w20_w38"], B.loc[both, "delta_usage_w20_w38"]).statistic \
                if len(both) > 10 else np.nan
            rows.append(dict(unit=u, a=a, b=b, tested_both=len(both), rho_delta_usage=rho,
                             moving_a=len(mov), moving_a_tested_in_b=len(movb),
                             also_moving_in_b=int((B.loc[movb, "tier"] != "ns").sum()),
                             same_sign_in_b=int(same.sum()),
                             p05_same_sign_in_b=int((same & (B.loc[movb, "p"] <= 0.05)).sum())))
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(OUT, "pairwise_replication.csv"), index=False)
    C = pd.DataFrame(counts)
    C.to_csv(os.path.join(OUT, "calls_per_group.csv"), index=False)
    T = pd.DataFrame(track)
    T.to_json(os.path.join(OUT, "tracked_isoforms.json"), orient="records")
    # sensitivity summaries side by side
    sens = []
    for g in GROUPS:
        p = os.path.join(ROOT, g, "results", "sensitivity", "sensitivity_summary.csv")
        if os.path.exists(p):
            s = pd.read_csv(p)
            s.insert(0, "group", g)
            sens.append(s)
    S = pd.concat(sens, ignore_index=True) if sens else pd.DataFrame()
    S.to_csv(os.path.join(OUT, "sensitivity_all_groups.csv"), index=False)
    ax = []
    for g in GROUPS:
        p = os.path.join(ROOT, g, "results", "sensitivity", "axis_positions.csv")
        if os.path.exists(p):
            a = pd.read_csv(p)
            a.insert(0, "group", g)
            ax.append(a)
    AX = pd.concat(ax, ignore_index=True) if ax else pd.DataFrame()
    AX.to_csv(os.path.join(OUT, "axis_positions_all_groups.csv"), index=False)
    print(C.pivot(index="unit", columns="group", values="fdr"))
    if len(R):
        print(R[R.unit == "Photoreceptor_lineage"].round(3).to_string())


if __name__ == "__main__":
    main()
