#!/usr/bin/env python3
"""
Which samples form a clean developmental timecourse?

    python -m bd_retorg.sample_select --depth raw
    python -m bd_retorg.sample_select --depth raw --per-stage 3 6 3

The target shape is early (w20) -> intermediate (w26-w32) -> mature (w38), and
the question is which organoids actually behave that way in the data rather
than only on the sheet.

How a sample is scored, per cell type:

1. Pseudobulk that cell type in every sample (mean of the joint object's
   log-normalised matrix over that sample's cells of that type).
2. Leave the sample out. From the OTHER samples only, correlate every gene
   with the recorded week and take the strongest ones as an age axis.
3. Project the held-out sample onto that axis and see where it lands.

Because the axis never sees the sample it scores, a sample cannot flatter
itself, and a sample that sits at the wrong end is genuinely off-trend rather
than merely influential. Averaging the rank error over cell types gives one
number per sample: how well it behaves like its recorded age.

Reads   <OUTPUT_ROOT>/<depth>/comparison/joint/joint_processed.h5ad
Writes  <OUTPUT_ROOT>/<depth>/comparison/sample_selection/
"""
import os
import sys
import time
import argparse
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from . import config as C
from .timecourse import (WEEK_KEY, TYPE_KEY, BATCH_KEY, SAMPLE_KEY,
                         stage_of, STAGE_ORDER, _print, _header, _f,
                         load_joint, _series_colours)
from . import timecourse as _tc

warnings.filterwarnings("ignore")

# ================================ CONFIG ==================================

MIN_CELLS_PER_SAMPLE_TYPE = 25   # a sample enters a cell type's ranking above this
MIN_SAMPLES_PER_TYPE = 8         # a cell type is only used if this many samples qualify
TOP_GENES = 200                  # genes forming the age axis, per cell type
MIN_TYPES_SCORED = 3             # a sample needs this many cell types to be ranked

# how many samples to recommend per stage
PER_STAGE = {"early": 3, "intermediate": 6, "mature": 3}
PREFER_DISTINCT_WEEKS = True     # spread the intermediate picks over weeks
PREFER_DISTINCT_BATCHES = True   # and over organoid batches where possible

FIGURE_DPI = 150
RANDOM_SEED = 0

# ==========================================================================


def pseudobulk_by_type(adata):
    """{cell type: (samples x genes) mean log-normalised expression}."""
    from scipy.sparse import issparse

    X = adata.X
    types = adata.obs[TYPE_KEY].astype(str).to_numpy()
    samples = adata.obs[SAMPLE_KEY].astype(str).to_numpy()
    out = {}
    for t in pd.unique(types):
        mt = types == t
        rows, names = [], []
        for s in pd.unique(samples[mt]):
            m = mt & (samples == s)
            if m.sum() < MIN_CELLS_PER_SAMPLE_TYPE:
                continue
            Xi = X[m]
            mu = np.asarray(Xi.mean(axis=0)).ravel() if issparse(Xi) \
                else np.asarray(Xi).mean(axis=0)
            rows.append(mu)
            names.append(s)
        if len(names) >= MIN_SAMPLES_PER_TYPE:
            out[t] = pd.DataFrame(np.vstack(rows), index=names,
                                  columns=adata.var_names)
    return out


def loo_scores(P, weeks, top_genes=TOP_GENES):
    """Leave-one-out position of each sample on an age axis built without it."""
    S = P.to_numpy(float)
    w = np.asarray(weeks, float)
    n = len(S)
    scores = np.full(n, np.nan)
    for i in range(n):
        keep = np.ones(n, bool)
        keep[i] = False
        if len(np.unique(w[keep])) < 3:
            continue
        A = S[keep]
        wa = w[keep]
        mu, sd = A.mean(0), A.std(0)
        sd[sd == 0] = 1.0
        Z = (A - mu) / sd
        wz = (wa - wa.mean())
        if wz.std() == 0:
            continue
        r = (Z * wz[:, None]).sum(0) / (len(wa) * Z.std(0).clip(1e-9) * wz.std())
        r = np.nan_to_num(r)
        k = min(top_genes, (np.abs(r) > 0).sum())
        if k < 10:
            continue
        idx = np.argsort(-np.abs(r))[:k]
        # project the held-out sample, standardised on the other samples only
        z_i = (S[i] - mu) / sd
        scores[i] = float(np.dot(z_i[idx], r[idx]) / np.abs(r[idx]).sum())
    return scores


def _rank01(v):
    v = np.asarray(v, float)
    ok = np.isfinite(v)
    out = np.full(len(v), np.nan)
    if ok.sum() < 2:
        return out
    r = pd.Series(v[ok]).rank(method="average").to_numpy()
    out[ok] = (r - 1) / (ok.sum() - 1)
    return out


def score_samples(adata):
    """One row per (cell type, sample): LOO age score and its rank error."""
    meta = (adata.obs[[SAMPLE_KEY, WEEK_KEY] +
                      ([BATCH_KEY] if BATCH_KEY in adata.obs else [])]
            .astype({SAMPLE_KEY: str}).groupby(SAMPLE_KEY, observed=True).first())
    pb = pseudobulk_by_type(adata)
    _print(f"  {len(pb)} cell types with at least {MIN_SAMPLES_PER_TYPE} samples "
           f"of {MIN_CELLS_PER_SAMPLE_TYPE}+ cells")

    rows = []
    for t, P in pb.items():
        w = meta.loc[P.index, WEEK_KEY].to_numpy(float)
        sc = loo_scores(P, w)
        pred, true = _rank01(sc), _rank01(w)
        for s, sci, pr, tr, wi in zip(P.index, sc, pred, true, w):
            rows.append({"cell_type": t, "sample": s, "week": wi,
                         "stage": stage_of(wi), "loo_score": sci,
                         "predicted_rank": pr, "week_rank": tr,
                         "rank_error": abs(pr - tr) if np.isfinite(pr) else np.nan,
                         "n_cells": np.nan})
        _print(f"    {t:26s} {len(P):>3} samples, "
               f"rho(score, week) = {_f(pd.Series(sc).corr(pd.Series(w), method='spearman'))}")
    return pd.DataFrame(rows), meta


def summarise(long, meta):
    """One row per sample: how well it behaves like its recorded age."""
    g = long.dropna(subset=["rank_error"]).groupby("sample", observed=True)
    out = g.agg(n_types=("cell_type", "nunique"),
                mean_rank_error=("rank_error", "mean"),
                median_rank_error=("rank_error", "median"),
                mean_predicted_rank=("predicted_rank", "mean"))
    out["week"] = meta.loc[out.index, WEEK_KEY]
    out["stage"] = [stage_of(w) for w in out["week"]]
    if BATCH_KEY in meta:
        out["batch"] = meta.loc[out.index, BATCH_KEY]
    # 1 = sits exactly where its week says, 0 = at the opposite end
    out["timecourse_fit"] = 1.0 - 2.0 * out["mean_rank_error"].clip(0, 0.5)
    out = out[out["n_types"] >= MIN_TYPES_SCORED]
    return out.sort_values("timecourse_fit", ascending=False)


def recommend(summary, per_stage=None):
    """Pick a set spanning early -> intermediate -> mature.

    Fit comes first; among samples that fit, spreading over weeks and over
    organoid batches is preferred, so the chosen series is not one batch
    wearing three different week labels.
    """
    per_stage = per_stage or PER_STAGE
    picks = []
    for stage in STAGE_ORDER:
        pool = summary[summary["stage"] == stage].copy()
        if pool.empty:
            _print(f"  ! no samples in stage '{stage}'")
            continue
        want = int(per_stage.get(stage, 3))
        chosen, used_weeks, used_batches = [], set(), set()
        for _ in range(min(want, len(pool))):
            cand = pool.drop(index=[c for c in chosen], errors="ignore")
            if cand.empty:
                break
            bonus = np.zeros(len(cand))
            if PREFER_DISTINCT_WEEKS:
                bonus += 0.10 * np.array([w not in used_weeks
                                          for w in cand["week"]], float)
            if PREFER_DISTINCT_BATCHES and "batch" in cand:
                bonus += 0.05 * np.array([b not in used_batches
                                          for b in cand["batch"]], float)
            pick = cand.index[int(np.argmax(cand["timecourse_fit"].to_numpy() + bonus))]
            chosen.append(pick)
            used_weeks.add(cand.loc[pick, "week"])
            if "batch" in cand:
                used_batches.add(cand.loc[pick, "batch"])
        picks.extend(chosen)
    rec = summary.loc[picks].copy()
    rec["stage"] = pd.Categorical(rec["stage"], STAGE_ORDER, ordered=True)
    return rec.sort_values(["stage", "week"])


def plot_selection(long, summary, rec, out_dir):
    fig, axes = plt.subplots(1, 2, figsize=(16, max(5, 0.22 * len(summary) + 3)))

    # left: LOO score against recorded week, one line per cell type
    types = sorted(long["cell_type"].unique())
    cols = _series_colours(max(len(types), 2))
    for t, c in zip(types, cols):
        d = long[long["cell_type"] == t].dropna(subset=["loo_score"])
        if d.empty:
            continue
        m = d.groupby("week", observed=True)["predicted_rank"].mean()
        axes[0].plot(m.index, m.to_numpy(), marker="o", ms=4, lw=1.4, color=c,
                     alpha=0.85, label=t)
    axes[0].set_xlabel("recorded week")
    axes[0].set_ylabel("mean leave-one-out age rank")
    axes[0].set_title("Does the age axis track the calendar, per cell type?",
                      fontsize=11)
    axes[0].legend(fontsize=7, frameon=False, ncol=2)
    axes[0].grid(alpha=0.3)

    # right: per-sample fit, chosen samples marked
    d = summary.sort_values(["stage", "week", "timecourse_fit"])
    y = np.arange(len(d))
    stage_col = {"early": "navy", "intermediate": "olive", "mature": "crimson",
                 "unknown": "grey"}
    axes[1].barh(y, d["timecourse_fit"],
                 color=[stage_col.get(s, "grey") for s in d["stage"]])
    for i, s in enumerate(d.index):
        if s in rec.index:
            axes[1].plot(d["timecourse_fit"].iloc[i] + 0.03, i, marker="*",
                         ms=11, color="black")
    axes[1].set_yticks(y)
    axes[1].set_yticklabels([f"{s}  w{w:g}" for s, w in zip(d.index, d["week"])],
                            fontsize=7)
    axes[1].set_xlabel("timecourse fit  (1 = sits exactly where its week says)")
    axes[1].set_title("Per-sample fit; ★ = recommended", fontsize=11)
    axes[1].grid(axis="x", alpha=0.3)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "sample_timecourse_fit.png"),
                dpi=FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def run(adata, out_dir, per_stage=None):
    os.makedirs(out_dir, exist_ok=True)
    t0 = time.time()

    _header("PER-CELL-TYPE AGE AXES (leave-one-out)")
    long, meta = score_samples(adata)
    long.to_csv(os.path.join(out_dir, "sample_scores_by_celltype.csv"), index=False)

    _header("PER-SAMPLE FIT")
    summary = summarise(long, meta)
    summary.to_csv(os.path.join(out_dir, "sample_fit_scores.csv"))
    _print(summary[["week", "stage", "n_types", "timecourse_fit"]]
           .head(20).to_string())

    _header("RECOMMENDED TIMECOURSE")
    rec = recommend(summary, per_stage)
    rec.to_csv(os.path.join(out_dir, "sample_selection_recommended.csv"))
    for stage in STAGE_ORDER:
        block = rec[rec["stage"] == stage]
        if block.empty:
            continue
        _print(f"  {stage}:")
        for s, r in block.iterrows():
            b = f", {r['batch']}" if "batch" in r else ""
            _print(f"    {s:12s} w{r['week']:g}{b}   fit={r['timecourse_fit']:.2f} "
                   f"over {int(r['n_types'])} cell types")
    _print("\n  run the timecourse on exactly this set with:\n"
           f"    python -m bd_retorg.timecourse --depth <depth> \\\n"
           f"        --samples {' '.join(rec.index)} \\\n"
           f"        --out <output-root>/<depth>/comparison/timecourse_selected")

    plot_selection(long, summary, rec, out_dir)
    _print(f"\n  done in {(time.time()-t0)/60:.1f} min -> {out_dir}")
    return summary, rec


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--output-root", default=C.OUTPUT_ROOT)
    p.add_argument("--depth", default="raw")
    p.add_argument("--input", default=None)
    p.add_argument("--out", default=None)
    p.add_argument("--set-week", nargs="*", default=None, metavar="SAMPLE=WEEK",
                   help="correct a sample's week without rebuilding the joint")
    p.add_argument("--set-obs", nargs="+", default=None,
                   metavar=("COLUMN", "SAMPLE=VALUE"),
                   help="correct any obs column for a sample")
    p.add_argument("--per-stage", nargs=3, type=int, default=None,
                   metavar=("EARLY", "INTERMEDIATE", "MATURE"),
                   help="how many samples to recommend per stage")
    args = p.parse_args(argv)

    for item in (args.set_week or []):
        k, _, v = item.partition("=")
        _tc.WEEK_OVERRIDES[k.strip()] = float(v)
    if args.set_obs:
        col, *pairs = args.set_obs
        for item in pairs:
            k, _, v = item.partition("=")
            _tc.OBS_OVERRIDES.setdefault(col, {})[k.strip()] = v

    tag = "raw" if args.depth == "raw" else f"ds{int(args.depth)}"
    joint = args.input or os.path.join(args.output_root, tag, "comparison",
                                       "joint", "joint_processed.h5ad")
    out_dir = args.out or os.path.join(args.output_root, tag, "comparison",
                                       "sample_selection")
    per_stage = None
    if args.per_stage:
        per_stage = dict(zip(STAGE_ORDER, args.per_stage))

    _header(f"SAMPLE SELECTION — {tag}")
    if not os.path.exists(joint):
        raise SystemExit(f"{joint} not found — run the joint analysis first")
    adata = load_joint(joint)
    run(adata, out_dir, per_stage)
    return 0


if __name__ == "__main__":
    sys.exit(main())
