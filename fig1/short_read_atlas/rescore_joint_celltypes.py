#!/usr/bin/env python3
"""
Recompute the per-cell cell-type panel scores of the joint objects, without
touching the embedding, clustering or labels on disk.

Why: joint.score_cell_types_joint() keeps only the winning label and drops the
score_<panel> columns, and the saved joint_processed.h5ad holds only the HVG
subset, so the scores cannot be read back. This rebuilds the exact joint count
matrix the joint step used (same loader, same depth, same QC filter, same
seed-0 cell cap, same outer concat), normalises it the same way and reruns the
same sc.tl.score_genes calls. It then checks that argmax of the recomputed
scores reproduces the stored predicted_cell_type before writing anything.

It also records raw-UMI detection for RAW_GENE_PANEL while the raw matrix is in
memory, because the RGC marker review in refine_explorer_labels.py is defined on
raw UMIs and rebuilding this matrix a second time just to read eleven genes
would cost as much as the scoring itself.

Writes, next to each joint object:
    <joint_dir>/cell_type_scores.csv.gz
        index = cell id (as in joint_embedding.csv.gz)
        sample, predicted_cell_type (stored), leiden_uncorrected,
        leiden_harmony, score_<panel> for every panel,
        det_<GENE> (0/1) for every RAW_GENE_PANEL gene the matrix carries
    <joint_dir>/raw_panel_coverage.json
        which panel genes were found and which were absent, so a gene that is
        missing from the assay is never read downstream as a gene that is silent

Run from data/BD_SR_analysis so `bd_retorg` imports:
    cd data/BD_SR_analysis && python rescore_joint_celltypes.py
    python rescore_joint_celltypes.py --only raw:all       # one run
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import gc
import sys
import json
import argparse
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bd_retorg import config as C                     # noqa: E402
from bd_retorg import io_utils                        # noqa: E402
from bd_retorg.run_analysis import _joint_source_for  # noqa: E402

# ---------------------------------------------------------------- CONFIG ----
CONFIG = {
    "input_dir": f"{_FLIGHTSEQ_DATA}/BD_SR_master/samples",
    # name -> (depth level as run_analysis takes it, joint dir)
    "runs": {
        "raw:all":       ("raw", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/raw/comparison/joint"),
        "ds3000:all":    (3000,  f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/ds3000/comparison/joint"),
        "raw:sheet2":    ("raw", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis_std/raw/comparison/joint"),
        "ds3000:sheet2": (3000,  f"{_FLIGHTSEQ_DATA}/BD_SR_analysis_std/ds3000/comparison/joint"),
    },
    "embedding_name": "joint_embedding.csv.gz",
    "out_name": "cell_type_scores.csv.gz",
    "coverage_name": "raw_panel_coverage.json",
    # stop if fewer than this share of cells get their stored label back
    "min_label_agreement": 0.98,

    # Genes whose per-cell raw UMI detection is recorded, for the RGC marker
    # review in refine_explorer_labels.py. POU4F3 is not in the BD WTA
    # reference and comes back absent; that is reported, not silently treated
    # as undetected.
    "raw_gene_panel": [
        "RBPMS", "POU4F1", "POU4F2", "POU4F3",      # RGC anchors
        "SLC17A6", "SNCG",                          # further RGC support
        "TFAP2A", "TFAP2B", "GAD1", "GAD2", "SLC6A9",   # competing amacrine
    ],
}
# ---------------------------------------------------------------------------


def joint_counts(cell_ids, samples, level, all_samples):
    """The joint step's raw-count matrix, restricted to the cells on disk."""
    import anndata as ad

    want = pd.Index(cell_ids)
    parts = []
    for i, sid in enumerate(samples, 1):
        src = _joint_source_for(sid, all_samples[sid], level)
        if src is None:
            raise RuntimeError(f"{sid}: no joint source (too few cells?)")
        src.obs = src.obs[[]].copy()
        src.obs_names = [f"{sid}:{bc}" for bc in src.obs_names]
        parts.append(src)
        print(f"    [{i}/{len(samples)}] {sid}: {src.n_obs:,} cells", flush=True)
    joint = ad.concat(parts, join="outer", label=None, index_unique=None,
                      fill_value=0)
    parts.clear()
    gc.collect()
    joint.obs_names_make_unique()
    missing = want.difference(joint.obs_names)
    if len(missing):
        raise RuntimeError(f"{len(missing):,} joint cells not rebuilt, "
                           f"e.g. {list(missing[:3])}")
    if joint.n_obs != len(want):
        print(f"    note: rebuilt {joint.n_obs:,} cells, joint has {len(want):,}; "
              f"scoring on the rebuilt set as the joint step did")
    return joint


def detect_raw(joint, genes):
    """Per-cell raw-UMI detection (at least one count) for a gene panel.

    Must be called before score(), which normalises and log1p's in place. A
    gene the matrix does not carry is returned in `missing` rather than as a
    column of zeros: "absent from the assay" and "detected in no cell" lead to
    opposite conclusions in a marker review, and only one of them is evidence.
    """
    import scipy.sparse as sp

    have = [g for g in genes if g in joint.var_names]
    missing = [g for g in genes if g not in joint.var_names]
    if missing:
        print(f"    panel genes absent from the matrix: {', '.join(missing)}")
    if not have:
        return pd.DataFrame(index=pd.Index(joint.obs_names)), have, missing

    sub = joint[:, have].X
    if sp.issparse(sub):
        sub = sub.tocsc()
    out = {}
    for i, g in enumerate(have):
        col = sub[:, i]
        vals = (np.asarray(col.todense()).ravel() if sp.issparse(col)
                else np.asarray(col).ravel())
        out[f"det_{g}"] = (vals >= 1).astype(np.uint8)
    det = pd.DataFrame(out, index=pd.Index(joint.obs_names))
    rate = {g: float(det[f"det_{g}"].mean()) for g in have}
    print("    detection rate: "
          + ", ".join(f"{g} {100*rate[g]:.2f}%" for g in have))
    return det, have, missing


def score(joint):
    """Exactly joint.embed_joint's normalisation + score_cell_types_joint."""
    import scanpy as sc

    joint.X = joint.X.astype(np.dtype(getattr(C, "JOINT_DTYPE", "float32")))
    sc.pp.normalize_total(joint, target_sum=C.NORM_TARGET_SUM)
    sc.pp.log1p(joint)
    available = set(joint.var_names)
    cols = []
    for cell_type, markers in C.RETINAL_MARKERS.items():
        present = [g for g in markers if g in available]
        if len(present) < C.MIN_MARKERS_FOR_SCORE:
            continue
        sc.tl.score_genes(joint, present, score_name=f"score_{cell_type}",
                          use_raw=False)
        cols.append(f"score_{cell_type}")
    return joint.obs[cols].copy()


def run_one(name, level, joint_dir, all_samples, cfg):
    print(f"\n=== {name}  ({joint_dir})")
    keep = {"cell", "sample", "predicted_cell_type", "leiden_uncorrected",
            "leiden_harmony"}
    emb = pd.read_csv(os.path.join(joint_dir, cfg["embedding_name"]),
                      usecols=lambda c: c in keep, index_col="cell",
                      low_memory=False)
    samples = sorted(emb["sample"].astype(str).unique())
    joint = joint_counts(emb.index, samples, level, all_samples)
    det, panel_have, panel_missing = detect_raw(joint, cfg["raw_gene_panel"])
    scores = score(joint)
    del joint
    gc.collect()

    scores = scores.reindex(emb.index)
    call = scores.idxmax(axis=1).str.replace("score_", "", regex=False)
    call[scores.max(axis=1) < C.UNKNOWN_SCORE_CUTOFF] = "Unknown"
    agree = float((call.values == emb["predicted_cell_type"].astype(str).values).mean())
    print(f"    recomputed label agrees with the stored one for {agree:.2%} of cells")
    if agree < cfg["min_label_agreement"]:
        raise RuntimeError(f"{name}: only {agree:.2%} agreement — scores do not "
                           f"reproduce the joint step, nothing written")

    out = emb[["sample", "predicted_cell_type", "leiden_uncorrected",
               "leiden_harmony"]].join(scores)
    if len(det.columns):
        det = det.reindex(out.index)
        if det.isna().any().any():
            raise RuntimeError(f"{name}: {int(det.isna().any(axis=1).sum()):,} "
                               f"cells have no raw-panel row")
        out = out.join(det.astype(np.uint8))
    dst = os.path.join(joint_dir, cfg["out_name"])
    out.to_csv(dst, compression="gzip", float_format="%.5g")
    print(f"    wrote {dst}  ({len(out):,} cells x {out.shape[1]} cols)")

    cov = os.path.join(joint_dir, cfg["coverage_name"])
    with open(cov, "w", encoding="utf-8") as fh:
        json.dump({"run": name, "joint_dir": joint_dir,
                   "n_cells": int(len(out)), "n_samples": len(samples),
                   "panel_requested": list(cfg["raw_gene_panel"]),
                   "panel_available": panel_have,
                   "panel_missing": panel_missing}, fh, indent=2)
    print(f"    wrote {cov}  ({len(panel_have)}/"
          f"{len(cfg['raw_gene_panel'])} panel genes available)")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--only", nargs="+", default=None,
                   help="subset of runs, e.g. raw:all ds3000:all")
    args = p.parse_args()
    cfg = CONFIG
    all_samples, _ = io_utils.find_samples(cfg["input_dir"])
    runs = {k: v for k, v in cfg["runs"].items() if not args.only or k in args.only}
    for name, (level, joint_dir) in runs.items():
        run_one(name, level, joint_dir, all_samples, cfg)


if __name__ == "__main__":
    main()
