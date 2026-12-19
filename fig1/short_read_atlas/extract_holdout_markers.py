#!/usr/bin/env python3
"""Per-cell expression of canonical markers that NO scoring panel uses.

Why this exists: the cell-type labels come from argmax over
config.RETINAL_MARKERS, so a dot plot of those 80 genes shows that cells
scoring high for rod markers express rod markers. True, and worth showing, but
it is confirmatory, not independent. This extracts a second, disjoint set of
canonical markers so the same plot can be drawn as a real check: if the labels
are right, held-out markers must line up with them too, and nothing in the
labelling could have forced that.

The gene set is asserted disjoint from config.RETINAL_MARKERS at startup, so a
gene quietly added to a scoring panel later cannot silently turn this back into
a circular plot.

Writes, next to each joint object, in the same format as marker_expression.npz:
    <joint_dir>/holdout_expression.npz
        genes, expr (cells x genes, log-normalised), cells,
        panel_names, panel_genes

Then draw it with:
    python make_atlas_panels.py --markers holdout --only-dotplot

Run from data/BD_SR_analysis so `bd_retorg` imports:
    cd data/BD_SR_analysis && python extract_holdout_markers.py
    python extract_holdout_markers.py --only raw:all
"""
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
from rescore_joint_celltypes import joint_counts, CONFIG as RESCORE  # noqa: E402

# ---------------------------------------------------------------- CONFIG ----
# Canonical markers per type, none of them in config.RETINAL_MARKERS.
# Horizontal cells are the thin panel here: almost every specific HC marker
# (ONECUT1/2, LHX1, CALB1) is already used for scoring, so CALB2 and SEPTIN4
# are the best available and both are shared with amacrine cells. Say so in the
# legend rather than present that row as strong evidence.
HOLDOUT_PANELS = {
    "Rod_photoreceptors":       ["PDE6B", "PRPH2", "CNGB1"],
    "Cone_photoreceptors":      ["PDE6H", "GNGT2", "RXRG"],
    "Photoreceptor_precursors": ["PRDM1", "RAX2", "SAMD7"],
    "Bipolar_cells":            ["GRIK1", "PCP2", "ISL1"],
    "Amacrine_cells":           ["SLC18A3", "TH", "ELAVL3"],
    "Horizontal_cells":         ["CALB2", "SEPTIN4"],
    "Retinal_ganglion_cells":   ["NEFM", "ELAVL4", "RBPMS2"],
    "Muller_glia":              ["AQP4", "DKK3", "CRYM"],
    "RPE_cells":                ["TTR", "SERPINF1", "PMEL"],
    "Retinal_progenitors":      ["CCND1", "SFRP2", "ASCL1"],
    "Microglia":                ["C1QA", "C1QB", "PTPRC"],
    "Cycling_cells":            ["CENPF", "UBE2C", "CCNB2"],
}
CONFIG = {
    "input_dir": RESCORE["input_dir"],
    "runs": RESCORE["runs"],
    "embedding_name": RESCORE["embedding_name"],
    "out_name": "holdout_expression.npz",
    "coverage_name": "holdout_panel_coverage.json",
    # stop rather than write a panel the assay cannot support
    "min_genes_per_panel": 1,
}
# -----------------------------------------------------------------------------


def check_disjoint():
    used = {g for gs in C.RETINAL_MARKERS.values() for g in gs}
    clash = {t: [g for g in gs if g in used] for t, gs in HOLDOUT_PANELS.items()}
    clash = {t: gs for t, gs in clash.items() if gs}
    if clash:
        raise SystemExit(
            "HOLDOUT_PANELS overlaps config.RETINAL_MARKERS, which would make "
            f"this plot circular again: {clash}. Remove those genes.")
    n = sum(len(v) for v in HOLDOUT_PANELS.values())
    print(f"  {n} held-out genes over {len(HOLDOUT_PANELS)} panels, "
          f"none of the {len(used)} scoring genes among them")


def normalise(joint):
    """The joint step's normalisation, so values are comparable to the panel layer."""
    import scanpy as sc

    joint.X = joint.X.astype(np.dtype(getattr(C, "JOINT_DTYPE", "float32")))
    sc.pp.normalize_total(joint, target_sum=C.NORM_TARGET_SUM)
    sc.pp.log1p(joint)
    return joint


def run_one(name, level, joint_dir, all_samples, cfg):
    print(f"\n=== {name}  ({joint_dir})")
    emb = pd.read_csv(os.path.join(joint_dir, cfg["embedding_name"]),
                      usecols=["cell", "sample"], index_col="cell",
                      low_memory=False)
    samples = sorted(emb["sample"].astype(str).unique())
    joint = joint_counts(emb.index, samples, level, all_samples)

    wanted = [g for gs in HOLDOUT_PANELS.values() for g in gs]
    have = [g for g in dict.fromkeys(wanted) if g in joint.var_names]
    missing = [g for g in dict.fromkeys(wanted) if g not in joint.var_names]
    if missing:
        print(f"    absent from the matrix: {', '.join(missing)}")
    thin = {t: [g for g in gs if g in have] for t, gs in HOLDOUT_PANELS.items()}
    short = {t: gs for t, gs in thin.items() if len(gs) < cfg["min_genes_per_panel"]}
    if short:
        raise RuntimeError(f"{name}: no held-out gene survives for {list(short)}")

    joint = joint[:, have].copy()
    gc.collect()
    joint = normalise(joint)
    X = joint.X
    expr = np.asarray(X.todense() if hasattr(X, "todense") else X,
                      dtype=np.float32)
    cells = [str(c) for c in joint.obs_names]
    del joint
    gc.collect()

    for g, col in zip(have, expr.T):
        print(f"    {g:9} detected in {100 * (col > 0).mean():5.2f}% of cells")

    dst = os.path.join(joint_dir, cfg["out_name"])
    np.savez_compressed(
        dst,
        genes=np.array(have, dtype="U"),
        expr=expr.astype(np.float16),
        cells=np.array(cells, dtype="U"),
        panel_names=np.array(list(thin.keys()), dtype="U"),
        panel_genes=np.array([";".join(thin[t]) for t in thin], dtype="U"))
    print(f"    wrote {dst}  ({len(cells):,} cells x {len(have)} genes)")

    cov = os.path.join(joint_dir, cfg["coverage_name"])
    with open(cov, "w", encoding="utf-8") as fh:
        json.dump({"run": name, "joint_dir": joint_dir,
                   "n_cells": len(cells), "n_samples": len(samples),
                   "panels": thin, "available": have, "missing": missing,
                   "disjoint_from": "config.RETINAL_MARKERS"}, fh, indent=2)
    print(f"    wrote {cov}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--only", nargs="+", default=None,
                   help="subset of runs, e.g. raw:all ds3000:all")
    args = p.parse_args()
    cfg = CONFIG
    check_disjoint()
    all_samples, _ = io_utils.find_samples(cfg["input_dir"])
    runs = {k: v for k, v in cfg["runs"].items() if not args.only or k in args.only}
    for name, (level, joint_dir) in runs.items():
        run_one(name, level, joint_dir, all_samples, cfg)


if __name__ == "__main__":
    main()
