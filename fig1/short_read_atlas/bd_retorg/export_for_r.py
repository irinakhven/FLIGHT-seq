#!/usr/bin/env python3
"""
Export each unit's re-embedded data for the R trajectory tools.

    python -m bd_retorg.export_for_r --depth raw
    python -m bd_retorg.export_for_r --depth raw --units Photoreceptor_lineage
    python -m bd_retorg.export_for_r --depth raw --cells 12000

Slingshot and Monocle3 are given exactly the embedding scanpy used — the same
HVG selection, the same PCA, the same UMAP, the same leiden clusters — so a
difference in the result is a difference between the trajectory methods and not
between two independent preprocessing runs.

Per unit it writes:

    matrix.mtx.gz      genes x cells, log1p-normalised (the joint object's X)
    genes.txt          gene symbols, one per line, matching matrix rows
    cells.txt          cell barcodes, matching matrix columns
    obs.csv            sample, week, stage, batch, cell type, leiden, DPT
    pca.csv  umap.csv  the unit's own embedding
    unit.json          cell and gene counts, the week list, the root cluster

Reads   <OUTPUT_ROOT>/<depth>/comparison/joint/joint_processed.h5ad
Writes  <OUTPUT_ROOT>/<depth>/comparison/r_export/<unit>/
"""
import os
import gc
import sys
import json
import gzip
import time
import argparse
import warnings
import numpy as np
import pandas as pd

from . import config as C
from . import timecourse as T

warnings.filterwarnings("ignore")

# ================================ CONFIG ==================================

# Which units to export. Lineage groups by default — a trajectory only makes
# sense where a precursor and what it becomes are in the same embedding.
DEFAULT_UNITS = ["Photoreceptor_lineage", "Progenitor_glia", "Interneurons"]

# Cells per unit. Trajectory fitting saturates well below the full set, and R
# holds the matrix densely in places, so this is the main runtime control.
CELLS_PER_UNIT = 8000
LEIDEN_RES = 0.6
MIN_CELLS = 500

# --counts additionally writes raw counts for the exported cells, read back from
# the per-sample source matrices. Only with these can R normalise for itself; the
# joint object holds log-normalised HVG values and no counts.
COUNTS_MIN_CELL_FRAC = 0.01   # keep genes detected in this share of the unit

# ==========================================================================


def write_mtx(X, path):
    """Matrix Market, genes x cells, gzipped — Matrix::readMM(gzfile(...))."""
    from scipy.sparse import coo_matrix, issparse
    M = X.T                                  # cells x genes -> genes x cells
    M = coo_matrix(M) if issparse(M) else coo_matrix(np.asarray(M))
    M.sum_duplicates()
    with gzip.open(path, "wt") as fh:
        fh.write("%%MatrixMarket matrix coordinate real general\n")
        fh.write(f"{M.shape[0]} {M.shape[1]} {M.nnz}\n")
        rows, cols, vals = M.row + 1, M.col + 1, M.data
        step = 500_000
        for i in range(0, M.nnz, step):
            chunk = "".join(f"{r} {c} {v:.5g}\n" for r, c, v in
                            zip(rows[i:i+step], cols[i:i+step], vals[i:i+step]))
            fh.write(chunk)
    return M.shape, M.nnz


def _barcode_candidates(cell, sample):
    """The forms a joint cell name can take in its source sample."""
    out = [cell]
    if cell.startswith(sample + ":"):
        out.append(cell[len(sample) + 1:])
    out += [c.rsplit("-", 1)[0] for c in list(out) if "-" in c]
    seen, uniq = set(), []
    for c in out:
        if c not in seen:
            seen.add(c); uniq.append(c)
    return uniq


def export_counts_all(unit_obs, out_root, min_frac=COUNTS_MIN_CELL_FRAC):
    """Raw counts for the exported cells of every unit, in one pass.

    The source matrices are read once each and served to all units at the same
    time — a unit's 8,000 cells are spread over most of the 97 samples, so
    reading per unit would read every sample three times over.

    The joint object writes cells as "<sample>:<barcode>", and anndata appends a
    "-N" suffix where a name still collides, so each cell is matched back to its
    source by trying the name as-is, then without the sample prefix, then
    without the suffix. The match rate is reported per unit: a low one means the
    export should not be trusted.
    """
    from scipy.sparse import csr_matrix, vstack
    from . import io_utils

    T._header("RAW COUNTS")
    samples, _skipped = io_utils.find_samples()
    want = {}
    for unit, obs in unit_obs.items():
        for pos, (cell, smp) in enumerate(zip(obs["cell"], obs["sample"])):
            want.setdefault(str(smp), []).append((unit, pos, cell))

    blocks = {u: [] for u in unit_obs}        # (positions, matrix) per sample
    genes_ref, missing = None, []
    t0 = time.time()
    for k, (smp, items) in enumerate(sorted(want.items()), 1):
        info = samples.get(smp)
        if info is None:
            missing.append(smp)
            continue
        a = io_utils.load_sample(info, verbose=False)
        if genes_ref is None:
            genes_ref = a.var_names
        elif not a.var_names.equals(genes_ref):
            a = a[:, genes_ref]
        have = pd.Index(a.obs_names)
        X = csr_matrix(a.X)
        by_unit = {}
        for unit, pos, cell in items:
            j = -1
            for cand in _barcode_candidates(cell, smp):
                j = have.get_indexer([cand])[0]
                if j >= 0:
                    break
            if j >= 0:
                by_unit.setdefault(unit, ([], []))[0].append(pos)
                by_unit[unit][1].append(j)
        for unit, (pos, idx) in by_unit.items():
            blocks[unit].append((np.array(pos), X[idx]))
        del a, X
        gc.collect()
        if k % 10 == 0 or k == len(want):
            T._print(f"  {k}/{len(want)} samples read ({(time.time()-t0)/60:.1f} min)")
    if missing:
        T._print(f"  ! no source folder for: {', '.join(sorted(set(missing)))}")

    out = {}
    for unit, obs in unit_obs.items():
        if not blocks[unit]:
            T._print(f"  {unit}: no counts recovered")
            continue
        pos = np.concatenate([p for p, _ in blocks[unit]])
        X = vstack([m for _, m in blocks[unit]]).tocsr()
        order = np.argsort(pos)               # back into the exported cell order
        X = X[order]
        kept = obs["cell"].to_numpy()[pos[order]]
        rate = len(kept) / len(obs)

        keep_genes = (np.asarray((X > 0).sum(axis=0)).ravel()
                      >= max(3, min_frac * X.shape[0]))
        X = X[:, keep_genes]
        genes = np.asarray(genes_ref)[keep_genes]

        d = os.path.join(out_root, unit)
        shape, nnz = write_mtx(X, os.path.join(d, "counts.mtx.gz"))
        with open(os.path.join(d, "counts_genes.txt"), "w") as fh:
            fh.write("\n".join(map(str, genes)) + "\n")
        with open(os.path.join(d, "counts_cells.txt"), "w") as fh:
            fh.write("\n".join(map(str, kept)) + "\n")
        T._print(f"  {unit}: {shape[0]:,} genes x {shape[1]:,} cells, {nnz:,} "
                 f"non-zero ({rate:.0%} of cells matched back to their source)")
        if rate < 0.95:
            T._print("    ! under 95% matched - check the barcodes before using this")
        out[unit] = {"counts_genes": int(shape[0]), "counts_cells": int(shape[1]),
                     "counts_nnz": int(nnz), "counts_match_rate": round(rate, 4)}
        blocks[unit] = None
        gc.collect()
    return out


def export_unit(adata, label, members, out_root, cells=None):
    import scanpy as sc

    cells = cells or CELLS_PER_UNIT
    types = adata.obs[T.TYPE_KEY].astype(str).to_numpy()
    m = np.isin(types, members)
    n = int(m.sum())
    if n < MIN_CELLS:
        T._print(f"  {label:26s} skipped ({n:,} cells)")
        return None

    use = m if (not cells or n <= cells) else T._cap_cells(m, adata.obs, cells)
    T._print(f"  {label:26s} {n:,} cells -> exporting {int(use.sum()):,}")

    sub = adata[use].copy()
    sub = T.reembed(sub, label)
    sc.pp.neighbors(sub, n_neighbors=min(T.REEMBED_NEIGHBORS, sub.n_obs - 1),
                    n_pcs=min(T.REEMBED_PCS, sub.obsm["X_pca"].shape[1]))
    sc.tl.umap(sub, random_state=T.RANDOM_SEED)
    try:
        sc.tl.leiden(sub, resolution=LEIDEN_RES, key_added="leiden",
                     flavor="igraph", n_iterations=2, directed=False)
    except TypeError:
        sc.tl.leiden(sub, resolution=LEIDEN_RES, key_added="leiden")

    # scanpy's own pseudotime, exported so the R tools can be compared against
    # it rather than only against the week labels
    try:
        pt, _ = T.run_dpt(sub, label, rebuild_graph=False)
        sub.obs["dpt_pseudotime"] = pt
    except Exception as exc:
        T._print(f"    DPT skipped: {exc}")

    # the same rooting rule the python side uses, expressed as a cluster so
    # Slingshot and Monocle3 can both start there
    weeks = pd.to_numeric(sub.obs[T.WEEK_KEY], errors="coerce").to_numpy()
    w0 = np.nanmin(weeks)
    share = (pd.crosstab(sub.obs["leiden"], weeks == w0, normalize="index")
             .reindex(columns=[True]).fillna(0.0)[True])
    root_cluster = str(share.idxmax())

    d = os.path.join(out_root, label)
    os.makedirs(d, exist_ok=True)
    shape, nnz = write_mtx(sub.X, os.path.join(d, "matrix.mtx.gz"))
    with open(os.path.join(d, "genes.txt"), "w") as fh:
        fh.write("\n".join(map(str, sub.var_names)) + "\n")
    with open(os.path.join(d, "cells.txt"), "w") as fh:
        fh.write("\n".join(map(str, sub.obs_names)) + "\n")

    obs = pd.DataFrame({
        "cell": sub.obs_names,
        "sample": sub.obs[T.SAMPLE_KEY].astype(str).to_numpy(),
        "week": weeks,
        "stage": [T.stage_of(w) for w in weeks],
        "batch": (sub.obs[T.BATCH_KEY].astype(str).to_numpy()
                  if T.BATCH_KEY in sub.obs else ""),
        "cell_type": sub.obs[T.TYPE_KEY].astype(str).to_numpy(),
        "leiden": sub.obs["leiden"].astype(str).to_numpy()})
    if "dpt_pseudotime" in sub.obs:
        obs["dpt"] = sub.obs["dpt_pseudotime"].to_numpy()
    obs.to_csv(os.path.join(d, "obs.csv"), index=False)

    npc = min(30, sub.obsm["X_pca"].shape[1])
    pd.DataFrame(np.asarray(sub.obsm["X_pca"])[:, :npc],
                 index=sub.obs_names,
                 columns=[f"PC{i+1}" for i in range(npc)]
                 ).to_csv(os.path.join(d, "pca.csv"))
    pd.DataFrame(np.asarray(sub.obsm["X_umap"]), index=sub.obs_names,
                 columns=["UMAP1", "UMAP2"]).to_csv(os.path.join(d, "umap.csv"))

    info = {"unit": label, "members": members,
            "n_cells": int(sub.n_obs), "n_genes": int(sub.n_vars),
            "n_cells_available": n, "nnz": int(nnz),
            "weeks": sorted(float(w) for w in pd.unique(weeks[np.isfinite(weeks)])),
            "root_week": float(w0), "root_cluster": root_cluster,
            "n_clusters": int(sub.obs["leiden"].nunique()),
            "leiden_resolution": LEIDEN_RES,
            "expression": "log1p-normalised (not counts)",
            "harmony": (T.HARMONY_KEY if T.REEMBED_HARMONY else None),
            "pca": ("Harmony-corrected" if T.REEMBED_HARMONY else "uncorrected")}
    json.dump(info, open(os.path.join(d, "unit.json"), "w"), indent=2)
    T._print(f"    {shape[0]:,} genes x {shape[1]:,} cells, {nnz:,} non-zero; "
             f"{info['n_clusters']} clusters, root = cluster {root_cluster} "
             f"(week {w0:g})")
    del sub
    gc.collect()
    return info, obs


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--output-root", default=C.OUTPUT_ROOT)
    p.add_argument("--depth", default="raw")
    p.add_argument("--input", default=None)
    p.add_argument("--out", default=None)
    p.add_argument("--units", nargs="*", default=None,
                   help="unit names; lineage groups and single cell types both work")
    p.add_argument("--cells", type=int, default=None,
                   help=f"cells per unit (default {CELLS_PER_UNIT}, 0 = all)")
    p.add_argument("--samples", nargs="*", default=None)
    p.add_argument("--sample-file", default=None)
    p.add_argument("--set-week", nargs="*", default=None, metavar="SAMPLE=WEEK")
    p.add_argument("--harmony", action="store_true",
                   help="correct each unit's PCA with Harmony before exporting, so "
                        "Slingshot and Monocle3 see the integrated embedding")
    p.add_argument("--harmony-key", default=None)
    p.add_argument("--counts", action="store_true",
                   help="also export raw counts, so R can normalise for itself "
                        "(needed for a fully independent from-scratch run)")
    args = p.parse_args(argv)

    T.REEMBED_HARMONY = args.harmony
    if args.harmony_key:
        T.HARMONY_KEY = args.harmony_key

    for item in (args.set_week or []):
        k, _, v = item.partition("=")
        T.WEEK_OVERRIDES[k.strip()] = float(v)

    tag = "raw" if args.depth == "raw" else f"ds{int(args.depth)}"
    joint = args.input or os.path.join(args.output_root, tag, "comparison",
                                       "joint", "joint_processed.h5ad")
    out = args.out or os.path.join(args.output_root, tag, "comparison",
                                   "r_export" + ("_harmony" if args.harmony else ""))
    os.makedirs(out, exist_ok=True)

    T._header(f"EXPORT FOR R — {tag}"
              + (f"   Harmony on {T.HARMONY_KEY}" if args.harmony else "   uncorrected"))
    if not os.path.exists(joint):
        raise SystemExit(f"{joint} not found — run the joint analysis first")
    adata = T.load_joint(joint)

    wanted = args.samples
    if args.sample_file:
        with open(args.sample_file) as fh:
            wanted = [ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")]
    if wanted:
        adata = T.filter_samples(adata, wanted)

    present = set(adata.obs[T.TYPE_KEY].astype(str))
    names = args.units or DEFAULT_UNITS
    units = []
    for name in names:
        if name in T.LINEAGE_GROUPS:
            members = [x for x in T.LINEAGE_GROUPS[name] if x in present]
        elif name in present:
            members = [name]
        elif name.upper() == "ALL":
            members = sorted(present)
        else:
            T._print(f"  ! unknown unit '{name}' — not a cell type or lineage group")
            continue
        if members:
            units.append((name, members))

    t0 = time.time()
    infos, unit_obs = [], {}
    for lab, mem in units:
        r = export_unit(adata, lab, mem, out, args.cells)
        if r:
            infos.append(r[0])
            unit_obs[lab] = r[1]

    if args.counts and unit_obs:
        try:
            ci = export_counts_all(unit_obs, out)
            for info in infos:
                if info["unit"] in ci:
                    info.update(ci[info["unit"]])
                    json.dump(info, open(os.path.join(out, info["unit"],
                                                      "unit.json"), "w"), indent=2)
        except Exception as exc:
            import traceback; traceback.print_exc()
            T._print(f"  ! counts export failed: {exc}")
    json.dump({"units": infos, "depth": tag, "source": joint},
              open(os.path.join(out, "export.json"), "w"), indent=2)
    T._print(f"\n  {len(infos)} units in {(time.time()-t0)/60:.1f} min -> {out}")
    T._print(f"\n  next:  Rscript R/trajectories.R {out}")
    if args.counts:
        T._print(f"         Rscript R/trajectories.R {out} --from-scratch")
    return 0


if __name__ == "__main__":
    sys.exit(main())
