#!/usr/bin/env python3
"""
One AnnData: every sample, raw integer counts, full metadata in .obs.

Nothing the pipeline writes carries all three at once —

    <root>/<depth>/comparison/joint/joint_processed.h5ad
        every sample and the full factor table, but X is log1p-normalised on
        the 3,000 joint HVGs and each sample is capped at JOINT_CELLS_PER_SAMPLE

    <root>/<depth>/samples/<id>/<id>_processed.h5ad
        raw counts in layers["raw_counts"] over the full gene space and every
        post-QC cell, but one file per sample and .obs carries only that
        sample's QC — none of the sheet factors

— so this stitches them together: counts from the per-sample objects, factors
from the sheet (with config.DERIVED_SAMPLES and config.FACTOR_OVERRIDES
applied), and the joint object's cell-type calls, clustering and UMAP joined on
for the cells that are in it.

    python -m bd_retorg.build_raw_object --dry-run
    python -m bd_retorg.build_raw_object --out data/BD_SR_analysis/organoids_raw.h5ad
    python -m bd_retorg.build_raw_object --cells-per-sample 2000   # joint-sized

The cells are the ones that passed QC, which is what every figure in this
project is built from. Pass --no-qc-filter to take every barcode the BD
pipeline called instead.
"""
import os
import gc
import sys
import time
import argparse
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from . import config as C
from . import io_utils, metadata


NOT_IN_JOINT = "not_in_joint_subsample"


def _print(*a):
    print(*a, flush=True)


def _mem():
    try:
        import resource
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return rss / 1e9 if sys.platform == "darwin" else rss / 1e6
    except Exception:
        return 0.0


# ---------------------------------------------------------------- per sample

def counts_from_processed(path):
    """(csr counts, obs, var_names) from a per-sample processed h5ad.

    .raw on that object is a second, log-normalised copy of the whole matrix;
    it is dropped before anything else is touched so the peak stays at roughly
    one sample rather than two.
    """
    import anndata as ad

    a = ad.read_h5ad(path)
    if "raw_counts" not in a.layers:
        del a
        gc.collect()
        return None
    a.raw = None
    X = a.layers["raw_counts"]
    X = X.tocsr() if hasattr(X, "tocsr") else csr_matrix(X)
    obs = a.obs.copy()
    var = np.asarray(a.var_names, dtype=object)
    del a
    gc.collect()
    return X, obs, var


def counts_from_source(info, apply_qc=True):
    """Fall back to the BD matrices when a sample has no processed object."""
    from . import qc as qc_module

    a = io_utils.load_sample(info, verbose=False)
    a = qc_module.annotate_qc(a)
    if apply_qc:
        a = qc_module.apply_filters(a)
    X = a.X.tocsr() if hasattr(a.X, "tocsr") else csr_matrix(a.X)
    obs = a.obs.copy()
    var = np.asarray(a.var_names, dtype=object)
    del a
    gc.collect()
    return X, obs, var


# ---------------------------------------------------------------- assembly

class Accumulator:
    """Grows one CSR across samples, mapping each sample's genes into a shared
    column space as it goes.

    A single pass and a single copy of the data: concatenating per-sample
    AnnDatas instead would hold the parts and the result at the same time.
    """

    def __init__(self, dtype=np.int32):
        self.dtype = np.dtype(dtype)
        self.gene_col = {}
        self.genes = []
        self.data, self.indices, self.counts = [], [], []
        self.obs_parts = []
        self.n_cells = 0
        self.max_count = 0

    def columns_for(self, var):
        out = np.empty(len(var), dtype=np.int32)
        for i, g in enumerate(var):
            c = self.gene_col.get(g)
            if c is None:
                c = len(self.genes)
                self.gene_col[g] = c
                self.genes.append(g)
            out[i] = c
        return out

    def add(self, sample, X, obs, var):
        cols = self.columns_for(var)
        X = X.tocsr()
        X.sort_indices()
        vals = X.data
        if vals.size:
            self.max_count = max(self.max_count, float(vals.max()))
        self.data.append(np.asarray(vals, dtype=self.dtype))
        self.indices.append(cols[X.indices])
        self.counts.append(np.diff(X.indptr))
        obs = obs.copy()
        obs["sample"] = sample
        obs.index = [f"{sample}:{b}" for b in obs.index.astype(str)]
        self.obs_parts.append(obs)
        self.n_cells += X.shape[0]

    def finish(self):
        if not self.data:
            raise SystemExit("no samples were added")
        data = np.concatenate(self.data)
        indices = np.concatenate(self.indices)
        counts = np.concatenate(self.counts)
        self.data.clear()
        self.indices.clear()
        self.counts.clear()
        gc.collect()
        indptr = np.zeros(len(counts) + 1, dtype=np.int64)
        np.cumsum(counts, out=indptr[1:])
        X = csr_matrix((data, indices, indptr),
                       shape=(self.n_cells, len(self.genes)))
        obs = pd.concat(self.obs_parts, axis=0, join="outer")
        self.obs_parts.clear()
        gc.collect()
        return X, obs, np.array(self.genes, dtype=object)


def attach_factors(obs, table):
    """Per-sample factors, broadcast to the cells of that sample."""
    keep = [c for c in table.columns if c != "sample_id_raw"]
    ft = table[keep].reindex(pd.Index(obs["sample"].astype(str)))
    for col in keep:
        target = f"sample_{col}" if col in obs.columns else col
        obs[target] = ft[col].to_numpy()
    return obs


def attach_joint(obs, joint_dir, cols=("predicted_cell_type", "max_score",
                                       "leiden_uncorrected", "leiden_harmony",
                                       "umap_1", "umap_2",
                                       "umap_harmony_1", "umap_harmony_2")):
    """Join the joint object's labels and coordinates onto the cells it used.

    The joint object is a capped subsample, so most cells get NaN here. That is
    the honest representation: a label exists for the cells it was computed on
    and nowhere else.
    """
    path = os.path.join(joint_dir, "joint_embedding.csv.gz")
    if not os.path.exists(path):
        _print(f"  ! {path} not found — no joint labels attached")
        return obs, 0
    emb = pd.read_csv(path, index_col=0)
    have = [c for c in cols if c in emb.columns]
    if not have:
        return obs, 0
    sub = emb[have].reindex(obs.index)
    n = int(sub[have[0]].notna().sum())
    for c in have:
        v = sub[c]
        # h5ad cannot hold a mixed object column, so a string column's NaN would
        # be written as "" — indistinguishable from a genuinely empty label.
        # Name the reason instead.
        if v.dtype == object or not pd.api.types.is_numeric_dtype(v):
            v = v.astype(object).where(v.notna(), NOT_IN_JOINT).astype(str)
        obs[f"joint_{c}" if c in obs.columns else c] = v.to_numpy()
    return obs, n


# ---------------------------------------------------------------- pipeline

def build(args):
    import anndata as ad

    tag = io_utils.depth_tag(args.depth if args.depth == "raw" else int(args.depth))
    samples_dir = os.path.join(args.output_root, tag, "samples")
    joint_dir = os.path.join(args.output_root, tag, "comparison", "joint")

    found, skipped = io_utils.find_samples(args.input_dir)
    if args.samples:
        found = {k: v for k, v in found.items() if k in set(args.samples)}
    if not found:
        raise SystemExit("no samples found")
    _print(f"  {len(found)} samples under {args.input_dir}")
    for sid, path, why in skipped:
        _print(f"  skipped {sid}: {', '.join(why)}")

    table = metadata.load_or_build(force=args.rebuild_metadata)
    missing = [s for s in found if s not in table.index]
    if missing:
        _print(f"  ! no factor row for: {', '.join(sorted(missing))}")
        table = table.reindex(table.index.union(missing))

    if args.dry_run:
        _print("\n  would build from:")
        for sid in sorted(found):
            p = os.path.join(samples_dir, sid, f"{sid}_processed.h5ad")
            _print(f"    {sid:16s} {'processed h5ad' if os.path.exists(p) else 'SOURCE MATRIX'}")
        _print(f"\n  -> {args.out}")
        return 0

    rng = np.random.default_rng(args.seed)
    acc = Accumulator(dtype=np.dtype(args.dtype))
    t0 = time.time()
    used_source = []
    for i, sid in enumerate(sorted(found), start=1):
        p = os.path.join(samples_dir, sid, f"{sid}_processed.h5ad")
        got = counts_from_processed(p) if os.path.exists(p) else None
        if got is None:
            got = counts_from_source(found[sid], apply_qc=not args.no_qc_filter)
            used_source.append(sid)
        X, obs, var = got
        if args.cells_per_sample and X.shape[0] > args.cells_per_sample:
            idx = np.sort(rng.choice(X.shape[0], args.cells_per_sample, replace=False))
            X, obs = X[idx], obs.iloc[idx]
        acc.add(sid, X, obs, var)
        del X, obs, var, got
        gc.collect()
        _print(f"  [{i}/{len(found)}] {sid}: {acc.n_cells:,} cells so far, "
               f"{len(acc.genes):,} genes  ({_mem():.1f} GB)")

    if used_source:
        _print(f"  rebuilt from the source matrices (no processed h5ad): "
               f"{', '.join(used_source)}")

    _print("\n  assembling")
    X, obs, genes = acc.finish()
    _print(f"  {X.shape[0]:,} cells x {X.shape[1]:,} genes, "
           f"{X.nnz:,} non-zeros  ({_mem():.1f} GB)")
    if acc.max_count > np.iinfo(acc.dtype).max:
        raise SystemExit(f"a count of {acc.max_count:.0f} does not fit in "
                         f"{acc.dtype} — rerun with --dtype int32")
    _print(f"  largest single count: {acc.max_count:.0f} (fits {acc.dtype})")

    obs = attach_factors(obs, table)
    obs, n_joint = attach_joint(obs, joint_dir)
    _print(f"  joint labels attached to {n_joint:,} of {len(obs):,} cells "
           f"({100*n_joint/max(len(obs),1):.0f}%)")

    adata = ad.AnnData(X=X, obs=obs)
    adata.var_names = pd.Index([str(g) for g in genes])
    adata.var_names_make_unique()
    adata.uns["provenance"] = {
        "built_by": "bd_retorg.build_raw_object",
        "built_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "X_is": ("raw integer UMI counts per cell per gene, as the BD Rhapsody "
                 "pipeline reported them"),
        "cells": ("every barcode that passed the QC filter" if not args.no_qc_filter
                  else "every barcode the BD pipeline called, unfiltered"),
        "qc_filters": (f"min_genes={C.MIN_GENES}, max_genes={C.MAX_GENES}, "
                       f"min_counts={C.MIN_COUNTS}, max_counts={C.MAX_COUNTS}, "
                       f"max_pct_mt={C.MAX_PCT_MT}"),
        "cells_per_sample_cap": args.cells_per_sample or "none",
        "genes": "union across samples; a gene absent from a sample is zero there",
        "factors": "from the sample sheet, with DERIVED_SAMPLES and "
                   "FACTOR_OVERRIDES applied",
        "joint_columns": (f"predicted_cell_type, max_score, leiden_*, umap_* are "
                          f"joined from the joint object, which used a capped "
                          f"subsample; a cell it did not use reads "
                          f"'{NOT_IN_JOINT}' in the label columns and NaN in the "
                          f"numeric ones"),
        "depth": tag,
        "n_samples": int(obs["sample"].nunique()),
    }
    io_utils.sanitize_obs(adata)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    _print(f"  writing {args.out}")
    adata.write(args.out, compression="gzip")
    _print(f"\n  done in {(time.time()-t0)/60:.1f} min — "
           f"{os.path.getsize(args.out)/1e9:.2f} GB")
    _print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes, "
           f"{obs['sample'].nunique()} samples")
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input-dir", default=C.INPUT_DIR)
    p.add_argument("--output-root", default=C.OUTPUT_ROOT)
    p.add_argument("--depth", default="raw")
    p.add_argument("--out", default=None)
    p.add_argument("--samples", nargs="+", default=None)
    p.add_argument("--cells-per-sample", type=int, default=0,
                   help="cap per sample (0 = every cell). 2000 reproduces the "
                        "joint object's cells with raw counts instead.")
    p.add_argument("--dtype", default="int32", choices=["int32", "uint16", "float32"],
                   help="storage for the counts; int32 is safe, uint16 halves the "
                        "file and fails loudly if a count does not fit")
    p.add_argument("--no-qc-filter", action="store_true",
                   help="only affects samples rebuilt from source matrices")
    p.add_argument("--rebuild-metadata", action="store_true")
    p.add_argument("--seed", type=int, default=C.JOINT_SUBSAMPLE_SEED)
    p.add_argument("--dry-run", action="store_true")
    a = p.parse_args(argv)

    C.INPUT_DIR = a.input_dir
    C.OUTPUT_ROOT = a.output_root
    C.SAMPLE_METADATA_CSV = os.path.join(a.output_root, "sample_metadata.csv")
    if a.out is None:
        tag = io_utils.depth_tag(a.depth if a.depth == "raw" else int(a.depth))
        suffix = "" if not a.cells_per_sample else f"_cap{a.cells_per_sample}"
        a.out = os.path.join(a.output_root, f"organoids_{tag}_counts{suffix}.h5ad")
    return build(a)


if __name__ == "__main__":
    raise SystemExit(main())
