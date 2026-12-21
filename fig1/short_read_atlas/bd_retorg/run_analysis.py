#!/usr/bin/env python3
"""
Retinal organoid short-read analysis — multi-depth QC + axis-of-variability.

For every depth level in config.DEPTH_LEVELS this builds

    OUTPUT_ROOT/<depth>/samples/<BD_id>/     per-sample scanpy outputs
    OUTPUT_ROOT/<depth>/comparison/          cross-sample QC + saturation
    OUTPUT_ROOT/<depth>/comparison/joint/    all-sample PCA/UMAP + factor tests

Usage
    python -m bd_retorg.run_analysis                     # everything
    python -m bd_retorg.run_analysis --depths raw 3000   # a subset of depths
    python -m bd_retorg.run_analysis --samples BD_45 BD_46
    python -m bd_retorg.run_analysis --dry-run           # list what would run
    python -m bd_retorg.run_analysis --skip-joint
    python -m bd_retorg.run_analysis --depths raw --joint-only   # rerun just the join
"""
import os
import gc
import sys
import time
import argparse
import traceback
import numpy as np
import pandas as pd

from . import config as C
from . import io_utils, metadata, downsample, persample, comparison, joint
from . import qc as qc_module


def _print_header(text):
    print(f"\n{'='*78}\n{text}\n{'='*78}", flush=True)


def _load_prior(comparison_dir, factor_table=None):
    """Per-sample rows, compositions and saturation curves from a previous run.

    Skipping an already-processed sample must mean "do not redo its per-sample
    work", not "drop it from the cross-sample tables". Without this, adding a
    handful of samples rewrote samples_summary.csv with only those samples and
    the joint step then ran on them alone.
    """
    prior = {"rows": {}, "composition": {}, "curves": None}
    p = os.path.join(comparison_dir, "samples_summary.csv")
    if os.path.exists(p):
        df = pd.read_csv(p)
        # samples_summary.csv is the per-sample metrics with the factor table
        # already merged in. Only the metrics are reusable — leaving the factor
        # columns on would make the next merge collide into _x/_y pairs.
        if factor_table is not None:
            drop = set(factor_table.columns) | {"sample_id"}
            df = df.drop(columns=[c for c in df.columns if c in drop], errors="ignore")
        if "sample" in df.columns:
            for r in df.to_dict("records"):
                prior["rows"][str(r["sample"])] = r
    p = os.path.join(comparison_dir, "cell_type_composition.csv")
    if os.path.exists(p):
        df = pd.read_csv(p)
        if {"sample", "cell_type", "percentage"}.issubset(df.columns):
            for sid, sub in df.groupby("sample"):
                prior["composition"][str(sid)] = pd.Series(
                    sub["percentage"].values, index=sub["cell_type"].astype(str).values)
    p = os.path.join(comparison_dir, "saturation_curves.csv")
    if os.path.exists(p):
        prior["curves"] = pd.read_csv(p)
    return prior


def _joint_source_for(sid, info, level):
    """Load one sample far enough to enter the joint object, and no further."""
    adata = io_utils.load_sample(info, verbose=False)
    adata = downsample.apply_depth(adata, level)
    adata = qc_module.annotate_qc(adata)
    adata = qc_module.apply_filters(adata)
    if adata.n_obs < C.MIN_CELLS_PER_SAMPLE:
        return None
    adata.layers["raw_counts"] = adata.X
    src = persample.joint_source(adata, sid)
    del adata
    gc.collect()
    return src


def run_depth(level, samples, factor_table, factors, args):
    """Process every sample at one depth, then compare and (optionally) join."""
    tag = io_utils.depth_tag(level)
    samples_dir, comparison_dir = io_utils.ensure_tree(level, args.output_root)
    full = level in C.FULL_PIPELINE_LEVELS

    _print_header(f"DEPTH {tag}   ({len(samples)} samples, "
                  f"{'full pipeline' if full else 'QC only'})")

    # Only small summaries are retained across the loop. Holding the processed
    # AnnDatas (each carrying .raw plus a dense scaled matrix) is what made the
    # joint step run out of memory at 97 samples.
    all_results, celltype_counts, joint_sources, curves = [], {}, {}, []
    prior, reused = _load_prior(comparison_dir, factor_table), []

    for i, (sid, info) in enumerate(sorted(samples.items()), start=1):
        print(f"\n[{i}/{len(samples)}] {sid}", flush=True)
        if not C.OVERWRITE and persample.already_done(sid, samples_dir):
            print("  already processed, skipping (set config.OVERWRITE=True to redo)")
            reused.append(sid)
            continue
        t0 = time.time()
        try:
            adata = io_utils.load_sample(info)
            adata = downsample.apply_depth(adata, level)
            if level != "raw":
                pct = adata.uns["pct_cells_above_target"]
                flag = "" if pct >= C.MIN_ELIGIBLE_PCT else "  << below MIN_ELIGIBLE_PCT"
                print(f"  {pct:.1f}% of cells had >= {level} UMIs{flag}")

            processed, results = persample.process_sample(
                adata, sid, samples_dir, depth_label=tag, full_pipeline=full)
            results["runtime_s"] = round(time.time() - t0, 1)
            # saturation curve now, so the full count matrix can be released
            raw_X = results.pop("_raw_counts_matrix", None)
            if raw_X is not None:
                curves.append(downsample.compute_saturation_curve(raw_X, sid))
                del raw_X
            src = results.pop("_joint_source", None)
            all_results.append(results)
            if processed is not None:
                if "predicted_cell_type" in processed.obs:
                    celltype_counts[sid] = processed.obs["predicted_cell_type"].value_counts()
                if src is not None:
                    joint_sources[sid] = src
            # the processed object is on disk; keep nothing but the summaries
            del processed
            gc.collect()
        except Exception:
            print(f"  !! FAILED: {sid}")
            traceback.print_exc()
            all_results.append({"sample": sid, "depth_level": tag, "status": "failed",
                                "runtime_s": round(time.time() - t0, 1)})

    # ---- fold the already-processed samples back in -----------------------
    if reused:
        _print_header(f"DEPTH {tag} — carrying {len(reused)} already-processed "
                      f"sample(s) into the cross-sample step")
        fresh = {r["sample"] for r in all_results if "sample" in r}
        no_row = []
        for sid in reused:
            row = prior["rows"].get(sid)
            if row is None:
                no_row.append(sid)
            elif sid not in fresh:
                all_results.append(row)
            if sid in prior["composition"]:
                celltype_counts.setdefault(sid, prior["composition"][sid])
        if no_row:
            print(f"  ! no previous summary row for: {', '.join(sorted(no_row))}\n"
                  f"    they will be missing from the QC tables — rerun them with "
                  f"--samples {' '.join(sorted(no_row))} and config.OVERWRITE=True")
        if prior["curves"] is not None and "sample" in prior["curves"].columns:
            old = prior["curves"][~prior["curves"]["sample"].astype(str).isin(fresh)]
            if len(old):
                curves.append(old)
        if not args.skip_joint:
            print(f"  loading them for the joint object (counts only, no reprocessing)")
            for i, sid in enumerate(reused, start=1):
                try:
                    src = _joint_source_for(sid, samples[sid], level)
                    if src is None:
                        print(f"  [{i}/{len(reused)}] {sid}: too few cells, skipped")
                        continue
                    joint_sources[sid] = src
                    print(f"  [{i}/{len(reused)}] {sid}: {src.n_obs:,} cells "
                          f"({joint._mem():.1f} GB resident)", flush=True)
                except Exception:
                    print(f"  !! {sid} failed to load for the joint object")
                    traceback.print_exc()

    if not all_results:
        print("  nothing processed at this depth")
        return None

    _print_header(f"DEPTH {tag} — cross-sample comparison "
                  f"({len(all_results)} samples)")
    summary = comparison.build_comparison(
        all_results, celltype_counts, curves, comparison_dir,
        factor_table=factor_table, factors=factors, depth_label=tag)

    if not args.skip_joint and len(joint_sources) >= 3:
        _print_header(f"DEPTH {tag} — joint all-sample analysis")
        joint_dir = os.path.join(comparison_dir, "joint")
        try:
            enriched = metadata.attach_derived(factor_table, summary)
            joint_factors = metadata.informative_factors(
                enriched, {**factors, **{s: k for _, s, k in C.DERIVED_FACTORS}})
            res = joint.run_joint_analysis(joint_sources, enriched, joint_factors,
                                           joint_dir, depth_label=tag)
            top = res["pseudobulk_ranking"].head(5)
            print("\n  top factors (pseudobulk):")
            for _, r in top.iterrows():
                print(f"    {r['factor']:22s} weighted variance "
                      f"{r['total_weighted_variance']:.3f}")
        except Exception:
            print("  !! joint analysis failed")
            traceback.print_exc()
    elif not args.skip_joint:
        print("  fewer than 3 processed samples — skipping the joint analysis")

    return summary


def run_joint_only(level, samples, factor_table, factors, args):
    """Rebuild the joint object from the source matrices and run only the
    joint analysis.

    The per-sample outputs are already on disk, so this repeats only the cheap
    part (load, depth, QC filter, cell cap) and never holds a processed object.
    Use it to recover from a joint-step failure without redoing 97 samples.
    """
    tag = io_utils.depth_tag(level)
    samples_dir, comparison_dir = io_utils.ensure_tree(level, args.output_root)
    joint_dir = os.path.join(comparison_dir, "joint")

    _print_header(f"DEPTH {tag} — joint analysis only ({len(samples)} samples)")

    summary_path = os.path.join(comparison_dir, "samples_summary.csv")
    summary = pd.read_csv(summary_path) if os.path.exists(summary_path) else None
    if summary is None:
        print(f"  ! {summary_path} not found — derived factors "
              f"(sequencing_depth, n_cells, pct_mt) will be missing")

    joint_sources = {}
    for i, (sid, info) in enumerate(sorted(samples.items()), start=1):
        try:
            src = _joint_source_for(sid, info, level)
            if src is None:
                print(f"  [{i}/{len(samples)}] {sid}: too few cells, skipped")
                continue
            joint_sources[sid] = src
            print(f"  [{i}/{len(samples)}] {sid}: {src.n_obs:,} cells kept "
                  f"({joint._mem():.1f} GB resident)", flush=True)
        except Exception:
            print(f"  !! {sid} failed to load")
            traceback.print_exc()

    if len(joint_sources) < 3:
        print("  fewer than 3 samples available — nothing to do")
        return None

    enriched = metadata.attach_derived(factor_table, summary)
    joint_factors = metadata.informative_factors(
        enriched, {**factors, **{s: k for _, s, k in C.DERIVED_FACTORS}})
    res = joint.run_joint_analysis(joint_sources, enriched, joint_factors,
                                   joint_dir, depth_label=tag)
    print("\n  top factors (pseudobulk):")
    for _, r in res["pseudobulk_ranking"].head(5).iterrows():
        print(f"    {r['factor']:22s} weighted variance "
              f"{r['total_weighted_variance']:.3f}")
    return res


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input-dir", default=C.INPUT_DIR)
    p.add_argument("--output-root", default=C.OUTPUT_ROOT)
    p.add_argument("--depths", nargs="+", default=None,
                   help="subset of depth levels, e.g. raw 3000")
    p.add_argument("--samples", nargs="+", default=None,
                   help="only these sample ids")
    p.add_argument("--exclude", nargs="+", default=None)
    p.add_argument("--sheet", default=C.SAMPLE_SHEET)
    p.add_argument("--rebuild-metadata", action="store_true")
    p.add_argument("--skip-joint", action="store_true")
    p.add_argument("--joint-only", action="store_true",
                   help="skip per-sample processing and (re)run only the joint "
                        "analysis, rebuilding the joint object from source")
    p.add_argument("--joint-cells", type=int, default=None,
                   help="cells per sample in the joint object "
                        f"(default {C.JOINT_CELLS_PER_SAMPLE})")
    p.add_argument("--joint-max-cells", type=int, default=None,
                   help="hard cap on total joint cells; the per-sample quota "
                        "is reduced to fit")
    p.add_argument("--dry-run", action="store_true")
    args = p.parse_args(argv)

    C.INPUT_DIR = args.input_dir
    C.OUTPUT_ROOT = args.output_root
    C.SAMPLE_SHEET = args.sheet
    C.SAMPLE_METADATA_CSV = os.path.join(args.output_root, "sample_metadata.csv")
    os.makedirs(args.output_root, exist_ok=True)

    if args.joint_cells:
        C.JOINT_CELLS_PER_SAMPLE = args.joint_cells
    if args.joint_max_cells:
        C.JOINT_MAX_TOTAL_CELLS = args.joint_max_cells

    depths = C.DEPTH_LEVELS
    if args.depths:
        depths = [d if d == "raw" else int(d) for d in args.depths]

    _print_header("SAMPLE DISCOVERY")
    samples, skipped = io_utils.find_samples(args.input_dir,
                                             exclude=set(C.EXCLUDE_SAMPLES).union(args.exclude or []))
    if args.samples:
        samples = {k: v for k, v in samples.items() if k in set(args.samples)}
    print(f"  found {len(samples)} samples under {args.input_dir}")
    for sid, path, why in skipped:
        print(f"  skipped {sid} ({os.path.basename(path)}): {', '.join(why)}")
    if not samples:
        print("  nothing to do")
        return 1

    _print_header("SAMPLE METADATA")
    table = metadata.load_or_build(force=args.rebuild_metadata)
    missing = [s for s in samples if s not in table.index]
    if missing:
        print(f"  ! no sheet row for {len(missing)} sample(s): {', '.join(sorted(missing))}")
        table = table.reindex(table.index.union(missing))
    table = table.reindex(sorted(samples.keys()))
    factors = metadata.informative_factors(table)
    print(f"  {len(factors)} informative factors: {', '.join(sorted(factors))}")
    dropped = [s for _, s, _ in C.FACTORS if s not in factors]
    if dropped:
        print(f"  constant/uninformative, dropped: {', '.join(dropped)}")

    if args.dry_run:
        _print_header("DRY RUN")
        print(f"  depths : {depths}")
        print(f"  samples: {len(samples)}")
        print(f"  output : {args.output_root}")
        for sid in sorted(samples):
            print(f"    {sid:16s} {samples[sid]['source_folder']}")
        return 0

    t0 = time.time()
    for level in depths:
        if args.joint_only:
            run_joint_only(level, samples, table, factors, args)
        else:
            run_depth(level, samples, table, factors, args)

    _print_header(f"DONE in {(time.time()-t0)/60:.1f} min — output under {args.output_root}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
