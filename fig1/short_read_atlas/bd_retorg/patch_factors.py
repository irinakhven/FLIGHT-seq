#!/usr/bin/env python3
"""
Push config.FACTOR_OVERRIDES / DERIVED_SAMPLES into finished outputs, in place.

A per-sample factor - age, batch, condition - is a label attached to cells
after the fact. The joint PCA, UMAP, Harmony and cell-type calls are computed
from counts alone and do not depend on it, so correcting one does not require
rerunning anything: the value is rewritten wherever it was already written, and
the page is rebuilt from those tables.

    python -m bd_retorg.patch_factors --dry-run
    python -m bd_retorg.patch_factors
    python -m bd_retorg.patch_factors --roots data/BD_SR_analysis --depths raw

Touches, per output root and depth:
    <root>/sample_metadata.csv                                  the factor table
    <root>/<depth>/comparison/samples_summary.csv               QC + factors
    <root>/<depth>/comparison/joint/pseudobulk_table.csv        what the page reads
    <root>/<depth>/comparison/joint/joint_embedding.csv.gz      per-cell factors

Every file is backed up next to itself as <name>.bak before it is written, and
the run reports each value it changed. It does NOT touch joint_processed.h5ad:
nothing downstream of here reads factors from it except timecourse.py, which
has its own overrides.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import shutil
import argparse
import pandas as pd

from . import config as C
from . import metadata


DEFAULT_ROOTS = [f"{_FLIGHTSEQ_DATA}/BD_SR_analysis", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis_std"]
DEFAULT_DEPTHS = ["raw", "ds3000"]


def wanted_values(overrides=None, derived=None):
    """{sample: {factor: value}} that the finished files should end up carrying.

    FACTOR_OVERRIDES is explicit. DERIVED_SAMPLES is not resolved here - it
    needs the parent's row, which the files themselves carry - so it is applied
    per file against that file's own contents.
    """
    overrides = C.FACTOR_OVERRIDES if overrides is None else overrides
    return {s: dict(v) for s, v in overrides.items()}


def factor_columns():
    """The only columns this tool is ever allowed to write.

    These files also hold coordinates, cell-type calls and QC metrics. Those are
    computed from the data and must never be touched here - copying a parent's
    UMAP onto a derived sample, for instance, would silently move its cells.
    """
    cols = {short for _, short, _ in C.FACTORS}
    cols.add("seq_platform")
    return cols


def patch_frame(df, key_col, values, derived=None, label=""):
    """Apply the wanted values to a frame keyed by sample. Returns (df, changes)."""
    changes = []
    allowed = factor_columns()
    # a plain positional array either way, so a frame keyed by its index and one
    # keyed by a column are masked identically
    keys = (df.index.astype(str).to_numpy() if key_col is None
            else df[key_col].astype(str).to_numpy())

    # resolve the derived samples against this frame, so a file that already
    # carries the parent's values stays consistent with the factor table
    derived = C.DERIVED_SAMPLES if derived is None else derived
    resolved = {}
    for child, spec in (derived or {}).items():
        parent = spec.get("from")
        if parent is None:
            continue
        pm = keys == parent
        if not pm.any():
            continue
        prow = df.loc[pm].iloc[0]
        want = {}
        for col in df.columns:
            if col not in allowed or col in spec:
                continue
            pv = prow[col]
            blank = (pd.isna(pv) if not isinstance(pv, str)
                     else str(pv).strip().lower() in {"", "unknown", "nan", "none"})
            if not blank:
                want[col] = pv
        for col, val in spec.items():
            if col != "from" and col in df.columns and col in allowed:
                want[col] = val
        resolved[child] = want

    plan = {}
    for s, v in resolved.items():
        plan.setdefault(s, {}).update(v)
    for s, v in values.items():
        plan.setdefault(s, {}).update(v)     # explicit overrides win

    for sample, spec in plan.items():
        mask = keys == sample
        if not mask.any():
            continue
        n = int(mask.sum())
        for col, val in spec.items():
            if col not in df.columns:
                continue
            if col not in allowed:
                changes.append((label, sample, col, "REFUSED", val, 0))
                continue
            before = df.loc[mask, col]
            uniq = before.dropna().unique()
            cur = uniq[0] if len(uniq) == 1 else ("<mixed>" if len(uniq) else None)
            same = (cur == val) or (
                isinstance(cur, float) and isinstance(val, (int, float))
                and pd.notna(cur) and abs(cur - float(val)) < 1e-9)
            if same:
                continue
            df.loc[mask, col] = val
            changes.append((label, sample, col, cur, val, n))
    return df, changes


def patch_csv(path, key_col, values, dry_run=False, index_col=None, gz=False):
    if not os.path.exists(path):
        return [], f"missing: {path}"
    read_kw = {"index_col": index_col} if index_col is not None else {}
    df = pd.read_csv(path, **read_kw)
    df, changes = patch_frame(df, key_col, values,
                              label=os.path.basename(path))
    if not changes:
        return [], f"unchanged: {path}"
    if not dry_run:
        shutil.copy2(path, path + ".bak")
        if gz:
            df.to_csv(path, compression="gzip",
                      index=index_col is not None)
        else:
            df.to_csv(path, index=index_col is not None)
    return changes, f"{'would patch' if dry_run else 'patched'}: {path}"


def run(roots, depths, dry_run=False):
    values = wanted_values()
    if not values and not C.DERIVED_SAMPLES:
        print("nothing to apply: FACTOR_OVERRIDES and DERIVED_SAMPLES are both empty")
        return 0
    print("wanted values:")
    for s, v in sorted(values.items()):
        print(f"  {s:16s} {v}")
    for s, v in sorted((C.DERIVED_SAMPLES or {}).items()):
        print(f"  {s:16s} inherits from {v.get('from')}")
    print()

    all_changes = []
    for root in roots:
        if not os.path.isdir(root):
            print(f"skipping {root} (not a directory)")
            continue
        targets = [
            (os.path.join(root, "sample_metadata.csv"), None, 0, False),
        ]
        for depth in depths:
            comp = os.path.join(root, depth, "comparison")
            targets += [
                (os.path.join(comp, "samples_summary.csv"), "sample", None, False),
                (os.path.join(comp, "joint", "pseudobulk_table.csv"), None, 0, False),
                (os.path.join(comp, "joint", "joint_embedding.csv.gz"),
                 "sample", 0, True),
            ]
        for path, key, idx, gz in targets:
            changes, note = patch_csv(path, key, values, dry_run=dry_run,
                                      index_col=idx, gz=gz)
            print(f"  {note}")
            all_changes.extend(changes)

    print()
    if not all_changes:
        print("no values needed changing - everything already matches the config")
        return 0
    print(f"{'would change' if dry_run else 'changed'} {len(all_changes)} value(s):")
    seen = set()
    for label, sample, col, before, after, n in all_changes:
        k = (sample, col, str(before), str(after))
        if k in seen:
            continue
        seen.add(k)
        print(f"  {sample:16s} {col:20s} {before!r} -> {after!r}")
    if dry_run:
        print("\nnothing was written. rerun without --dry-run")
    else:
        print("\noriginals kept alongside as *.bak")
        print("now rebuild the page:  ./rebuild_explorer.sh with STAGES=\"artifact\"")
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--roots", nargs="+", default=DEFAULT_ROOTS)
    p.add_argument("--depths", nargs="+", default=DEFAULT_DEPTHS)
    p.add_argument("--dry-run", action="store_true")
    a = p.parse_args(argv)
    return run(a.roots, a.depths, a.dry_run)


if __name__ == "__main__":
    raise SystemExit(main())
