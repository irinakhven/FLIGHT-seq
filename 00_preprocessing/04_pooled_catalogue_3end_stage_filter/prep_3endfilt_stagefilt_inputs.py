#!/usr/bin/env python3
"""Merge inputs for the stage-filtered 3'-end-filtered pooled catalogue.

After pooled_stage_filter.py has run on the 3endfilt matrix, write next to its
outputs:

  <STAGE_PREFIX>.models.tsv       3endfilt models.tsv restricted to stage-kept models
                                  (same columns; the --db-classification input)
  <STAGE_PREFIX>.flnc_count.txt   id<TAB>count_fl, the post-filter molecule count of
                                  each kept model = total_umi of the stage-filter
                                  presence table, i.e. the 3endfilt matrix column sum,
                                  which already includes re-assigned molecules
                                  (the --db-support input; same format as
                                  flightcollapse's flnc_count.txt)

Run:  python prep_3endfilt_stagefilt_inputs.py [--set KEY=VALUE ...]
"""

from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import argparse
import os
import sys
import time

import pandas as pd

POOLED = f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/pooled"
CONFIG = dict(
    FILT_MODELS=f"{POOLED}/flightcollapse_063_dedup_no3p_3endfilt/organoids_pooled.3endfilt.models.tsv",
    STAGE_DIR=f"{POOLED}/flightcollapse_063_dedup_no3p_3endfilt_stagefilt",
    STAGE_PREFIX="organoids_pooled.3endfilt.stagefilt",
)


def log(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    args = ap.parse_args()
    cfg = dict(CONFIG)
    for ov in args.set:
        k, v = ov.split("=", 1)
        if k not in cfg:
            sys.exit(f"unknown CONFIG key {k}")
        cfg[k] = v
    log("CONFIG", cfg)
    base = os.path.join(cfg["STAGE_DIR"], cfg["STAGE_PREFIX"])

    keep = [l.strip() for l in open(base + ".keep.txt") if l.strip()]
    kset = set(keep)
    log(f"stage-kept models: {len(keep):,}")

    pres = pd.read_csv(base + ".presence.tsv.gz", sep="\t", usecols=["model_id", "total_umi", "keep"])
    if set(pres.model_id[pres.keep == 1]) != kset:
        sys.exit("presence keep flags disagree with keep.txt")
    sup = pres[pres.keep == 1][["model_id", "total_umi"]].rename(columns={"model_id": "id", "total_umi": "count_fl"})
    sup.to_csv(base + ".flnc_count.txt", sep="\t", index=False)
    log(f"support: {len(sup):,} models, {int(sup.count_fl.sum()):,} molecules -> {base}.flnc_count.txt")

    mt = pd.read_csv(cfg["FILT_MODELS"], sep="\t", low_memory=False, dtype=str)
    sub = mt[mt.model_id.isin(kset)]
    missing = kset - set(sub.model_id)
    if missing:
        sys.exit(f"{len(missing):,} stage-kept models absent from {cfg['FILT_MODELS']}, e.g. {sorted(missing)[:3]}")
    sub.to_csv(base + ".models.tsv", sep="\t", index=False)
    log(f"models: {len(mt):,} -> {len(sub):,} -> {base}.models.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
