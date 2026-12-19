#!/usr/bin/env python3
"""Score the 3' ends of ONE no-3'-collapse flightcollapse run with evaluate_fc_terminal_ends.py.

evaluate_fc_terminal_ends.py scores a production run ("default") and a no-collapse run ("no3p") side by side and
takes the BAM from the default run's config. pooled_3end_filter.py only needs the no3p scores
(models_eval_no3p.tsv.gz), so for a new pool this wrapper imports the evaluator unchanged, gives it the no3p run
alone plus the BAM explicitly, and calls its own stage functions. Parameters (tail/tract/PAS/database rules,
contigs, zones) are the evaluator's pooled preset; only SAMPLE, RUNS, BAM, OUT_DIR and WORKERS change.

Run with the flightcollapse 0.6.x interpreter (pysam):
  python eval_no3p_only.py all --set NO3P_DIR=... --set BAM=... --set OUT_DIR=...
Stages: split parse aggregate compare all (each skips finished work like the evaluator itself).
"""

from __future__ import annotations

import argparse
import json
import os
import sys

CONFIG = dict(
    EVAL_DIR=os.path.dirname(os.path.abspath(__file__)),   # holds evaluate_fc_terminal_ends.py (local copy)
    PRESET="pooled",
    SAMPLE="organoids_pooled",
    NO3P_DIR="",
    BAM="",          # default: "bam" of the no3p run's config.json
    OUT_DIR="",
    WORKERS=6,       # pooled preset: ~4-6 GB per parse worker on chr1
)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["split", "parse", "aggregate", "compare", "all"])
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    a = ap.parse_args()
    cfg_w = dict(CONFIG)
    for ov in a.set:
        k, v = ov.split("=", 1)
        if k not in cfg_w:
            sys.exit(f"unknown CONFIG key {k}")
        cfg_w[k] = int(v) if isinstance(cfg_w[k], int) else v
    if not (cfg_w["NO3P_DIR"] and cfg_w["OUT_DIR"]):
        sys.exit("NO3P_DIR and OUT_DIR are required")

    sys.path.insert(0, cfg_w["EVAL_DIR"])
    import evaluate_fc_terminal_ends as ev   # noqa: E402  (the evaluator, unchanged)

    cfg = dict(ev.CONFIG)
    cfg.update(ev.PRESETS[cfg_w["PRESET"]])
    run_cfg = os.path.join(cfg_w["NO3P_DIR"], f"{cfg_w['SAMPLE']}.config.json")
    bam = cfg_w["BAM"] or json.load(open(run_cfg))["bam"]
    cfg.update(SAMPLE=cfg_w["SAMPLE"], RUNS={"no3p": cfg_w["NO3P_DIR"]}, BAM=bam,
               OUT_DIR=cfg_w["OUT_DIR"], WORKERS=cfg_w["WORKERS"])
    if not os.path.exists(os.path.join(cfg_w["NO3P_DIR"], ".done")):
        sys.exit(f"{cfg_w['NO3P_DIR']} has no .done marker -- is the no-collapse run finished?")
    if not os.path.exists(bam):
        sys.exit(f"BAM not found: {bam}")
    os.makedirs(cfg["OUT_DIR"], exist_ok=True)
    ev.log(f"[wrapper] evaluator {ev.__file__}; preset {cfg_w['PRESET']}; run {cfg_w['NO3P_DIR']}; BAM {bam}; "
           f"out {cfg['OUT_DIR']}; {len(cfg['CONTIGS'])} contigs; {cfg['WORKERS']} workers")
    if a.stage in ("split", "all"):
        ev.stage_split(cfg)
    if a.stage in ("parse", "all"):
        ev.stage_parse(cfg)
    if a.stage in ("aggregate", "all"):
        ev.stage_aggregate(cfg)
    if a.stage in ("compare", "all"):
        ev.stage_compare(cfg)
    out = os.path.join(cfg["OUT_DIR"], "models_eval_no3p.tsv.gz")
    if a.stage in ("aggregate", "all") and not os.path.exists(out):
        sys.exit(f"expected output missing: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
