#!/usr/bin/env python3
"""FlightCollapse 0.6.0 vs 0.6.3 consolidation on the BD144 SIRV benchmark.

Both versions share the 0.5.1 first and second pass; they differ only in the final
consolidation. 0.6.3 with posthoc.end5_window = 100 reproduces 0.6.0 exactly (0.6.3 release
notes), so both settings are run here with the 0.6.3 module on each sample's 0.5.1 native
output, at the 3' tolerances used in the figure (N = 200, 500).

  PYTHONPATH=src063 python compare_060_063.py --results <repo>/results --truth set4_structural_truth.gtf
"""
from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))

import argparse
import re
import sys
from pathlib import Path

import numpy as np

CONFIG = {
    "repo_lib": f"{_FLIGHTSEQ_ROOT}/fig2/sirv_benchmark/sirv-collapse-benchmark/lib",
    "samples": ["BD144_kin", "BD144_HM", "BD144_ND"],
    "arms": ["reference_supplied", "annotation_free"],
    "tols": [200, 500],
    "settings": {"0.6.0 (5' window 100 bp)": 100, "0.6.3 (5' window off)": -1},
}
sys.path.insert(0, CONFIG["repo_lib"])
import evaluate_structures as ev  # noqa: E402
import posthoc_subchain_filter as scf  # noqa: E402
import flightcollapse  # noqa: E402
from flightcollapse import Config  # noqa: E402
from flightcollapse.model import TranscriptModel  # noqa: E402
from flightcollapse.posthoc import run_posthoc  # noqa: E402


def load_models(path):
    raw = scf.load(path)
    by, nxt = {}, 0
    for k, mm in raw.items():
        ex = [(a - 1, b) for a, b in mm["exons"]]
        intr = tuple((ex[i][1], ex[i + 1][0]) for i in range(len(ex) - 1))
        cat = re.search(r'category "([^"]+)"', mm["lines"][0][8])
        sup = max(0, int(mm["support"]))
        by.setdefault(mm["contig"], []).append(TranscriptModel(
            model_id=k, contig=mm["contig"], strand=mm["strand"], exons=ex,
            chain=intr[::-1] if mm["strand"] == "-" else intr, category=cat.group(1) if cat else "",
            reads=np.arange(nxt, nxt + sup, dtype=np.int64), n_reads=sup))
        nxt += sup
    return by


def consolidate(by, n, end5):
    cfg = Config()
    cfg.posthoc.end3_tolerance = n
    cfg.posthoc.end5_window = end5
    cfg.posthoc.subchain_filter = True
    out = []
    for ctg, lst in by.items():
        out += run_posthoc([m for m in lst], ctg, None, cfg).models
    preds = {}
    for i, t in enumerate(out):
        ex = [(a + 1, b) for a, b in t.exons]
        preds[f"m{i}"] = {"id": f"m{i}", "contig": t.contig, "strand": t.strand, "start": ex[0][0], "end": ex[-1][1],
                          "exons": ex, "introns": [(ex[j][1] + 1, ex[j + 1][0] - 1) for j in range(len(ex) - 1)], "attrs": {}}
    return preds


def score(preds, truths, crit):
    conv = {k: v for k, v in truths.items() if len(v["contig"]) <= 5}
    cs = {v["contig"] for v in conv.values()}
    p = {k: v for k, v in preds.items() if v["contig"] in cs}
    fn = (lambda a, b: ev.criteria_match(a, b, 5, 50)) if crit == "exact" else (lambda a, b: ev.chain_match(a, b, 5))
    b = ev.metric_block(p, conv, fn)
    return b["predicted_models"], b["precision"], b["recall"], b["f1"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--truth", required=True)
    a = ap.parse_args()
    truths = ev.parse_models(a.truth)
    print("flightcollapse module:", flightcollapse.__version__, file=sys.stderr)
    print("sample\tarm\tN\tsetting\tcriterion\tmodels\tprecision\trecall\tf1")
    for s in CONFIG["samples"]:
        for arm in CONFIG["arms"]:
            f = Path(a.results) / s / "runs" / arm / "flightcollapse_051" / "end3_30" / "models.gtf.gz"
            for n in CONFIG["tols"]:
                for lab, e5 in CONFIG["settings"].items():
                    preds = consolidate(load_models(str(f)), n, e5)
                    for crit in ("exact", "chain"):
                        mo, p, r, f1 = score(preds, truths, crit)
                        print(f"{s}\t{arm}\t{n}\t{lab}\t{crit}\t{mo}\t{p:.4f}\t{r:.4f}\t{f1:.4f}")


if __name__ == "__main__":
    main()
