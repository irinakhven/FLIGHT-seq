#!/usr/bin/env python3
"""Hold-out benchmark data for the artifact: per sample x fold x caller x support,
which hidden transcripts came back and what the novel calls were.

Reads results/holdout/ (04_collect_results.sh --holdout): the holdout.summary.json
files written by lib/holdout_eval.py and the fold design table.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

CONFIG = {
    "root": REPO / "results" / "holdout",
    "folds_tsv": REPO / "results" / "holdout" / "holdout_folds.tsv",
    "samples": ["BD144_kin", "BD144_HM", "BD144_ND"],
    "folds": ["f1", "f2", "f3"],
    "supports": ["native", "ge5", "ge20", "ge50"],
    "out": REPO / "build" / "holdout.json",
    # key in summary -> (label, colour token, group)
    "callers": [
        ("FlightCollapse_060_N500", "FlightCollapse 0.6.0 · N=500", "--c-fc", "fc"),
        ("FlightCollapse_060_N200", "FlightCollapse 0.6.0 · N=200", "--c-fc", "fc"),
        ("FlightCollapse_051_end3_30", "FlightCollapse 0.5.1 native", "--c-fc", "fc"),
        ("Bambu", "Bambu", "--c-bambu", "cmp"),
        ("IsoQuant", "IsoQuant", "--c-iq", "cmp"),
        ("FLAIR", "FLAIR transcriptome", "--c-flair", "cmp"),
        ("FLAIR_correct_collapse", "FLAIR correct + collapse", "--c-flair", "alt"),
        ("FLAMES", "FLAMES", "--c-flames", "cmp"),
        ("Isosceles_min50", "Isosceles min50", "--c-isosc", "cmp"),
        ("Isosceles_min1", "Isosceles min1", "--c-isosc", "alt"),
        ("IsoSeq_Pigeon", "Iso-Seq + Pigeon", "--c-isoseq", "cmp"),
    ],
}


def main():
    cfg = CONFIG
    hidden = []
    for r in csv.DictReader(open(cfg["folds_tsv"]), delimiter="\t"):
        hidden.append({"id": r["transcript_id"], "gene": r["gene"], "fold": r["fold"], "type": r["type"],
                       "introns": int(r["n_introns"]), "novel_introns": int(r["novel_introns"]),
                       "reads": {s: int(r[f"exact_reads_{s}"]) for s in cfg["samples"]}})
    runs = {}
    for s in cfg["samples"]:
        for f in cfg["folds"]:
            p = Path(cfg["root"]) / s / f / "evaluation" / "holdout.summary.json"
            d = json.loads(p.read_text())
            cell = {}
            for key, *_ in cfg["callers"]:
                c = d["callers"].get(key, {})
                if c.get("missing"):
                    continue
                cell[key] = {sup: {"he": c[sup]["hidden_exact"], "hc": c[sup]["hidden_chain"],
                                   "nn": c[sup]["n_novel"], "nr": c[sup]["novel_real_chain"],
                                   "nre": c[sup]["novel_real_exact"], "ar": c[sup]["annotated_recall_exact"],
                                   "ov": c[sup]["overall"], "np": c[sup]["n_pred"]}
                             for sup in cfg["supports"]}
            runs.setdefault(s, {})[f] = cell
    out = {"samples": cfg["samples"], "folds": cfg["folds"], "supports": cfg["supports"],
           "callers": [{"key": k, "label": l, "color": c, "group": g} for k, l, c, g in cfg["callers"]],
           "hidden": hidden, "runs": runs}
    Path(cfg["out"]).parent.mkdir(parents=True, exist_ok=True)
    Path(cfg["out"]).write_text(json.dumps(out, separators=(",", ":")))
    print(cfg["out"], round(Path(cfg["out"]).stat().st_size / 1e3), "kB")


if __name__ == "__main__":
    main()
