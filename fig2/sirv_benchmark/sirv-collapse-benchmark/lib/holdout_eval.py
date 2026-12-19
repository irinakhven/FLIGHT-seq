#!/usr/bin/env python3
"""Score one sample x fold of the hold-out benchmark.

Every caller ran reference-guided with an annotation missing the fold's hidden
transcripts. Scored on the conventional SIRVs (SIRV1-7, 69 truth models):

  hidden recall      hidden truth models recovered (one-to-one matching), as an
                     exact model (junctions +-5 bp, ends +-50 bp) or as a chain
  annotated recall   the remaining conventional truth models, exact
  novel calls        predictions whose intron chain matches no model of the
                     annotation the caller was given (+-5 bp) -- what the caller
                     reports as new structure
  novel precision    fraction of novel calls that are a hidden transcript
                     (chain), i.e. real; the rest are artifacts
  overall P/R/F1     all predictions vs all 69 conventional truth models, exact

Support thresholds filter on the normalized n_reads (unknown support, -1, kept).

  holdout_eval.py --truth T --folds F --fold f1 --annotation REF_FC_FOLD \
      --pred Label=models.gtf ... --sample S --out holdout.summary.json
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

CONFIG = {
    "conventional": [f"SIRV{i}" for i in range(1, 8)],
    "fuzzy": 5,
    "end_tolerance": 50,
    "supports": [0, 1, 2, 5, 10, 20, 50],   # 0 = native output
}


def load_ev(path):
    sys.path.insert(0, str(Path(path).parent))
    import evaluate_structures as ev  # noqa: E402
    return ev


def support(model):
    try:
        return int(str(model["attrs"].get("n_reads", "-1")).strip('"'))
    except ValueError:
        return -1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evaluator", required=True, help="path to evaluate_structures.py")
    ap.add_argument("--truth", required=True)
    ap.add_argument("--folds", required=True)
    ap.add_argument("--fold", required=True)
    ap.add_argument("--annotation", required=True, help="the reduced annotation the callers were given")
    ap.add_argument("--pred", action="append", default=[], help="Label=models.gtf")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ev = load_ev(a.evaluator)
    fz, et, conv = CONFIG["fuzzy"], CONFIG["end_tolerance"], set(CONFIG["conventional"])

    truth = {k: v for k, v in ev.parse_models(a.truth).items() if v["contig"] in conv}
    rows = [r for r in csv.DictReader(open(a.folds), delimiter="\t") if r["fold"] == a.fold]
    hidden_ids = {r["transcript_id"] for r in rows}
    hidden = {k: v for k, v in truth.items() if k in hidden_ids}
    annotated_truth = {k: v for k, v in truth.items() if k not in hidden_ids}
    ann = [m for m in ev.parse_models(a.annotation).values() if m["contig"] in conv]
    leak = [m["id"] for m in ann if m["id"] in hidden_ids]
    if leak:
        sys.exit(f"annotation still contains hidden transcripts: {leak}")

    exact = lambda p, t: ev.criteria_match(p, t, fz, et)  # noqa: E731
    chain = lambda p, t: ev.chain_match(p, t, fz)  # noqa: E731

    out = {"sample": a.sample, "fold": a.fold,
           "hidden": [{k: r[k] for k in ("transcript_id", "gene", "type", "n_introns", "novel_introns")}
                      | {"exact_reads": int(r.get(f"exact_reads_{a.sample}", -1) or -1)} for r in rows],
           "n_conventional": len(truth), "n_hidden": len(hidden), "callers": {}}
    for spec in a.pred:
        label, path = spec.split("=", 1)
        res = {}
        try:
            allp = {k: v for k, v in ev.parse_models(path).items() if v["contig"] in conv}
        except FileNotFoundError:
            out["callers"][label] = {"missing": True}
            continue
        for thr in CONFIG["supports"]:
            preds = {k: v for k, v in allp.items() if thr == 0 or support(v) < 0 or support(v) >= thr}
            novel = {k: v for k, v in preds.items() if not any(chain(v, m) for m in ann)}
            hid_exact = ev.maximum_matching(preds, hidden, exact)
            hid_chain = ev.maximum_matching(preds, hidden, chain)
            ann_exact = ev.maximum_matching(preds, annotated_truth, exact)
            overall = ev.metric_block(preds, truth, exact)
            novel_real = sum(1 for v in novel.values() if any(chain(v, t) for t in hidden.values()))
            novel_real_exact = sum(1 for v in novel.values() if any(exact(v, t) for t in hidden.values()))
            res["native" if thr == 0 else f"ge{thr}"] = {
                "n_pred": len(preds),
                "hidden_exact": sorted(set(hid_exact.values())),
                "hidden_chain": sorted(set(hid_chain.values())),
                "annotated_recall_exact": round(len(set(ann_exact.values())) / max(len(annotated_truth), 1), 5),
                "n_novel": len(novel),
                "novel_real_chain": novel_real,
                "novel_real_exact": novel_real_exact,
                "overall": [overall["predicted_models"], overall["matched_predictions"],
                            overall["recovered_truth_models"], overall["truth_models"],
                            round(overall["precision"], 5), round(overall["recall"], 5), round(overall["f1"], 5)],
            }
        out["callers"][label] = res
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1))
    nat = {k: v.get("native", {}) for k, v in out["callers"].items()}
    print(f"[holdout {a.sample} {a.fold}] {len(hidden)} hidden; native exact recovery: " +
          ", ".join(f"{k} {len(v.get('hidden_exact', []))}" for k, v in nat.items()))


if __name__ == "__main__":
    main()
