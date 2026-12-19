#!/usr/bin/env python3
"""Cross-sample caller comparison from export/<S>/evaluation/<arm>.<support>.summary.json.

Writes to export/:
  comparison_long.tsv     every sample x arm x support x caller x stratum x criterion
  comparison_native.tsv   native output, 69 conventional SIRVs, exact match: P / R / F1 per
                          caller and sample, the mean over the original samples and, separately,
                          over the depth-matched <S>_ds copies
and prints the native table per arm.

  compare.py --export export
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

CONFIG = {
    "arms": ["reference_supplied", "annotation_free"],
    "supports": ["native", "ge1", "ge2", "ge5", "ge10", "ge20", "ge50"],
    "criteria": {"exact": "full_model_end50_all_truth", "chain": "chain_all_truth"},
    "strata": {"all": None, "conventional": "conventional_SIRV", "long": "long_SIRV"},
    "order": ["FlightCollapse_063_N500", "FlightCollapse_063_N200", "Bambu", "IsoQuant", "FLAIR", "FLAMES",
              "Isosceles_min1", "Isosceles_min50", "FLAMES_nullGTF", "Isosceles_min1_nullGTF", "Isosceles_min50_nullGTF"],
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", required=True)
    exp = Path(ap.parse_args().export)
    samples = sorted(p.name for p in exp.iterdir() if (p / "evaluation").is_dir())
    rows = []
    for s in samples:
        for arm in CONFIG["arms"]:
            for sup in CONFIG["supports"]:
                f = exp / s / "evaluation" / f"{arm}.{sup}.summary.json"
                if not f.exists():
                    continue
                d = json.loads(f.read_text())
                for caller, v in d["methods"].items():
                    for st, key in CONFIG["strata"].items():
                        block = v["metrics"] if key is None else v["strata"][key]
                        for crit, ck in CONFIG["criteria"].items():
                            b = block[ck]
                            rows.append({"sample": s, "arm": arm, "support": sup, "caller": caller, "stratum": st,
                                         "criterion": crit, "models": b["predicted_models"],
                                         "matched_models": b["matched_predictions"], "truth_recovered": b["recovered_truth_models"],
                                         "truth": b["truth_models"], "precision": round(b["precision"], 4),
                                         "recall": round(b["recall"], 4), "f1": round(b["f1"], 4)})
    if not rows:
        raise SystemExit(f"no evaluation JSONs under {exp}/*/evaluation")
    with open(exp / "comparison_long.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    nat = defaultdict(dict)
    for r in rows:
        if r["support"] == "native" and r["stratum"] == "conventional" and r["criterion"] == "exact":
            nat[(r["arm"], r["caller"])][r["sample"]] = r
    order = {c: i for i, c in enumerate(CONFIG["order"])}
    has_ds = any(s.endswith("_ds") for s in samples)  # depth-matched copies: own mean column
    out = []
    for arm in CONFIG["arms"]:
        callers = sorted({c for a, c in nat if a == arm}, key=lambda c: order.get(c, 99))
        print(f"\n{arm}: native, 69 conventional SIRVs, exact (P / R / F1)")
        print("caller".ljust(26) + "".join(s.rjust(16) for s in samples) + "mean F1".rjust(10)
              + ("mean F1 _ds".rjust(12) if has_ds else ""))
        for c in callers:
            cells, f1s = [], []
            rec = {"arm": arm, "caller": c}
            for s in samples:
                r = nat[(arm, c)].get(s)
                if r:
                    cells.append(f"{r['precision']:.2f}/{r['recall']:.2f}/{r['f1']:.2f}".rjust(16))
                    f1s.append(r["f1"])
                    rec.update({f"{s}_P": r["precision"], f"{s}_R": r["recall"], f"{s}_F1": r["f1"], f"{s}_models": r["models"]})
                else:
                    cells.append("-".rjust(16))
            orig = [nat[(arm, c)][s]["f1"] for s in samples if not s.endswith("_ds") and s in nat[(arm, c)]]
            ds = [nat[(arm, c)][s]["f1"] for s in samples if s.endswith("_ds") and s in nat[(arm, c)]]
            rec["mean_F1"] = round(sum(orig) / len(orig), 4) if orig else ""
            rec["mean_F1_ds"] = round(sum(ds) / len(ds), 4) if ds else ""
            out.append(rec)
            print(c.ljust(26) + "".join(cells) + (f"{rec['mean_F1']:.3f}" if orig else "-").rjust(10)
                  + ((f"{rec['mean_F1_ds']:.3f}" if ds else "-").rjust(12) if has_ds else ""))
    cols = ["arm", "caller"] + [f"{s}_{k}" for s in samples for k in ("P", "R", "F1", "models")] + ["mean_F1", "mean_F1_ds"]
    with open(exp / "comparison_native.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", restval="")
        w.writeheader()
        w.writerows(out)
    print(f"\nwrote {exp / 'comparison_long.tsv'} and {exp / 'comparison_native.tsv'}")


if __name__ == "__main__":
    main()
