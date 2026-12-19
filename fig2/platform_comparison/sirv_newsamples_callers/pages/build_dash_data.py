#!/usr/bin/env python3
"""Data bundle for the retina / organoid SIRV benchmark dashboard (one JSON).

Reads only the pipeline's export/ folder (comparison_long.tsv, models, read-fidelity
tables, extraction summaries) and the SIRV truth GTF. Run with any python that has pysam:

  python pages/build_dash_data.py [--export export] [--truth .../set4_structural_truth.gtf] [--out build/bench.json]
"""
from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lib"))
sys.path.insert(0, str(HERE))
import evaluate_structures as ev  # noqa: E402
from classify_models import classify_model  # noqa: E402

CONFIG = {
    "export": HERE.parent / "export",
    "truth": f"{_FLIGHTSEQ_DATA}/sirv_benchmark/reference/set4_structural_truth.gtf",
    "out": HERE.parent / "build" / "bench.json",
    # id, platform, tissue, group (matched comparison), condition label
    "samples": [
        ("BD206a", "FLIGHT", "organoid", "w28", "w28 cells · STD"),
        ("BD209c", "FLIGHT", "organoid", "w38", "w38 organoid cells · STD"),
        ("Lib1471", "10x", "organoid", "w28", "w28 organoids"),
        ("Lib1472", "10x", "organoid", "w38", "w38 organoids"),
    ],
    "supports": ["native", "ge1", "ge2", "ge5", "ge10", "ge20", "ge50"],
    "strata": {"all": "all", "conventional": "conv", "long": "long"},
    "models": {  # caller key -> models.gtf.gz under runs/<arm>/
        "reference_supplied": {"Bambu": "bambu", "IsoQuant": "isoquant", "FLAIR": "flair", "FLAMES": "flames",
                               "Isosceles_min1": "isosceles_min1", "Isosceles_min50": "isosceles_min50",
                               "FC_N200": "flightcollapse/N200", "FC_N500": "flightcollapse/N500"},
        "annotation_free": {"Bambu": "bambu", "IsoQuant": "isoquant", "FLAIR": "flair_transcriptome",
                            "FC_N200": "flightcollapse/N200", "FC_N500": "flightcollapse/N500"},
    },
    "rename": {"FlightCollapse_063_N200": "FC_N200", "FlightCollapse_063_N500": "FC_N500"},
    # read-fidelity length bins (kb, upper bound inclusive) over truth transcript length
    "length_bins": [("<0.5", 0.5), ("0.5–1", 1.0), ("1–1.5", 1.5), ("1.5–2.5", 2.6), ("4", 4.5), ("6", 6.5),
                    ("8", 8.5), ("10", 10.5), ("12", 12.5)],
}


def metrics(export):
    """{sid: {arm: {sup: {caller: {crit: {stratum: [models, matched, recovered]}}}}}} and truth sizes."""
    out, truth = {}, {}
    with open(Path(export) / "comparison_long.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            st = CONFIG["strata"][r["stratum"]]
            c = CONFIG["rename"].get(r["caller"], r["caller"])
            cell = out.setdefault(r["sample"], {}).setdefault(r["arm"], {}).setdefault(r["support"], {}).setdefault(c, {})
            cell.setdefault(r["criterion"], {})[st] = [int(r["models"]), int(r["matched_models"]), int(r["truth_recovered"])]
            truth[st] = int(r["truth"])
    return out, truth


def composition(export, sid, truths):
    by_contig = defaultdict(list)
    for t in truths.values():
        by_contig[t["contig"]].append(t)
    intr = {c: [i for t in v for i in t["introns"]] for c, v in by_contig.items()}
    res = {}
    for arm, specs in CONFIG["models"].items():
        for key, rel in specs.items():
            f = Path(export) / sid / "runs" / arm / rel / "models.gtf.gz"
            if not f.exists():
                continue
            cnt = {"conv": [0] * 5, "long": [0] * 5}
            for mdl in ev.parse_models(str(f)).values():
                if mdl["contig"] not in by_contig:
                    continue
                k = classify_model(mdl, by_contig[mdl["contig"]], intr[mdl["contig"]])[0]
                cnt["conv" if len(mdl["contig"]) <= 5 else "long"][k] += 1
            res.setdefault(arm, {})[key] = cnt
    return res


def fidelity(export, sid, truths):
    d = Path(export) / sid / "evaluation" / "read_fidelity"
    out = {}
    p = d / f"{sid}.trim3p.summary.tsv"
    if p.exists():
        for r in csv.DictReader(open(p), delimiter="\t"):
            if r["gate"] == "all_primary_sirv_alignments":
                out.setdefault("cats", {}).setdefault(r["scope"], {})[r["category"]] = int(r["reads"])
    p = d / f"{sid}.trim3p.target_summary.tsv"
    if p.exists():
        length = {k: sum(b - a + 1 for a, b in m["exons"]) / 1000 for k, m in truths.items()}
        acc = defaultdict(lambda: [0, 0])
        per = {}
        for r in csv.DictReader(open(p), delimiter="\t"):
            if r["gate"] != "all_primary_sirv_alignments" or r["scope"] != "all_sirv":
                continue
            t = r["truth_transcript"]
            if t not in length:
                continue
            n = sum(int(v) for k, v in r.items() if k not in ("gate", "scope", "truth_transcript"))
            ex = int(r["exact_model_50bp"])
            label = next(lb for lb, hi in CONFIG["length_bins"] if length[t] <= hi)
            acc[label][0] += n
            acc[label][1] += ex
            per[t] = [n, ex]
        out["bins"] = [[lb, acc[lb][0], round(100 * acc[lb][1] / acc[lb][0], 2) if acc[lb][0] else None]
                       for lb, _ in CONFIG["length_bins"]]
        out["per_truth"] = per
    return out


def extraction(export, sid):
    p = Path(export) / sid / "input" / "extraction_summary.tsv"
    if not p.exists():
        return {}
    return dict(line.split("\t", 1) for line in p.read_text().splitlines()[1:] if "\t" in line)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--export", default=CONFIG["export"])
    ap.add_argument("--truth", default=CONFIG["truth"])
    ap.add_argument("--out", default=CONFIG["out"])
    a = ap.parse_args()
    truths = ev.parse_models(str(a.truth))
    met, tsize = metrics(a.export)
    samples = []
    for sid, plat, tissue, group, cond in CONFIG["samples"]:
        ids = [sid] + ([sid + "_ds"] if plat == "10x" and sid + "_ds" in met else [])
        for s in ids:
            if s not in met:
                continue
            x = extraction(a.export, s)
            samples.append({"id": s, "platform": "10x_ds" if s.endswith("_ds") else plat, "tissue": tissue, "group": group,
                            "cond": cond, "parent": sid if s != sid else None,
                            "reads": int(x.get("structural_selected", 0) or 0),
                            "parent_reads": int(x["parent_selected"]) if "parent_selected" in x else None,
                            "ds_rule": x.get("ds_rule")})
    data = {"truth_sizes": tsize, "samples": samples, "metrics": met,
            "truth_len": {k: round(sum(b - a + 1 for a, b in m["exons"]) / 1000, 3) for k, m in truths.items()},
            "composition": {s["id"]: composition(a.export, s["id"], truths) for s in samples},
            "fidelity": {s["id"]: fidelity(a.export, s["id"], truths) for s in samples}}
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, separators=(",", ":"), ensure_ascii=False))
    print(out, round(out.stat().st_size / 1e3, 1), "kB", [s["id"] for s in samples])


if __name__ == "__main__":
    main()
