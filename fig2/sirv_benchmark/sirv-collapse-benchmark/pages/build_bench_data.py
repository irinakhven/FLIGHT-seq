#!/usr/bin/env python3
"""Collect benchmark metrics for the dashboard page (one JSON for all samples).

Reads only results/ (written by 04_collect_results.sh) and the SIRV truth GTF.
FlightCollapse 0.6.0 must be importable: its post-hoc module recomputes the 0.6.0
consolidation (N tolerances x sub-chain filter) from the 0.5.1 native output, which
reproduces a real 0.6.0 run exactly. Run it with the fc060 environment's python:

  python pages/build_bench_data.py [--results results] [--truth reference/build/set4_structural_truth.gtf] [--out build/bench.json]
"""
from __future__ import annotations

import argparse
import csv
import json
import re as _re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "lib"))
sys.path.insert(0, str(REPO / "pages"))
import evaluate_structures as ev  # noqa: E402
import posthoc_subchain_filter as scf  # noqa: E402
from build_browser_data import classify_model  # noqa: E402
import numpy as np  # noqa: E402
from flightcollapse import Config as FCConfig  # noqa: E402
from flightcollapse.model import TranscriptModel  # noqa: E402
from flightcollapse.posthoc import run_posthoc  # noqa: E402

CONFIG = {
    "results": REPO / "results",
    "truth": REPO / "reference" / "build" / "set4_structural_truth.gtf",
    "out": REPO / "build" / "bench.json",
    "samples": ["BD144_kin", "BD144_HM", "BD144_ND"],
    "supports": ["native", "ge1", "ge2", "ge5", "ge10", "ge20", "ge50"],
    "tols_live": [0, 30, 50, 100, 200, 300, 500, 750, 1000, 2000],
    "tols_post": [0, 50, 100, 200, 300, 500, 750, 1000, 2000],
    "composition": {
        "reference_supplied": [("Bambu", "runs/reference_supplied/bambu"), ("IsoQuant", "runs/reference_supplied/isoquant_v2"),
                               ("FLAIR", "runs/reference_supplied/flair"), ("FLAMES", "runs/reference_supplied/flames"),
                               ("Isosceles_min1", "runs/reference_supplied/isosceles_min1"), ("Isosceles_min50", "runs/reference_supplied/isosceles_min50"),
                               ("IsoSeq_Pigeon", "runs/reference_supplied/isoseq_pigeon")],
        "annotation_free": [("Bambu", "runs/annotation_free/bambu"), ("IsoQuant", "runs/annotation_free/isoquant_v2"),
                            ("FLAIR", "runs/annotation_free/flair_transcriptome"), ("IsoSeq_collapse", "runs/annotation_free/isoseq_collapse")],
    },
}


def gtf(path):
    """results/ ships GTFs gzipped: return PATH or PATH.gz, whichever exists (else PATH)."""
    p = Path(path)
    gz = Path(str(p) + ".gz")
    return gz if not p.exists() and gz.exists() else p


BLOCKS = {"exact": "full_model_end50_all_truth", "chain": "chain_all_truth"}


def m(block):
    return [block["predicted_models"], block["matched_predictions"], block["recovered_truth_models"], block["truth_models"],
            round(block["precision"], 5), round(block["recall"], 5), round(block["f1"], 5)]


def pack(values):
    out = {}
    for crit, key in BLOCKS.items():
        out[crit] = {"all": m(values["metrics"][key])}
        for st, short in (("conventional_SIRV", "conv"), ("long_SIRV", "long")):
            out[crit][short] = m(values["strata"][st][key])
    return out


def eval_block(preds, truths, crit):
    if crit == "exact":
        pred = lambda p, t: ev.criteria_match(p, t, 5, 50)
    else:
        pred = lambda p, t: ev.chain_match(p, t, 5)
    return ev.metric_block(preds, truths, pred)


def subchain_cells(root, arm, truths, sup_list):
    """Exploratory: post-hoc 3' collapse -> support filter -> reference-free sub-chain filter."""
    tc = {t["contig"] for t in truths.values()}
    strata = {"all": truths,
              "conv": {k: v for k, v in truths.items() if len(v["contig"]) <= 5},
              "long": {k: v for k, v in truths.items() if len(v["contig"]) > 5}}
    out = {}
    for n in CONFIG["tols_post"]:
        f = gtf(Path(root) / f"posthoc_3p/{arm}/end3_{n}/models.gtf")
        if not f.exists():
            continue
        raw = scf.load(f)
        for sup in sup_list:
            t = 0 if sup == "native" else int(sup[2:])
            kept = {k: v for k, v in raw.items() if v["support"] < 0 or v["support"] >= t}
            kept = scf.filter_models(kept, ratio=2.0, fuzzy=5)
            preds = {}
            for k, v in kept.items():
                if v["contig"] not in tc:
                    continue
                ex = v["exons"]
                preds[k] = {"id": k, "contig": v["contig"], "strand": v["strand"], "start": ex[0][0], "end": ex[-1][1],
                            "exons": ex, "introns": v["introns"], "attrs": {}}
            cell = {}
            for crit in ("exact", "chain"):
                cell[crit] = {}
                for st, tr in strata.items():
                    cs = {x["contig"] for x in tr.values()}
                    cell[crit][st] = m(eval_block({k: v for k, v in preds.items() if v["contig"] in cs}, tr, crit))
            out.setdefault(sup, {})[n] = cell
    return out


def fc060_models(root, arm, n, subchain=True):
    """FlightCollapse 0.6.0 consolidation (the shipped module) on the native 30 bp output."""
    f = gtf(Path(root) / f"runs/{arm}/flightcollapse_051/end3_30/models.gtf")
    if not f.exists():
        return None
    raw = scf.load(f)
    by, nxt = {}, 0
    for k, mm in raw.items():
        ex = [(a - 1, b) for a, b in mm["exons"]]
        intr = tuple((ex[i][1], ex[i + 1][0]) for i in range(len(ex) - 1))
        cat = _re.search(r'category "([^"]+)"', mm["lines"][0][8])
        sup = max(0, int(mm["support"]))
        t = TranscriptModel(model_id=k, contig=mm["contig"], strand=mm["strand"], exons=ex,
                            chain=intr[::-1] if mm["strand"] == "-" else intr,
                            category=cat.group(1) if cat else "",
                            reads=np.arange(nxt, nxt + sup, dtype=np.int64), n_reads=sup)
        nxt += sup
        by.setdefault(mm["contig"], []).append(t)
    cfg = FCConfig(); cfg.posthoc.end3_tolerance = n; cfg.posthoc.subchain_filter = subchain
    out = []
    for ctg, lst in by.items():
        out += run_posthoc(lst, ctg, None, cfg).models
    res = {}
    for i, t in enumerate(out):
        ex = [(a + 1, b) for a, b in t.exons]
        res[f"m{i}"] = {"id": f"m{i}", "contig": t.contig, "strand": t.strand, "start": ex[0][0], "end": ex[-1][1],
                        "exons": ex, "introns": [(ex[j][1] + 1, ex[j + 1][0] - 1) for j in range(len(ex) - 1)],
                        "attrs": {"n_reads": str(t.n_reads)}, "support": t.n_reads}
    return res


def fc060_cells(root, arm, truths, sup_list):
    strata = {"all": truths,
              "conv": {k: v for k, v in truths.items() if len(v["contig"]) <= 5},
              "long": {k: v for k, v in truths.items() if len(v["contig"]) > 5}}
    out = {}
    for n in CONFIG["tols_post"]:
        models = fc060_models(root, arm, n)
        if models is None:
            continue
        for sup in sup_list:
            t = 0 if sup == "native" else int(sup[2:])
            preds = {k: v for k, v in models.items() if v["support"] >= t}
            cell = {}
            for crit in ("exact", "chain"):
                cell[crit] = {}
                for st, tr in strata.items():
                    cs = {x["contig"] for x in tr.values()}
                    cell[crit][st] = m(eval_block({k: v for k, v in preds.items() if v["contig"] in cs}, tr, crit))
            out.setdefault(sup, {})[n] = cell
    return out


def load(p):
    p = Path(p)
    return json.loads(p.read_text()) if p.exists() else None


def composition(root, truths):
    by_contig = {}
    for t in truths.values():
        by_contig.setdefault(t["contig"], []).append(t)
    intr = {c: [i for t in v for i in t["introns"]] for c, v in by_contig.items()}
    res = {}
    for arm, specs in CONFIG["composition"].items():
        specs = list(specs) + [("FC_native30", f"runs/{arm}/flightcollapse_051/end3_30")] + \
            [(f"FC_N{n}", f"posthoc_3p/{arm}/end3_{n}") for n in CONFIG["tols_post"]]
        for label, rel in specs:
            cands = [gtf(Path(root) / r / "models.gtf") for r in rel.split("|")]
            f = next((c for c in cands if c.exists()), cands[-1])
            if not f.exists():
                continue
            cnt = {"conv": [0] * 5, "long": [0] * 5}
            for mdl in ev.parse_models(str(f)).values():
                if mdl["contig"] not in by_contig:
                    continue
                k = classify_model(mdl, by_contig[mdl["contig"]], intr[mdl["contig"]])[0]
                cnt["conv" if len(mdl["contig"]) <= 5 else "long"][k] += 1
            res.setdefault(arm, {})[label] = cnt
        for n in (200, 500):
            mods = fc060_models(root, arm, n)
            if mods is None:
                continue
            cnt = {"conv": [0] * 5, "long": [0] * 5}
            for mdl in mods.values():
                if mdl["contig"] not in by_contig:
                    continue
                k = classify_model(mdl, by_contig[mdl["contig"]], intr[mdl["contig"]])[0]
                cnt["conv" if len(mdl["contig"]) <= 5 else "long"][k] += 1
            res.setdefault(arm, {})[f"FC060_N{n}"] = cnt
    return res


def fidelity(d):
    out = {}
    p = Path(d) / "sirv_length_artifacts_minimap2_trim3p.by_length_bin.tsv"
    if p.exists():
        out["bins"] = list(csv.DictReader(open(p), delimiter="\t"))
    p = Path(d) / "minimap2_trim3p.summary.tsv"
    if p.exists():
        rows = [r for r in csv.DictReader(open(p), delimiter="\t") if r["gate"] == "all_primary_sirv_alignments"]
        out["cats"] = {f'{r["scope"]}:{r["category"]}': int(r["reads"]) for r in rows}
    p = Path(d) / "sirv_length_artifacts_minimap2_trim3p.stats.tsv"
    if p.exists():
        out["stats"] = p.read_text()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=CONFIG["results"])
    ap.add_argument("--truth", default=CONFIG["truth"])
    ap.add_argument("--out", default=CONFIG["out"])
    a = ap.parse_args()
    CONFIG.update(results=Path(a.results), truth=Path(a.truth), out=Path(a.out))
    truths = ev.parse_models(str(CONFIG["truth"]))
    data = {"samples": {}}
    for sid in CONFIG["samples"]:
        root = CONFIG["results"] / sid
        E = root / "evaluation"
        if not (E / "reference_supplied.posthoc3p.native.summary.json").exists():
            data["samples"][sid] = {"ready": False}
            continue
        S = {"ready": True, "metrics": {}, "truth": None}
        for arm in ("reference_supplied", "annotation_free"):
            for sup in CONFIG["supports"]:
                cell = {}
                callers = load(E / (f"annotation_free.complete.{sup}.summary.json" if arm == "annotation_free" else f"reference_supplied.{sup}.summary.json"))
                for meth, v in (callers or {}).get("methods", {}).items():
                    if meth.startswith("FlightCollapse"):
                        continue
                    cell[meth] = pack(v)
                if callers and S["truth"] is None:
                    S["truth"] = callers["truth"]
                post = load(E / f"{arm}.posthoc3p.{sup}.summary.json")
                cell["FC_post"] = {int(k.rsplit("_", 1)[1]): pack(v) for k, v in (post or {}).get("methods", {}).items()}
                live = load(E / f"{arm}.{sup}.summary.json")
                cell["FC_live"] = {int(k.rsplit("_", 1)[1]): pack(v) for k, v in (live or {}).get("methods", {}).items() if k.startswith("FlightCollapse")}
                S["metrics"].setdefault(arm, {})[sup] = cell
        for arm in ("reference_supplied", "annotation_free"):
            for sup, cell in fc060_cells(root, arm, truths, CONFIG["supports"]).items():
                S["metrics"][arm][sup]["FC_060"] = cell
            for sup in CONFIG["supports"]:
                run060 = load(E / f"{arm}.fc060.{sup}.summary.json")
                if run060:
                    S["metrics"][arm][sup]["FC_060_run"] = {int(k.rsplit("N", 1)[1]): pack(v) for k, v in run060["methods"].items()}
        S["composition"] = composition(root, truths)
        S["fidelity"] = fidelity(E / "read_fidelity")
        ex = root / "input" / "extraction_summary.tsv"
        if ex.exists():
            S["extraction"] = dict(line.rstrip("\n").split("\t", 1) for line in ex.read_text().splitlines()[1:] if "\t" in line)
        # callers whose run has not produced models yet: drop them from every cell
        # (otherwise they would be drawn as a 0-model caller at the origin) and list them
        S["pending"] = []
        for arm, specs in CONFIG["composition"].items():
            for label, rel in specs:
                cands = [gtf(root / r / "models.gtf") for r in rel.split("|")]
                path = next((c for c in cands if c.exists()), None)
                n_tx = sum(1 for line in ev.open_text(path) if "\ttranscript\t" in line) if path else 0
                if n_tx == 0:
                    S["pending"].append(f"{label} ({arm.replace('_', ' ')})")
                    for sup in CONFIG["supports"]:
                        S["metrics"][arm][sup].pop(label, None)
                    (S.get("composition") or {}).get(arm, {}).pop(label, None)
        S["callers_version"] = "v2 (corrected IsoQuant, FLAIR transcriptome)"
        data["samples"][sid] = S
    CONFIG["out"].parent.mkdir(parents=True, exist_ok=True)
    Path(CONFIG["out"]).write_text(json.dumps(data, separators=(",", ":")))
    print(CONFIG["out"], round(Path(CONFIG["out"]).stat().st_size / 1e6, 2), "MB",
          {k: v["ready"] for k, v in data["samples"].items()})


if __name__ == "__main__":
    main()
