#!/usr/bin/env python3
"""Per-sample data bundle for the SIRV read browser page (gzip+base64 JSON).

Needs the sample's reads, so it runs on the pipeline machine, not from results/ alone:

  python pages/build_browser_data.py --name BD144_HM --sample-dir results/BD144_HM \
      --bam work/BD144_HM/structural/input/BD144_HM_SIRV.flnc.minimap2.aligned.trim3p.bam \
      --read-detail work/BD144_HM/structural/evaluation/read_fidelity/minimap2_trim3p.read_detail.tsv \
      --out build/BD144_HM.b64

--sample-dir may be results/<S> (gzipped models) or the work folder itself.
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import json
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pysam

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "lib"))
sys.path.insert(0, str(REPO / "pages"))
import evaluate_structures as ev  # noqa: E402

CONFIG = {
    "truth": str(REPO / "reference" / "build" / "set4_structural_truth.gtf"),
    "max_reads_per_contig": 500,
    "min_per_category": 70,
    "junction_min_reads": 2,
    "cov_max_bins": 1600,
    "pad": 150,
    "seed": 7,
    "posthoc_tols": [0, 50, 100, 200, 300, 500, 750, 1000, 2000],
    "callers": {
        "reference_supplied": [
            ("Bambu", "runs/reference_supplied/bambu/models.gtf"),
            ("IsoQuant", "runs/reference_supplied/isoquant_v2/models.gtf|runs/reference_supplied/isoquant/models.gtf"),
            ("FLAIR", "runs/reference_supplied/flair/models.gtf"),
            ("FLAMES", "runs/reference_supplied/flames/models.gtf"),
            ("Isosceles_min1", "runs/reference_supplied/isosceles_min1/models.gtf"),
            ("Isosceles_min50", "runs/reference_supplied/isosceles_min50/models.gtf"),
            ("IsoSeq_Pigeon", "runs/reference_supplied/isoseq_pigeon/models.gtf"),
        ],
        "annotation_free": [
            ("Bambu", "runs/annotation_free/bambu/models.gtf"),
            ("IsoQuant", "runs/annotation_free/isoquant_v2/models.gtf|runs/annotation_free/isoquant/models.gtf"),
            ("FLAIR", "runs/annotation_free/flair_transcriptome/models.gtf|runs/annotation_free/flair/models.gtf"),
            ("IsoSeq_collapse", "runs/annotation_free/isoseq_collapse/models.gtf"),
            ("FLAMES_nullGTF", "runs/annotation_free/flames_null_gtf/models.gtf"),
            ("Isosceles_min1_nullGTF", "runs/annotation_free/isosceles_min1_null_gtf/models.gtf"),
            ("Isosceles_min50_nullGTF", "runs/annotation_free/isosceles_min50_null_gtf/models.gtf"),
            ("IsoSeq_Pigeon_nullGTF", "runs/annotation_free/isoseq_pigeon_null_gtf/models.gtf"),
        ],
    },
}
CAT_CODE = {
    "exact_model_50bp": 0, "exact_model_100bp_only": 1, "annotated_chain_end_discordant": 1,
    "compatible_partial_structure": 2, "incompatible_known_junction_combo": 3,
    "novel_junction_structure": 3, "strand_incompatible": 3,
}
FUZZY = 5


def classify_model(pred, truths_on_contig, truth_introns):
    """0 exact(±50 ends) 1 chain ok, ends off 2 fragment 3 novel junction 4 other."""
    best, d5, d3 = "", None, None
    chain = [t for t in truths_on_contig if ev.chain_match(pred, t, FUZZY)]
    if chain:
        p5, p3 = ev.end_coords(pred)
        t = min(chain, key=lambda t: abs(p5 - ev.end_coords(t)[0]) + abs(p3 - ev.end_coords(t)[1]))
        t5, t3 = ev.end_coords(t)
        best, d5, d3 = t["id"], p5 - t5, p3 - t3
        if pred["strand"] == "-":
            d5, d3 = -d5, -d3
        return (0 if abs(d5) <= 50 and abs(d3) <= 50 else 1), best, d5, d3
    def known(i):
        return any(abs(i[0] - j[0]) <= FUZZY and abs(i[1] - j[1]) <= FUZZY for j in truth_introns)
    if any(not known(i) for i in pred["introns"]):
        return 3, best, d5, d3
    pi = pred["introns"]
    for t in truths_on_contig:
        if t["strand"] != pred["strand"]:
            continue
        ti = t["introns"]
        if not pi:
            if any(a - 5 <= pred["start"] and pred["end"] <= b + 5 for a, b in t["exons"]):
                return 2, t["id"], None, None
            continue
        for k in range(len(ti) - len(pi) + 1):
            if all(abs(pi[m][0] - ti[k + m][0]) <= FUZZY and abs(pi[m][1] - ti[k + m][1]) <= FUZZY for m in range(len(pi))):
                return 2, t["id"], None, None
    return 4, best, d5, d3


def _exists(p):
    return Path(p).exists() or Path(str(p) + ".gz").exists()


def load_models(path, contigs):
    if not _exists(path):
        return None
    models = ev.parse_models(path)
    out = defaultdict(list)
    for m in models.values():
        if m["contig"] in contigs:
            out[m["contig"]].append(m)
    return out


def read_record(r, contig_cats):
    blocks, dels, ins, introns = [], [], [], []
    pos = r.reference_start
    cig = r.cigartuples or []
    clipL = cig[0][1] if cig and cig[0][0] == 4 else 0
    clipR = cig[-1][1] if cig and cig[-1][0] == 4 else 0
    bs = pos
    for op, n in cig:
        if op in (0, 7, 8):
            pos += n
        elif op == 2:
            dels.append([pos, n]); pos += n
        elif op == 3:
            blocks.append([bs, pos]); introns.append((pos, pos + n)); pos += n; bs = pos
        elif op == 1:
            ins.append([pos, n])
    blocks.append([bs, pos])
    mm = []
    try:
        seq = r.query_sequence
        for q, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if rb is not None and rb.islower():
                mm.append([rp, seq[q]])
    except Exception:
        pass
    cat, best, d5, d3 = contig_cats.get(r.query_name, (-1, "", "", ""))
    return {
        "n": r.query_name, "s": r.reference_start, "e": r.reference_end, "st": "-" if r.is_reverse else "+",
        "c": cat, "b": best, "d5": d5, "d3": d3, "q": r.query_length or r.infer_read_length(),
        "cl": clipL, "cr": clipR, "bl": blocks, "de": [d for d in dels if d[1] >= 1], "in": ins, "mm": mm,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample-dir", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--read-detail", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--truth", default=CONFIG["truth"])
    ap.add_argument("--fc-native", default="runs/{arm}/flightcollapse_051/end3_30/models.gtf")
    ap.add_argument("--fc-posthoc", default="posthoc_3p/{arm}/end3_{n}/models.gtf")
    a = ap.parse_args()
    cfg = CONFIG
    rnd = random.Random(cfg["seed"])
    D = Path(a.sample_dir)

    truths = ev.parse_models(a.truth)
    by_contig = defaultdict(list)
    for t in truths.values():
        by_contig[t["contig"]].append(t)
    bam = pysam.AlignmentFile(a.bam)
    lengths = dict(zip(bam.references, bam.lengths))
    contigs = sorted(by_contig, key=lambda c: (len(c) > 5, int(c[4:])))

    cats = defaultdict(dict)
    with open(a.read_detail) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            cats[row["contig"]][row["read_id"]] = (CAT_CODE.get(row["category"], 4), row["best_truth"], row["d5"], row["d3"])

    out = {"name": a.name, "contigs": []}
    model_sets = {}
    for arm, specs in cfg["callers"].items():
        for label, rel in specs:
            cands = [D / r for r in rel.split("|")]
            path = next((c for c in cands if _exists(c)), cands[-1])
            model_sets[(arm, label)] = load_models(path, set(contigs))
        model_sets[(arm, "FC_native30")] = load_models(D / a.fc_native.format(arm=arm), set(contigs))
        for n in cfg["posthoc_tols"]:
            model_sets[(arm, f"FC_N{n}")] = load_models(D / a.fc_posthoc.format(arm=arm, n=n), set(contigs))
            # FlightCollapse 0.6.0: the shipped consolidation module on the native output
            from build_bench_data import fc060_models
            mods = fc060_models(D, arm, n)
            if mods is not None:
                grp = defaultdict(list)
                for mm in mods.values():
                    if mm["contig"] in contigs:
                        grp[mm["contig"]].append(mm)
                model_sets[(arm, f"FC060_N{n}")] = grp

    for c in contigs:
        tr = by_contig[c]
        lo = max(0, min(t["start"] for t in tr) - 1 - cfg["pad"])
        hi = min(lengths[c], max(t["end"] for t in tr) + cfg["pad"])
        t_introns = [i for t in tr for i in t["introns"]]
        recs = [r for r in bam.fetch(c, lo, hi) if not (r.is_secondary or r.is_supplementary or r.is_unmapped)]
        catc = Counter(cats[c].get(r.query_name, (-1,))[0] for r in recs)
        # coverage + junctions over all reads
        span = hi - lo
        binw = max(1, -(-span // cfg["cov_max_bins"]))
        cov = [0] * (-(-span // binw))
        junc = Counter()
        for r in recs:
            for bs, be in r.get_blocks():
                for b in range(max(bs, lo) - lo, min(be, hi) - lo, 1):
                    cov[b // binw] += 1
            pos = r.reference_start
            for op, n in r.cigartuples or []:
                if op in (0, 2, 7, 8):
                    pos += n
                elif op == 3:
                    junc[(pos, pos + n, "-" if r.is_reverse else "+")] += 1; pos += n
        cov = [round(v / binw, 1) for v in cov]
        js = []
        for (s, e, st), k in junc.most_common():
            if k < cfg["junction_min_reads"] and len(js) > 30:
                continue
            ann = any(abs(s + 1 - i[0]) <= FUZZY and abs(e - i[1]) <= FUZZY for i in t_introns)
            js.append([s, e, k, int(ann), st])
        js = js[:160]
        # stratified downsample
        groups = defaultdict(list)
        for r in recs:
            groups[cats[c].get(r.query_name, (-1,))[0]].append(r)
        budget = cfg["max_reads_per_contig"]
        chosen = []
        if len(recs) <= budget:
            chosen = recs
        else:
            quota = {k: min(len(v), cfg["min_per_category"]) for k, v in groups.items()}
            left = budget - sum(quota.values())
            tot = sum(len(v) - quota[k] for k, v in groups.items())
            for k, v in groups.items():
                extra = int(round(left * (len(v) - quota[k]) / tot)) if tot else 0
                chosen += rnd.sample(v, min(len(v), quota[k] + extra))
        chosen.sort(key=lambda r: (r.reference_start, r.reference_end))
        reads = [read_record(r, cats[c]) for r in chosen]

        mdl = {}
        for (arm, label), sets in model_sets.items():
            if sets is None:
                mdl.setdefault(arm, {})[label] = None
                continue
            rows = []
            for m in sorted(sets.get(c, []), key=lambda m: (m["start"], m["end"])):
                st, best, d5, d3 = classify_model(m, tr, t_introns)
                try:
                    nr = int(float(m["attrs"].get("n_reads", "-1")))
                except ValueError:
                    nr = -1
                rows.append({"id": m["id"], "st": m["strand"], "ex": [[s - 1, e] for s, e in m["exons"]],
                             "n": nr, "k": st, "b": best, "d5": d5, "d3": d3,
                             "mem": len(m["attrs"].get("collapsed_members", "").split(",")) if m["attrs"].get("collapsed_members") else None})
            mdl.setdefault(arm, {})[label] = rows
        out["contigs"].append({
            "id": c, "len": lengths[c], "lo": lo, "hi": hi, "conv": len(c) <= 5,
            "truth": [{"id": t["id"], "st": t["strand"], "ex": [[s - 1, e] for s, e in t["exons"]]} for t in sorted(tr, key=lambda t: t["id"])],
            "nreads": len(recs), "cat": {str(k): v for k, v in catc.items()}, "shown": len(reads),
            "binw": binw, "cov": cov, "junc": js, "reads": reads, "models": mdl,
        })
        print(c, len(recs), len(reads), file=sys.stderr)
    raw = json.dumps(out, separators=(",", ":")).encode()
    gz = gzip.compress(raw, 9)
    Path(a.out).write_text(base64.b64encode(gz).decode())
    print(f"{a.name}: json={len(raw)/1e6:.2f}MB gz={len(gz)/1e6:.2f}MB", file=sys.stderr)


if __name__ == "__main__":
    main()
