#!/usr/bin/env python3
"""Per-sample data bundle for the SIRV read browser (gzip+base64 JSON).

Streams the BAM twice per SIRV contig, so it scales to 10x samples with millions of
SIRV reads: pass 1 counts coverage (numpy), junctions and read classes over every
read and picks the displayed subset (stratified by read class); pass 2 serialises
only the picked reads.

  browser_bundle.py --name BD206a --bam reads.untrimmed.bam --read-detail X.read_detail.tsv \
      --truth set4_structural_truth.gtf --out BD206a.b64 \
      --model reference_supplied:FC060_N500=fc/ref_N500/models.gtf ...
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import evaluate_structures as ev  # noqa: E402

CONFIG = {
    "max_reads_per_contig": 500,
    "min_per_category": 70,
    "junction_min_reads": 2,
    "cov_max_bins": 1600,
    "pad": 150,
    "seed": 7,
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
    ap.add_argument("--name", required=True)
    ap.add_argument("--bam", required=True, help="reads to display (untrimmed, indexed)")
    ap.add_argument("--read-detail", required=True, help="classify_sirv_read_fidelity.py read_detail.tsv")
    ap.add_argument("--truth", required=True)
    ap.add_argument("--model", action="append", default=[], help="ARM:KEY=models.gtf (repeatable)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    cfg = CONFIG
    rnd = random.Random(cfg["seed"])

    truths = ev.parse_models(a.truth)
    by_contig = defaultdict(list)
    for t in truths.values():
        by_contig[t["contig"]].append(t)
    bam = pysam.AlignmentFile(a.bam)
    lengths = dict(zip(bam.references, bam.lengths))
    contigs = sorted((c for c in by_contig if c in lengths), key=lambda c: (len(c) > 5, int(c[4:])))

    cats = defaultdict(dict)
    with open(a.read_detail) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            cats[row["contig"]][row["read_id"]] = (CAT_CODE.get(row["category"], 4), row["best_truth"], row["d5"], row["d3"])

    model_sets = {}
    for spec in a.model:
        arm_key, path = spec.split("=", 1)
        arm, key = arm_key.split(":", 1)
        model_sets[(arm, key)] = load_models(path, set(contigs))

    keep = lambda r: not (r.is_secondary or r.is_supplementary or r.is_unmapped)  # noqa: E731
    out = {"name": a.name, "contigs": []}
    for c in contigs:
        tr = by_contig[c]
        lo = max(0, min(t["start"] for t in tr) - 1 - cfg["pad"])
        hi = min(lengths[c], max(t["end"] for t in tr) + cfg["pad"])
        t_introns = [i for t in tr for i in t["introns"]]
        span = hi - lo
        binw = max(1, -(-span // cfg["cov_max_bins"]))
        diff = np.zeros(span + 1, dtype=np.int64)
        junc = Counter()
        groups = defaultdict(list)
        nrec = 0
        # pass 1: every read -> coverage, junctions, class counts, candidate names per class
        for r in bam.fetch(c, lo, hi):
            if not keep(r):
                continue
            nrec += 1
            for bs, be in r.get_blocks():
                s0, e0 = max(bs, lo) - lo, min(be, hi) - lo
                if e0 > s0:
                    diff[s0] += 1
                    diff[e0] -= 1
            pos = r.reference_start
            for op, n in r.cigartuples or []:
                if op in (0, 2, 7, 8):
                    pos += n
                elif op == 3:
                    junc[(pos, pos + n, "-" if r.is_reverse else "+")] += 1
                    pos += n
            groups[cats[c].get(r.query_name, (-1,))[0]].append(r.query_name)
        depth = np.cumsum(diff)[:span]
        nb = -(-span // binw)
        pad_len = nb * binw - span
        cov = np.pad(depth, (0, pad_len)).reshape(nb, binw).sum(axis=1) / binw
        cov = [round(float(v), 1) for v in cov]
        catc = Counter({k: len(v) for k, v in groups.items()})
        js = []
        for (s, e, st), k in junc.most_common():
            if k < cfg["junction_min_reads"] and len(js) > 30:
                continue
            ann = any(abs(s + 1 - i[0]) <= FUZZY and abs(e - i[1]) <= FUZZY for i in t_introns)
            js.append([s, e, k, int(ann), st])
        js = js[:160]
        # stratified subset of names
        budget = cfg["max_reads_per_contig"]
        if nrec <= budget:
            chosen = {n for v in groups.values() for n in v}
        else:
            quota = {k: min(len(v), cfg["min_per_category"]) for k, v in groups.items()}
            left = budget - sum(quota.values())
            tot = sum(len(v) - quota[k] for k, v in groups.items())
            chosen = set()
            for k, v in sorted(groups.items()):
                extra = int(round(left * (len(v) - quota[k]) / tot)) if tot else 0
                chosen.update(rnd.sample(v, min(len(v), quota[k] + extra)))
        del groups
        # pass 2: serialise only the chosen reads
        picked = [r for r in bam.fetch(c, lo, hi) if keep(r) and r.query_name in chosen]
        picked.sort(key=lambda r: (r.reference_start, r.reference_end))
        reads = [read_record(r, cats[c]) for r in picked]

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
            "nreads": nrec, "cat": {str(k): v for k, v in catc.items()}, "shown": len(reads),
            "binw": binw, "cov": cov, "junc": js, "reads": reads, "models": mdl,
        })
        print(f"[{a.name}] {c}: {nrec} reads, {len(reads)} shown", file=sys.stderr)
    raw = json.dumps(out, separators=(",", ":")).encode()
    gz = gzip.compress(raw, 9)
    Path(a.out).write_text(base64.b64encode(gz).decode())
    print(f"[{a.name}] bundle json={len(raw)/1e6:.2f} MB gz={len(gz)/1e6:.2f} MB -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
