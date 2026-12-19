#!/usr/bin/env python3
"""Choose which conventional SIRV transcripts to hide from the annotation.

Hold-out benchmark: every caller runs in its reference-guided mode with an
annotation that lacks a few true SIRV transcripts, and we measure whether the
hidden transcripts come back from the reads. Three folds, two transcripts per
SIRV1-7 gene per fold, no transcript hidden twice.

Eligibility (so a miss means the caller missed it, not that the data lack it):
  * multi-exonic, conventional SIRV1-7
  * intron chain unique among all 84 truth models (a transcript that differs
    from another only by its ends is an end-variant test, not a structure test)
  * >= MIN_EXACT reads whose full structure matches it (+-5 bp junctions,
    +-50 bp ends) in EVERY sample

Type of each hidden transcript, judged against the annotation that remains in
its fold (the other hidden transcript of the same gene is also absent):
  NNC       at least one intron absent from every remaining annotated model
  NIC_sub   all introns known; chain is a contiguous sub-chain of a remaining model
  NIC       all introns known, new combination
Folds are drawn by seeded random search to balance the types across folds.

Run after stage 02 for all three samples (WORK_ROOT as in config.sh); the published
design is reference/holdout_folds.tsv. Writes holdout_folds.tsv: fold, gene, transcript_id, type, n_introns,
novel_introns, exact_reads_<sample>...
"""
from __future__ import annotations

import csv
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
WORK = Path(__import__("os").environ.get("WORK_ROOT", REPO / "work"))
CONFIG = {
    "truth": str(REPO / "reference" / "build" / "set4_structural_truth.gtf"),
    "evaluator_dir": str(REPO / "lib"),
    # per-read classification written by stage 02 (phase "length")
    "read_detail": {s: str(WORK / s / "structural" / "evaluation" / "read_fidelity" / "minimap2_trim3p.read_detail.tsv")
                    for s in ("BD144_kin", "BD144_HM", "BD144_ND")},
    "genes": ["SIRV1", "SIRV2", "SIRV3", "SIRV4", "SIRV5", "SIRV6", "SIRV7"],
    "n_folds": 3,
    "per_gene": 2,
    "min_exact": 20,
    "fuzzy": 5,
    "seed": 51,
    "tries": 20000,
    "out": str(REPO / "reference" / "holdout_folds.tsv"),
}

sys.path.insert(0, CONFIG["evaluator_dir"])
import evaluate_structures as ev  # noqa: E402


def same_intron(a, b, fz):
    return abs(a[0] - b[0]) <= fz and abs(a[1] - b[1]) <= fz


def is_contiguous_subchain(small, big, fz):
    n = len(small)
    if n == 0 or n >= len(big):
        return False
    return any(all(same_intron(small[i], big[k + i], fz) for i in range(n)) for k in range(len(big) - n + 1))


def classify(tx, remaining, fz):
    known = [i for m in remaining for i in m["introns"]]
    novel = [i for i in tx["introns"] if not any(same_intron(i, k, fz) for k in known)]
    if novel:
        return "NNC", len(novel)
    if any(is_contiguous_subchain(tx["introns"], m["introns"], fz) for m in remaining):
        return "NIC_sub", 0
    return "NIC", 0


def main():
    cfg = CONFIG
    fz = cfg["fuzzy"]
    truth = ev.parse_models(cfg["truth"])
    by_gene = defaultdict(list)
    for t in truth.values():
        if t["contig"] in cfg["genes"]:
            by_gene[t["contig"]].append(t)

    exact = {s: Counter() for s in cfg["read_detail"]}
    for s, path in cfg["read_detail"].items():
        with open(path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["category"] == "exact_model_50bp" and row["best_truth"]:
                    exact[s][row["best_truth"]] += 1

    def chain_dup(t):
        return any(o["id"] != t["id"] and ev.chain_match(t, o, fz) for o in truth.values())

    eligible = {}
    for g in cfg["genes"]:
        el = [t for t in by_gene[g] if t["introns"] and not chain_dup(t)
              and all(exact[s][t["id"]] >= cfg["min_exact"] for s in exact)]
        eligible[g] = sorted(el, key=lambda t: t["id"])
        print(f"{g}: {len(by_gene[g])} models, {len(el)} eligible "
              f"({', '.join(t['id'] for t in el)})", file=sys.stderr)

    rnd = random.Random(cfg["seed"])
    nf, k = cfg["n_folds"], cfg["per_gene"]
    best, best_score = None, None
    for _ in range(cfg["tries"]):
        folds = [[] for _ in range(nf)]
        for g in cfg["genes"]:
            pool = eligible[g][:]
            rnd.shuffle(pool)
            # round-robin over folds, at most k per fold; genes with fewer than
            # nf*k eligible transcripts give fewer to the later folds
            for i, t in enumerate(pool[:nf * k]):
                folds[i % nf].append(t)
        rows = []
        for f, hidden in enumerate(folds):
            hid = {t["id"] for t in hidden}
            for t in hidden:
                remaining = [m for m in by_gene[t["contig"]] if m["id"] not in hid]
                typ, nnov = classify(t, remaining, fz)
                rows.append((f, t, typ, nnov))
        per_fold = [Counter(r[2] for r in rows if r[0] == f) for f in range(nf)]
        # balance: every fold should test both new junctions and new combinations
        score = (min(c["NNC"] for c in per_fold) + min(c["NIC"] + c["NIC_sub"] for c in per_fold),
                 min(c["NIC_sub"] for c in per_fold), len(rows))
        if best_score is None or score > best_score:
            best, best_score = rows, score
    out = Path(cfg["out"])
    out.parent.mkdir(parents=True, exist_ok=True)
    samples = list(cfg["read_detail"])
    with open(out, "w") as fh:
        fh.write("\t".join(["fold", "gene", "transcript_id", "type", "n_introns", "novel_introns"]
                           + [f"exact_reads_{s}" for s in samples]) + "\n")
        for f, t, typ, nnov in sorted(best, key=lambda r: (r[0], r[1]["contig"], r[1]["id"])):
            fh.write("\t".join(map(str, [f"f{f + 1}", t["contig"], t["id"], typ, len(t["introns"]), nnov]
                                   + [exact[s][t["id"]] for s in samples])) + "\n")
    for f in range(nf):
        c = Counter(r[2] for r in best if r[0] == f)
        print(f"f{f + 1}: {sum(c.values())} hidden  " + "  ".join(f"{k}={v}" for k, v in sorted(c.items())),
              file=sys.stderr)
    print(out)


if __name__ == "__main__":
    main()
