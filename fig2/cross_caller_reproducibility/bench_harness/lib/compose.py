#!/usr/bin/env python3
"""Composition of each caller's output, by pigeon class -- models and read mass.

    python lib/compose.py --runs RUNS --pigeon PIGEON --out eval/composition.json \
        --samples kin hm nd --callers ... --arm full

TWO PANELS, TWO DENOMINATORS

Panel (a) counts MODELS: what fraction of the things a caller emitted fall in
each class. Panel (b) counts READ MASS: what fraction of the reads a caller
assigned land in each class. They answer different questions and routinely
disagree -- a caller can emit 30% novel models carrying 5% of the reads, which
is the difference between "most of what it says is novel" and "most of what it
sees is novel".

WHERE THE CLASS COMES FROM

pigeon's structural_category and subcategory, for every caller, so one rule
labels all eight bars. Each caller's own categories are kept alongside where
they exist, but are never mixed into the same bar: two callers' "FSM" are two
different definitions unless one classifier produced both.

WHERE THE READS COME FROM

n_reads on the transcript row of the normalised models.gtf -- the one support
number that means the same thing tree-wide. FLAMES is the exception: its
find_isoform run does no quantification, so every model carries -1. Those are
counted in the model panel and EXCLUDED from the read panel, with the count
reported, rather than silently treated as zero.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import sys
from collections import defaultdict

TX = re.compile(r'transcript_id "([^"]*)"')
NR = re.compile(r'n_reads "(-?\d+)"')
CAT = re.compile(r'category "([^"]*)"')


def _open(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


# Display classes, in stacking order. The mapping is explicit rather than
# derived so that a pigeon subcategory nobody anticipated lands in a visible
# "other" bucket instead of silently joining whichever class sorts first.
ORDER = [
    "FSM (reference match)", "FSM, alt 3' end", "FSM, alt 5' end",
    "FSM, alt both ends", "ISM, 3' fragment", "ISM, 5' fragment",
    "ISM, internal fragment", "Novel in catalog", "Novel not in catalog",
    "Genic", "Antisense", "Fusion", "Intergenic", "Mono-exon", "Other",
]

FSM_SUB = {
    "reference_match": "FSM (reference match)",
    "alternative_3end": "FSM, alt 3' end",
    "alternative_5end": "FSM, alt 5' end",
    "alternative_3end5end": "FSM, alt both ends",
    "mono-exon": "Mono-exon",
}
ISM_SUB = {
    "3prime_fragment": "ISM, 3' fragment",
    "5prime_fragment": "ISM, 5' fragment",
    "internal_fragment": "ISM, internal fragment",
    "intron_retention": "ISM, internal fragment",
    "mono-exon": "Mono-exon",
}
SIMPLE = {
    "novel_in_catalog": "Novel in catalog",
    "novel_not_in_catalog": "Novel not in catalog",
    "genic": "Genic", "genic_intron": "Genic",
    "antisense": "Antisense", "fusion": "Fusion",
    "intergenic": "Intergenic",
}


def display_class(cat, sub):
    cat = (cat or "").strip()
    sub = (sub or "").strip()
    if cat == "full-splice_match":
        return FSM_SUB.get(sub, "FSM, alt both ends")
    if cat == "incomplete-splice_match":
        return ISM_SUB.get(sub, "ISM, internal fragment")
    if sub == "mono-exon" and cat in ("genic", "intergenic"):
        return "Mono-exon"
    return SIMPLE.get(cat, "Other")


def load_reads(gtf):
    out = {}
    native = {}
    with _open(gtf) as fh:
        for ln in fh:
            if ln[0] == "#":
                continue
            f = ln.split("\t", 9)
            if len(f) < 9 or f[2] != "transcript":
                continue
            m = TX.search(f[8])
            if not m:
                continue
            nr = NR.search(f[8])
            out[m.group(1)] = int(nr.group(1)) if nr else -1
            c = CAT.search(f[8])
            if c:
                native[m.group(1)] = c.group(1)
    return out, native


def load_classification(path):
    """pigeon *_classification.txt -> {isoform: (structural_category, subcategory)}"""
    out = {}
    with _open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        try:
            i_id = hdr.index("isoform")
            i_cat = hdr.index("structural_category")
        except ValueError:
            raise SystemExit(f"{path}: not a pigeon classification table ({hdr[:4]})")
        i_sub = hdr.index("subcategory") if "subcategory" in hdr else None
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) <= i_cat:
                continue
            out[f[i_id]] = (f[i_cat], f[i_sub] if i_sub is not None and len(f) > i_sub else "")
    return out


# Both isoseq arms come out of ONE `pigeon classify` on the collapsed GFF, and
# only the isoseq_pigeon run directory carries the link to it. The filtered arm
# keeps the collapse transcript ids, so the same table serves both: each arm is
# joined against ITS OWN models.gtf, so isoseq_pigeon picks up only the ids that
# survived its filter.
ALIAS = {"isoseq": "isoseq_pigeon"}


def find_classification(pigeon_root, runs, sample, caller, arm):
    """Ours under pigeon/<sample>/<caller>/, or the linked one in a run dir."""
    d = os.path.join(pigeon_root, sample, caller)
    if os.path.isdir(d):
        for f in sorted(os.listdir(d)):
            if f.endswith("_classification.txt"):
                return os.path.join(d, f)
    for name in (caller, ALIAS.get(caller)):
        if not name:
            continue
        d = os.path.join(runs, sample, name, arm, "pigeon")
        if not os.path.isdir(d):
            continue
        # Prefer the UNFILTERED classification: it covers every model in
        # models.gtf, while filtered_lite covers only survivors -- and joining
        # a caller's models against a filtered table would silently push
        # everything the filter removed into "Other".
        cands = [f for f in sorted(os.listdir(d)) if f.endswith("_classification.txt")]
        plain = [f for f in cands if "filtered" not in f]
        if plain or cands:
            return os.path.join(d, (plain or cands)[0])
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--pigeon", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--arm", default="full")
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--callers", nargs="+", required=True)
    a = ap.parse_args()

    res = {"order": ORDER, "arm": a.arm, "samples": a.samples, "callers": [],
           "data": {}, "notes": {}}
    for t in a.callers:
        got = False
        for s in a.samples:
            gtf = os.path.join(a.runs, s, t, a.arm, "models.gtf")
            if not os.path.exists(gtf):
                continue
            cls_path = find_classification(a.pigeon, a.runs, s, t, a.arm)
            if not cls_path:
                print(f"[compose] {t}/{s}: no classification -- skipped", file=sys.stderr)
                continue
            reads, native = load_reads(gtf)
            cls = load_classification(cls_path)
            n_models = defaultdict(int)
            n_reads = defaultdict(int)
            unclassified = 0
            uncounted = 0
            for tid, nr in reads.items():
                cs = cls.get(tid)
                if cs is None:
                    unclassified += 1
                    k = "Other"
                else:
                    k = display_class(*cs)
                n_models[k] += 1
                if nr >= 0:
                    n_reads[k] += nr
                else:
                    uncounted += 1
            res["data"].setdefault(t, {})[s] = {
                "models": {k: n_models.get(k, 0) for k in ORDER},
                "reads": {k: n_reads.get(k, 0) for k in ORDER},
                "n_models": len(reads),
                "n_reads": int(sum(n_reads.values())),
                "unclassified": unclassified,
                "uncounted": uncounted,
                "classification": os.path.relpath(cls_path, a.runs),
                "native_categories": len(native),
            }
            got = True
            print(f"[compose] {t}/{s}: {len(reads):,} models, "
                  f"{sum(n_reads.values()):,} reads, "
                  f"{unclassified:,} unclassified, {uncounted:,} uncounted",
                  file=sys.stderr)
        if got:
            res["callers"].append(t)
            anys = next(iter(res["data"][t].values()))
            if anys["uncounted"] == anys["n_models"]:
                res["notes"][t] = ("no read counts: every model carries n_reads -1, "
                                   "so this caller is absent from the read-mass panel")
            elif anys["unclassified"]:
                res["notes"][t] = (f"{anys['unclassified']:,} models had no pigeon row "
                                   "and are shown as Other")

    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump(res, fh)
    print(f"[compose] wrote {a.out} for {len(res['callers'])} callers", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
