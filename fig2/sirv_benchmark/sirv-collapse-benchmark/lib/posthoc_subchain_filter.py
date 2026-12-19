#!/usr/bin/env python3
"""Reference-free sub-chain (fragment) filter for a normalized model GTF.

EXPLORATORY: not part of the SIRV_051 benchmark definition.

A model is removed when its ordered intron chain is a contiguous sub-chain
(every junction within +/- FUZZY bp) of a longer model on the same contig and
strand whose read support is >= RATIO x its own. A mono-exonic model is
removed when it lies inside one exon of such a model. No annotation is used.
This targets 5'-truncated / internally primed fragments, which are the
dominant false-positive class of annotation-free FlightCollapse on SIRVs.
Genuine alternative-TSS isoforms that are strict sub-chains survive only if
their support is high relative to the containing model (RATIO).
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
from collections import defaultdict
from pathlib import Path

ATTR = re.compile(r'([A-Za-z0-9_.:-]+)\s+"([^"]*)"')


def load(path):
    rows = defaultdict(list)
    order = []
    path = str(path)
    if not os.path.exists(path) and os.path.exists(path + ".gz"):
        path += ".gz"
    text = gzip.open(path, "rt").read() if path.endswith(".gz") else Path(path).read_text()
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) != 9:
            continue
        tid = dict(ATTR.findall(f[8])).get("transcript_id")
        if tid is None:
            continue
        if tid not in rows:
            order.append(tid)
        rows[tid].append(f)
    models = {}
    for tid in order:
        fs = rows[tid]
        ex = sorted((int(f[3]), int(f[4])) for f in fs if f[2] == "exon")
        if not ex:
            continue
        a = dict(ATTR.findall(fs[0][8]))
        try:
            sup = float(a.get("n_reads", "0"))
        except ValueError:
            sup = 0.0
        models[tid] = {"id": tid, "contig": fs[0][0], "strand": fs[0][6], "exons": ex,
                       "introns": [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)],
                       "support": sup, "lines": fs}
    return models


def is_subchain(a, b, fuzzy):
    ai, bi = a["introns"], b["introns"]
    if len(ai) >= len(bi):
        return False
    if not ai:
        s, e = a["exons"][0][0], a["exons"][-1][1]
        return any(x - fuzzy <= s and e <= y + fuzzy for x, y in b["exons"])
    for k in range(len(bi) - len(ai) + 1):
        if all(abs(ai[m][0] - bi[k + m][0]) <= fuzzy and abs(ai[m][1] - bi[k + m][1]) <= fuzzy for m in range(len(ai))):
            return True
    return False


def filter_models(models, ratio=2.0, fuzzy=5):
    groups = defaultdict(list)
    for m in models.values():
        groups[(m["contig"], m["strand"])].append(m)
    keep = {}
    for ms in groups.values():
        for a in ms:
            container = next((b for b in ms if b is not a and is_subchain(a, b, fuzzy)
                              and b["support"] >= ratio * a["support"]), None)
            if container is None:
                keep[a["id"]] = a
    return keep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input_gtf")
    ap.add_argument("output_gtf")
    ap.add_argument("--ratio", type=float, default=2.0, help="container support / fragment support needed to drop")
    ap.add_argument("--fuzzy", type=int, default=5)
    a = ap.parse_args()
    models = load(a.input_gtf)
    keep = filter_models(models, a.ratio, a.fuzzy)
    with open(a.output_gtf, "w") as out:
        out.write(f"##posthoc-subchain-filter source={a.input_gtf} ratio={a.ratio} fuzzy={a.fuzzy}\n")
        for m in keep.values():
            for f in m["lines"]:
                out.write("\t".join(f) + "\n")
    print(f"input_models\t{len(models)}\noutput_models\t{len(keep)}\nremoved\t{len(models) - len(keep)}")


if __name__ == "__main__":
    main()
