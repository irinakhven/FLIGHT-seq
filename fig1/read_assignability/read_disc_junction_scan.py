#!/usr/bin/env python3
"""
read_disc_junction_scan.py
==========================

How many reads carry a junction that DISCRIMINATES between sister isoforms?
Closest in spirit to the original InfRV scripts (frac_disc_bp): instead of asking
how many models a read fits, ask whether the read contains any splice junction
that some, but not all, isoforms of its gene use.

Sister isoforms
  The distinct intron chains of the read's gene (models differing only in their
  ends collapse into one chain: junctions can never separate them). Two views:
  GENCODE (GENCODE v49 transcripts only) and joint (GENCODE + the sample's
  flightcollapse models), from the same cached catalogue as the other scans.

Read -> gene
  The gene whose models contain most of the read's (snapped, known) junctions.

Per spliced read and per view
  gclass        sister chains in the gene: no_gene / 1 / 2 / 3-4 / 5-9 / 10-19 / 20+
  n_disc        read junctions used by some but not all sister chains (global)
  local         1 if a read junction is used by some but not all of the sister
                chains that SPAN it (a local splicing event: exon skipping,
                alt 5'/3' site, annotated retained intron). Global-but-not-local
                junctions only separate the read from sisters that do not reach
                that part of the gene (alt TSS/TES, short fragments). Includes
                junctions whose only alternative is an annotated retained intron.
  altsplice     1 if a read junction has a COMPETING junction among the sister
                chains (a different junction overlapping it: exon skipping,
                alternative 5'/3' splice site, mutually exclusive exons). Stricter
                than local: intron retention alone does not count.
  pairres       fraction of sister-chain PAIRS the read's junctions separate
                (a pair is separated if one chain uses a read junction the other
                does not). 1 = the read tells every sister apart.
  n_consistent  sister chains that contain ALL the read's junctions
  outside       1 if some read junction is not used by any sister chain of the gene
                in this view (e.g. flightcollapse-only junction in the GENCODE view)
plus: novel (any junction absent from the whole catalogue), read_exons, read_len.

Outputs (OUTDIR/<sample>/)
  <sample>.disc_cube.tsv.gz       spliced reads, counts over all stratifiers
  <sample>.disc_accounting.tsv    admitted / spliced / mono, exact pair-resolution sums
  <sample>.disc_per_read.tsv.gz   only if WRITE_PER_READ

CONFIG-driven, no argparse:  python read_disc_junction_scan.py
Summaries: read_disc_junction_summary.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import bisect
import copy
import gzip
import json
import multiprocessing as mp
import os
import time
from collections import Counter, defaultdict
from pathlib import Path

import pysam

import read_ambiguity_scan as ras
import read_chain_ambiguity_scan as rcs


# =============================================================================
# Samples, BAMs, gates, tolerances and catalogues are INHERITED from
# read_ambiguity_scan.CONFIG (cached merged catalogues are reused).
CONFIG = {
    "samples_to_run": None,             # None = all samples of read_ambiguity_scan.CONFIG
    "pilot_contigs": None,              # e.g. ["chr22"]
    "outdir": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/results_disc_v2",
    "workers": 16,
    "write_per_read": False,
    "memo_max": 200_000,                # per-worker cache of (gene, junction set) results
}
# =============================================================================

VIEWS = ("gencode", "joint")
VIEW_COLS = ["gclass", "n_disc", "local", "altsplice", "pairres", "n_consistent", "outside"]
DISC_COLS = ["novel", "read_exons", "read_len"] + [f"{c}_{v}" for v in VIEWS for c in VIEW_COLS]
GCLASS_BINS = ["no_gene", "1", "2", "3-4", "5-9", "10-19", "20+"]
PAIRRES_BINS = ["na", "0", "0-25", "25-50", "50-75", "75-99", "100"]


def merged_config():
    cfg = copy.deepcopy(ras.CONFIG)
    cfg.update(copy.deepcopy(CONFIG))
    return cfg


def gclass_bin(n):
    if n == 0:
        return "no_gene"
    for hi, lab in ((1, "1"), (2, "2"), (4, "3-4"), (9, "5-9"), (19, "10-19")):
        if n <= hi:
            return lab
    return "20+"


def ndisc_bin(n):
    return str(n) if n <= 2 else ("3-4" if n <= 4 else "5+")


def pairres_bin(p):
    if p is None:
        return "na"
    if p <= 0:
        return "0"
    if p >= 1:
        return "100"
    for hi, lab in ((.25, "0-25"), (.5, "25-50"), (.75, "50-75")):
        if p <= hi:
            return lab
    return "75-99"


# ----------------------------------------------------------------------------
# gene structures (per worker, per contig; built lazily per gene)
# ----------------------------------------------------------------------------
class GeneIndex:
    def __init__(self, cat):
        self.cat = cat
        self.by_gene = defaultdict(list)
        for m, g in enumerate(cat["gene"]):
            self.by_gene[g].append(m)
        self.cache = {}

    def get(self, gene, view):
        key = (gene, view)
        gd = self.cache.get(key)
        if gd is None:
            gd = self._build(gene, view)
            self.cache[key] = gd
        return gd

    def _build(self, gene, view):
        cat = self.cat
        chains, spans = {}, []
        for m in self.by_gene.get(gene, ()):
            if view == "gencode" and cat["src"][m] != ras.SRC_GENCODE:
                continue
            ch = cat["introns"][m]
            s, e = cat["es"][m][0], cat["ee"][m][-1]
            i = chains.get(ch)
            if i is None:
                chains[ch] = len(spans)
                spans.append([s, e])
            else:
                spans[i][0] = min(spans[i][0], s)
                spans[i][1] = max(spans[i][1], e)
        contains = defaultdict(set)
        for ch, i in chains.items():
            for j in ch:
                contains[j].add(i)
        juncs = sorted(contains)
        return {"n": len(spans), "spans": spans, "contains": dict(contains), "nspan": {},
                "juncs": juncs, "jstarts": [a for a, _ in juncs], "alt": {}}


def has_competitor(gd, j):
    """Another sister junction overlapping j (shares genomic intron space)."""
    v = gd["alt"].get(j)
    if v is None:
        a, b = j
        juncs = gd["juncs"]
        hi = bisect.bisect_left(gd["jstarts"], b)
        v = any(j2 != j and j2[1] > a for j2 in juncs[:hi])
        gd["alt"][j] = v
    return v


def n_spanning(gd, j):
    v = gd["nspan"].get(j)
    if v is None:
        a, b = j
        v = sum(1 for s, e in gd["spans"] if s < a and e > b)
        gd["nspan"][j] = v
    return v


def evaluate_view(gd, K):
    """K: tuple of the read's known junctions. Returns dict of per-view metrics."""
    n = gd["n"]
    if n == 0:
        return {"gclass": "no_gene", "n_disc": 0, "local": 0, "altsplice": 0, "pairres": None,
                "n_consistent": 0, "outside": 1 if K else 0}
    cont = gd["contains"]
    Kg = [j for j in K if j in cont]
    outside = int(len(Kg) < len(K))
    if n == 1:
        return {"gclass": "1", "n_disc": 0, "local": 0, "altsplice": 0, "pairres": None,
                "n_consistent": 1 if (Kg and not outside) else 0, "outside": outside}
    n_disc = sum(1 for j in Kg if len(cont[j]) < n)
    local = int(any(len(cont[j]) < n_spanning(gd, j) for j in Kg))
    alts = int(any(has_competitor(gd, j) for j in Kg))
    sig = {}
    for bit, j in enumerate(Kg):
        for c in cont[j]:
            sig[c] = sig.get(c, 0) | (1 << bit)
    classes = Counter(sig.values())
    zero = n - len(sig)
    if zero:
        classes[0] += zero
    unresolved = sum(s * (s - 1) // 2 for s in classes.values())
    pr = 1.0 - unresolved / (n * (n - 1) / 2)
    full = (1 << len(Kg)) - 1
    n_cons = classes.get(full, 0) if (Kg and not outside) else 0
    return {"gclass": gclass_bin(n), "n_disc": n_disc, "local": local, "altsplice": alts,
            "pairres": pr,
            "n_consistent": n_cons, "outside": outside}


def read_gene(K, strand, cat):
    iidx = cat[f"iidx{strand}"]
    genes = cat["gene"]
    cnt = Counter()
    for j in K:
        for g in {genes[m] for m, _ in iidx.get(j, ())}:
            cnt[g] += 1
    return cnt.most_common(1)[0][0] if cnt else None


def snap_known(introns, strand, cat, cfg):
    """Snap read junctions (same rule as the other scans); split known / novel."""
    iidx, don, acc = cat[f"iidx{strand}"], cat[f"don{strand}"], cat[f"acc{strand}"]
    jt = cfg["junction_tol"]
    known, novel = [], 0
    for a, b in introns:
        if (a, b) not in iidx:
            a, b = ras._snap(a, don, jt), ras._snap(b, acc, jt)
        if (a, b) in iidx:
            known.append((a, b))
        else:
            novel += 1
    return tuple(known), novel


def classify_read(introns, strand, cat, gidx, cfg, memo):
    K, novel = snap_known(introns, strand, cat, cfg)
    gene = read_gene(K, strand, cat) if K else None
    key = (gene, K)
    res = memo.get(key)
    if res is None:
        res = {}
        for v in VIEWS:
            gd = gidx.get(gene, v) if gene is not None else {"n": 0}
            res[v] = evaluate_view(gd, K) if gene is not None else {
                "gclass": "no_gene", "n_disc": 0, "local": 0, "altsplice": 0, "pairres": None,
                "n_consistent": 0, "outside": 0}
        if len(memo) > cfg["memo_max"]:
            memo.clear()
        memo[key] = res
    return res, novel, gene


# ----------------------------------------------------------------------------
# worker
# ----------------------------------------------------------------------------
_GIDX = {"key": None, "gidx": None}


def scan_chunk(task):
    sample, bam_path, contig, start, end, cat_path, pr_path, cfg = task
    cat = ras._load_cat(cat_path)
    if _GIDX["key"] != cat_path:
        _GIDX["key"], _GIDX["gidx"] = cat_path, GeneIndex(cat)
    gidx = _GIDX["gidx"]
    memo = {}
    cube, acc = Counter(), Counter()
    unstr = cfg["strand_mode"] == "unstranded"
    pr = gzip.open(pr_path, "wt") if pr_path else None

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(contig, start, end):
            if read.reference_start < start or read.reference_start >= end:
                continue
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            acc["primary"] += 1
            if read.mapping_quality < cfg["min_mapq"]:
                acc["gate_mapq"] += 1
                continue
            blocks, introns, nm, ni, nd, cl, cr = ras.read_structure(read, cfg["min_intron_len"])
            if cfg["min_aln_identity"] is not None and read.has_tag("NM"):
                denom = nm + ni + nd
                if denom == 0 or 1.0 - read.get_tag("NM") / denom < cfg["min_aln_identity"]:
                    acc["gate_identity"] += 1
                    continue
            if cfg["min_aln_coverage"] is not None:
                qlen = nm + ni + cl + cr
                if cfg["coverage_excludes_3p_clip"]:
                    qlen -= max(cl, cr) if unstr else (cl if read.is_reverse else cr)
                if qlen <= 0 or (nm + ni) / qlen < cfg["min_aln_coverage"]:
                    acc["gate_coverage"] += 1
                    continue
            acc["admitted"] += 1
            if not introns:
                acc["mono"] += 1
                continue
            acc["spliced"] += 1
            strand = "-" if read.is_reverse else "+"
            res, novel, gene = classify_read(introns, strand, cat, gidx, cfg, memo)
            if unstr and res["joint"]["gclass"] == "no_gene":
                other = "+" if strand == "-" else "-"
                res2, novel2, gene2 = classify_read(introns, other, cat, gidx, cfg, memo)
                if res2["joint"]["gclass"] != "no_gene":
                    res, novel, gene = res2, novel2, gene2
            key = ["1" if novel else "0", ras.exons_bin(len(blocks)),
                   rcs.spliced_len_bin(sum(e - s for s, e in blocks))]
            for v in VIEWS:
                r = res[v]
                key += [r["gclass"], ndisc_bin(r["n_disc"]), str(r["local"]), str(r["altsplice"]),
                        pairres_bin(r["pairres"]), ras.cbin(r["n_consistent"]), str(r["outside"])]
                if r["pairres"] is not None:
                    acc[f"pairres_sum_{v}"] += r["pairres"]
                    acc[f"pairres_n_{v}"] += 1
            cube[tuple(key)] += 1
            if pr is not None:
                pr.write("\t".join([read.query_name, contig, str(blocks[0][0]),
                                    str(blocks[-1][1]), gene or ""] + key) + "\n")
    if pr is not None:
        pr.close()
    return cube, acc


# ----------------------------------------------------------------------------
# driver
# ----------------------------------------------------------------------------
def run_sample(s, cfg, gdir, pool):
    name = s["sample"]
    out = Path(cfg["outdir"]) / name
    out.mkdir(parents=True, exist_ok=True)
    mdir = ras.merged_cache(s, cfg, gdir)
    contigs = cfg["pilot_contigs"] or cfg["contigs"]
    with pysam.AlignmentFile(s["bam"], "rb") as bam:
        lengths = dict(zip(bam.references, bam.lengths))
    if cfg["write_per_read"]:
        (out / "per_read_chunks").mkdir(exist_ok=True)
    tasks = []
    for c in contigs:
        if c not in lengths:
            continue
        for st in range(0, lengths[c], cfg["chunk_bp"]):
            en = min(st + cfg["chunk_bp"], lengths[c])
            prp = (str(out / "per_read_chunks" / f"{c}_{st}.tsv.gz")
                   if cfg["write_per_read"] else None)
            tasks.append((name, s["bam"], c, st, en, str(mdir / f"{c}.pkl"), prp, cfg))
    ras.log(f"{name}: discriminating-junction scan, {len(tasks)} chunks")
    cube, acc = Counter(), Counter()
    t0 = time.time()
    for i, (cb, ac) in enumerate(pool.imap_unordered(scan_chunk, tasks), 1):
        cube.update(cb)
        acc.update(ac)
        if i % 50 == 0 or i == len(tasks):
            ras.log(f"  {name}: {i}/{len(tasks)} chunks, {acc['admitted']:,} admitted, "
                    f"{time.time() - t0:.0f}s")
    with gzip.open(out / f"{name}.disc_cube.tsv.gz", "wt") as fh:
        fh.write("\t".join(DISC_COLS + ["n_reads"]) + "\n")
        for k, v in sorted(cube.items()):
            fh.write("\t".join(k) + f"\t{v}\n")
    with open(out / f"{name}.disc_accounting.tsv", "w") as fh:
        fh.write("key\tcount\n")
        for k in sorted(acc):
            fh.write(f"{k}\t{acc[k]}\n")
    meta = {k: v for k, v in cfg.items() if k != "samples"}
    meta["sample"] = s
    (out / f"{name}.disc_run_config.json").write_text(json.dumps(meta, indent=2, default=str))
    if cfg["write_per_read"]:
        with gzip.open(out / f"{name}.disc_per_read.tsv.gz", "wt") as fh:
            fh.write("\t".join(["read_id", "contig", "start", "end", "gene"] + DISC_COLS) + "\n")
            for t in tasks:
                with gzip.open(t[6], "rt") as f2:
                    fh.write(f2.read())
                os.remove(t[6])
        (out / "per_read_chunks").rmdir()
    adm = max(acc["admitted"], 1)
    i_disc = DISC_COLS.index("n_disc_gencode")
    with_disc = sum(v for k, v in cube.items() if k[i_disc] != "0")
    ras.log(f"{name}: {acc['admitted']:,} admitted; reads with a GENCODE-discriminating "
            f"junction {with_disc / adm:.1%} of admitted; {time.time() - t0:.0f}s")


def main():
    cfg = merged_config()
    samples = [ras.resolve_sample(s, cfg) for s in cfg["samples"]]
    if cfg["samples_to_run"]:
        samples = [s for s in samples if s["sample"] in set(cfg["samples_to_run"])]
    ras.check_inputs(samples, cfg)
    Path(cfg["outdir"]).mkdir(parents=True, exist_ok=True)
    gdir = ras.gencode_cache(cfg)
    with mp.get_context("fork").Pool(cfg["workers"], maxtasksperchild=40) as pool:
        for s in samples:
            run_sample(s, cfg, gdir, pool)
    ras.log("done")


if __name__ == "__main__":
    main()
