#!/usr/bin/env python3
"""
read_chain_ambiguity_scan.py
============================

Splice-chain-only version of read_ambiguity_scan.py. Read ends play no role for
spliced reads: the only thing compared is the read's intron chain against each
model's intron chain. Mono-exonic reads have no chain, so they are handled in a
separate, explicitly end-dependent analysis (containment in model exons).

Reuses the catalogue cache of read_ambiguity_scan.py (same GENCODE v49 +
flightcollapse merge, same read gates) so the two analyses see identical models
and identical admitted reads. Nothing is re-parsed if that scan has run.

Spliced reads (>= 1 intron)
---------------------------
Splice sites snapped to catalogue sites within JUNCTION_TOL (strict flag kept).
For both catalogues (GENCODE-only, joint) three counts:
  n_exact       models whose intron chain is IDENTICAL to the read's chain
  n_sub         models whose chain CONTAINS the read's chain as a contiguous
                block (read = possibly truncated copy). Pure chain test: no
                exon-boundary or end checks at all.
  n_subchains   distinct intron chains among the n_sub models (models that
                differ only in ends collapse to one)
plus junction status: novel (>=1 junction absent from the catalogue) vs known.
n_exact = 0 with n_sub > 0 is a truncated (ISM-like) read; n_sub = 0 with all
junctions known is a novel combination.

Read length and distance to the discriminating region (GENCODE)
  read_len      aligned transcript length (sum of aligned exon blocks)
  disc5         for reads contained in >= 2 GENCODE transcripts: how many exonic
                bp the read would have to extend at its 5' end to reach the first
                position where those transcripts stop agreeing (a different
                upstream splice site, a TSS vs a continuing exon). This is the
                "we never reach the discriminating region" distance.
                "0" = the read already reaches it (only its 5' end position, not
                its chain, could separate the candidates); "3p_only" = the
                candidates are identical upstream of the read, so they differ only
                downstream of its 3' end (or not at all).

Mono-exonic reads (separate analysis)
-------------------------------------
A model is compatible if one of its exons contains the read (EXON_TOL at an
internal exon boundary, TERMINAL_OVERHANG past the model's TSS/TES, read overlaps
the exon by >= MONO_MIN_OVERLAP_FRAC). Recorded, for GENCODE-only and joint:
  n_models      compatible models
  n_exons       distinct containing exon intervals (models sharing the exon collapse)
  n_3p          compatible models whose 3' end is within END_TOL_3P of the read's
flags for WHERE the read sits: in a mono-exonic model / in a 3'-terminal exon of
a spliced model / in another exon; and for unmatched reads intronic (inside a
model span) vs intergenic.

Outputs (OUTDIR/<sample>/)
  <sample>.chain_cube.tsv.gz    spliced reads, counts over all stratifiers
  <sample>.mono_cube.tsv.gz     mono-exonic reads, counts over all stratifiers
  <sample>.chain_accounting.tsv
  <sample>.chain_per_read.tsv.gz / .mono_per_read.tsv.gz  if WRITE_PER_READ

CONFIG-driven, no argparse:  python read_chain_ambiguity_scan.py
Summaries: read_chain_ambiguity_summary.py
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
from collections import Counter
from pathlib import Path

import pysam

import read_ambiguity_scan as ras


# =============================================================================
# Catalogue, samples, BAMs, gates and tolerances are INHERITED from
# read_ambiguity_scan.CONFIG so the cached merged catalogues are reused as-is.
# Only the keys below are specific to this analysis.
CONFIG = {
    "samples_to_run": None,             # None = all samples of read_ambiguity_scan.CONFIG
                                        # (all 11: FLIGHT needs a rerun for read_len/disc5)
    "pilot_contigs": None,              # e.g. ["chr22"]
    "outdir": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/results_chain_v2",
    "workers": 16,
    "write_per_read": False,
}
# =============================================================================

SPLICED_COLS = ["strict", "junctions", "n_exact_gencode", "n_exact_joint",
                "n_sub_gencode", "n_sub_joint", "n_subchains_gencode", "n_subchains_joint",
                "exact_source", "read_exons", "gene_models", "read_len", "disc5"]
MONO_COLS = ["location", "in_mono_model", "in_3p_exon", "in_other_exon",
             "n_models_gencode", "n_models_joint", "n_exons_gencode", "n_exons_joint",
             "n_3p_gencode", "n_3p_joint", "n_mono_models_joint", "n_genes", "read_len"]


def merged_config():
    cfg = copy.deepcopy(ras.CONFIG)
    cfg.update(copy.deepcopy(CONFIG))
    return cfg


def len_bin(n):
    for hi, lab in ((250, "<250"), (500, "250-500"), (1000, "500-1k"), (2000, "1-2k")):
        if n < hi:
            return lab
    return "2k+"


SPLICED_LEN_BINS = ["<500", "500-1k", "1-1.5k", "1.5-2k", "2-3k", "3k+"]
DISC5_BINS = ["0", "1-100", "100-250", "250-500", "500-1k", "1-2k", "2k+", "3p_only", "na"]


def spliced_len_bin(n):
    for hi, lab in ((500, "<500"), (1000, "500-1k"), (1500, "1-1.5k"), (2000, "1.5-2k"),
                    (3000, "2-3k")):
        if n < hi:
            return lab
    return "3k+"


def disc5_bin(d):
    if d is None:
        return "3p_only"
    if d <= 0:
        return "0"
    for hi, lab in ((100, "1-100"), (250, "100-250"), (500, "250-500"), (1000, "500-1k"),
                    (2000, "1-2k")):
        if d <= hi:
            return lab
    return "2k+"


def _upstream_path(m, p, k, strand, S, E, cat):
    """Model m's transcript upstream of the read's 5' end, as (hi, lo) intervals in
    a coordinate system where walking 5'-ward DEcreases the coordinate."""
    ES, EE = cat["es"][m], cat["ee"][m]
    n = len(ES)
    if strand == "+":
        path = [(S, min(S, ES[p]))]
        path += [(EE[q], ES[q]) for q in range(p - 1, -1, -1)]
    else:
        j = p + k
        path = [(-E, min(-E, -EE[j]))]
        path += [(-ES[q], -EE[q]) for q in range(j + 1, n)]
    return path


def disc5_distance(models_pos, S, E, k, cat):
    """models_pos: [(m, p, strand)] for >= 2 models. Exonic bp from the read's 5' end
    to the first position where the models' upstream structure differs; None if
    identical all the way to their TSS."""
    paths = [_upstream_path(m, p, k, st, S, E, cat) for m, p, st in models_pos]
    acc, i = 0, 0
    while True:
        cur = [pt[i] if i < len(pt) else None for pt in paths]
        if all(c is None for c in cur):
            return None
        if any(c is None for c in cur):
            return acc
        his = {c[0] for c in cur}
        if len(his) > 1:
            return acc
        hi = cur[0][0]
        los = [c[1] for c in cur]
        if len(set(los)) > 1:
            return acc + (hi - max(los))
        acc += hi - los[0]
        i += 1


# ----------------------------------------------------------------------------
# span index for intronic vs intergenic (per contig, per strand)
# ----------------------------------------------------------------------------
_SPAN_CACHE = {"key": None, "idx": None}


def _span_index(cat, key):
    if _SPAN_CACHE["key"] != key:
        idx = {}
        for strand in "+-":
            spans = sorted((cat["es"][m][0], cat["ee"][m][-1])
                           for m in range(len(cat["ids"])) if cat["strand"][m] == strand)
            starts = [s for s, _ in spans]
            pmax, cur = [], -1
            for _, e in spans:
                cur = max(cur, e)
                pmax.append(cur)
            idx[strand] = (starts, pmax)
        _SPAN_CACHE["key"], _SPAN_CACHE["idx"] = key, idx
    return _SPAN_CACHE["idx"]


def _overlaps_span(spidx, strand, S, E):
    starts, pmax = spidx[strand]
    i = bisect.bisect_left(starts, E)
    return i > 0 and pmax[i - 1] > S


# ----------------------------------------------------------------------------
# classification (pure; unit-tested)
# ----------------------------------------------------------------------------
def classify_chain(introns, strands, cat, cfg):
    """Spliced read. Returns exact / sub sets (model indices), n_snapped, known_all."""
    jt = cfg["junction_tol"]
    in_all = cat["introns"]
    exact, sub, sub_pos = set(), set(), {}
    n_snapped_best, known_any = None, False
    k = len(introns)
    for strand in strands:
        iidx = cat[f"iidx{strand}"]
        don, acc = cat[f"don{strand}"], cat[f"acc{strand}"]
        R, n_snap, known = [], 0, True
        for a, b in introns:
            if (a, b) not in iidx:
                a2, b2 = ras._snap(a, don, jt), ras._snap(b, acc, jt)
                n_snap += (a2 != a) + (b2 != b)
                a, b = a2, b2
                if (a, b) not in iidx:
                    known = False
            R.append((a, b))
        if n_snapped_best is None or n_snap < n_snapped_best:
            n_snapped_best = n_snap
        known_any |= known
        if not known:
            continue
        R = tuple(R)
        for m, p in iidx[R[0]]:
            IM = in_all[m]
            if p + k <= len(IM) and IM[p:p + k] == R:
                sub.add(m)
                sub_pos.setdefault(m, (p, strand))
                if p == 0 and k == len(IM):
                    exact.add(m)
    return {"exact": exact, "sub": sub, "sub_pos": sub_pos, "n_snapped": n_snapped_best or 0,
            "known": known_any}


def classify_mono(S, E, strands, cat, cfg):
    """Mono-exonic read. Returns compatible (model, exon) pairs and 3'-matching models."""
    xt, to, t3 = cfg["exon_tol"], cfg["terminal_overhang"], cfg["end_tol_3p"]
    es_all, ee_all = cat["es"], cat["ee"]
    hits, three = [], set()     # hits: (m, j, strand)
    rl = max(E - S, 1)
    for strand in strands:
        bins = cat[f"bins{strand}"]
        seen = set()
        for bn in range(S >> 14, ((E - 1) >> 14) + 1):
            for m, j in bins.get(bn, ()):
                if (m, j) in seen:
                    continue
                seen.add((m, j))
                ES, EE = es_all[m], ee_all[m]
                n = len(ES)
                ltol = to if j == 0 else xt
                rtol = to if j == n - 1 else xt
                if S < ES[j] - ltol or E > EE[j] + rtol:
                    continue
                if min(E, EE[j]) - max(S, ES[j]) < cfg["mono_min_overlap_frac"] * rl:
                    continue
                hits.append((m, j, strand))
                if strand == "+":
                    if j == n - 1 and abs(E - EE[-1]) <= t3:
                        three.add(m)
                elif j == 0 and abs(S - ES[0]) <= t3:
                    three.add(m)
    return hits, three


# ----------------------------------------------------------------------------
# worker
# ----------------------------------------------------------------------------
def scan_chunk(task):
    sample, bam_path, contig, start, end, cat_path, pr_paths, cfg = task
    cat = ras._load_cat(cat_path)
    spidx = _span_index(cat, cat_path)
    src, genes, nmod, in_all = cat["src"], cat["gene"], cat["gene_nmodels"], cat["introns"]
    es_all, ee_all = cat["es"], cat["ee"]
    GC = ras.SRC_GENCODE
    ccube, mcube, acc = Counter(), Counter(), Counter()
    unstr = cfg["strand_mode"] == "unstranded"
    prs = prm = None
    if pr_paths:
        prs, prm = gzip.open(pr_paths[0], "wt"), gzip.open(pr_paths[1], "wt")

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
            # read length of every admitted molecule (query incl. soft clips; aligned exonic bp)
            q_full = nm + ni + cl + cr
            acc["len_sum_query"] += q_full
            acc["len_sum_aligned"] += sum(e - s for s, e in blocks)
            acc[f"qlen_bin100_{min(q_full // 100, 150)}"] += 1
            strands = ("+", "-") if unstr else (("-",) if read.is_reverse else ("+",))
            S, E = blocks[0][0], blocks[-1][1]

            if introns:
                acc["spliced"] += 1
                r = classify_chain(introns, strands, cat, cfg)
                ex, sb = r["exact"], r["sub"]
                ex_gc = sum(1 for m in ex if src[m] == GC)
                sb_gc_set = [m for m in sb if src[m] == GC]
                n_ex_fc = len(ex) - ex_gc
                ex_src = ("both" if ex_gc and n_ex_fc else "gencode" if ex_gc
                          else "fc" if n_ex_fc else "none")
                gcount = Counter(genes[m] for m in sb)
                gene = gcount.most_common(1)[0][0] if gcount else ""
                key = ("strict" if r["n_snapped"] == 0 else "snapped",
                       "known" if r["known"] else "novel",
                       ras.cbin(ex_gc), ras.cbin(len(ex)),
                       ras.cbin(len(sb_gc_set)), ras.cbin(len(sb)),
                       ras.cbin(len({in_all[m] for m in sb_gc_set})),
                       ras.cbin(len({in_all[m] for m in sb})),
                       ex_src, ras.exons_bin(len(blocks)),
                       ras.models_bin(nmod.get(gene, 0)) if gene else "none",
                       spliced_len_bin(sum(e - s for s, e in blocks)),
                       disc5_bin(disc5_distance(
                           [(m,) + r["sub_pos"][m] for m in sb_gc_set],
                           S, E, len(introns), cat)) if len(sb_gc_set) >= 2 else "na")
                ccube[key] += 1
                if prs is not None:
                    prs.write("\t".join(map(str, (
                        read.query_name, contig, S, E, len(blocks)) + key)) + "\n")
            else:
                acc["mono"] += 1
                hits, three = classify_mono(S, E, strands, cat, cfg)
                mods = {m for m, _, _ in hits}
                mods_gc = {m for m in mods if src[m] == GC}
                ex_iv = {(es_all[m][j], ee_all[m][j], st) for m, j, st in hits}
                ex_iv_gc = {(es_all[m][j], ee_all[m][j], st) for m, j, st in hits if src[m] == GC}
                in_mono = in3 = inoth = 0
                for m, j, st in hits:
                    n = len(es_all[m])
                    if n == 1:
                        in_mono = 1
                    elif (st == "+" and j == n - 1) or (st == "-" and j == 0):
                        in3 = 1
                    else:
                        inoth = 1
                if hits:
                    loc = "in_exon"
                elif any(_overlaps_span(spidx, st, S, E) for st in strands):
                    loc = "intronic"
                else:
                    loc = "intergenic"
                key = (loc, str(in_mono), str(in3), str(inoth),
                       ras.cbin(len(mods_gc)), ras.cbin(len(mods)),
                       ras.cbin(len(ex_iv_gc)), ras.cbin(len(ex_iv)),
                       ras.cbin(sum(1 for m in three if src[m] == GC)), ras.cbin(len(three)),
                       ras.cbin(sum(1 for m in mods if len(es_all[m]) == 1)),
                       ras.cbin(len({genes[m] for m in mods})) if mods else "0",
                       len_bin(E - S))
                mcube[key] += 1
                if prm is not None:
                    prm.write("\t".join(map(str, (read.query_name, contig, S, E) + key)) + "\n")
    if prs is not None:
        prs.close()
        prm.close()
    return ccube, mcube, acc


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
    tasks = []
    if cfg["write_per_read"]:
        (out / "per_read_chunks").mkdir(exist_ok=True)
    for c in contigs:
        if c not in lengths:
            continue
        for st in range(0, lengths[c], cfg["chunk_bp"]):
            en = min(st + cfg["chunk_bp"], lengths[c])
            prp = ((str(out / "per_read_chunks" / f"s_{c}_{st}.tsv.gz"),
                    str(out / "per_read_chunks" / f"m_{c}_{st}.tsv.gz"))
                   if cfg["write_per_read"] else None)
            tasks.append((name, s["bam"], c, st, en, str(mdir / f"{c}.pkl"), prp, cfg))
    ras.log(f"{name}: chain scan, {len(tasks)} chunks, {cfg['workers']} workers")
    ccube, mcube, acc = Counter(), Counter(), Counter()
    t0 = time.time()
    for i, (cc, mc, ac) in enumerate(pool.imap_unordered(scan_chunk, tasks), 1):
        ccube.update(cc)
        mcube.update(mc)
        acc.update(ac)
        if i % 50 == 0 or i == len(tasks):
            ras.log(f"  {name}: {i}/{len(tasks)} chunks, {acc['admitted']:,} admitted, "
                    f"{time.time() - t0:.0f}s")

    for fname, cols, cube in (("chain_cube", SPLICED_COLS, ccube),
                              ("mono_cube", MONO_COLS, mcube)):
        with gzip.open(out / f"{name}.{fname}.tsv.gz", "wt") as fh:
            fh.write("\t".join(cols + ["n_reads"]) + "\n")
            for k, v in sorted(cube.items()):
                fh.write("\t".join(k) + f"\t{v}\n")
    with open(out / f"{name}.chain_accounting.tsv", "w") as fh:
        fh.write("key\tcount\n")
        for k in sorted(acc):
            fh.write(f"{k}\t{acc[k]}\n")
    meta = {k: v for k, v in cfg.items() if k != "samples"}
    meta["sample"] = s
    (out / f"{name}.chain_run_config.json").write_text(json.dumps(meta, indent=2, default=str))

    if cfg["write_per_read"]:
        for kind, cols, idx in (("chain", ["read_id", "contig", "start", "end", "n_blocks"]
                                 + SPLICED_COLS, 0),
                                ("mono", ["read_id", "contig", "start", "end"] + MONO_COLS, 1)):
            with gzip.open(out / f"{name}.{kind}_per_read.tsv.gz", "wt") as fh:
                fh.write("\t".join(cols) + "\n")
                for t in tasks:
                    with gzip.open(t[6][idx], "rt") as f2:
                        fh.write(f2.read())
                    os.remove(t[6][idx])
        (out / "per_read_chunks").rmdir()

    sp = max(acc["spliced"], 1)
    u_gc = sum(v for k, v in ccube.items() if k[2] == "1")
    u_j = sum(v for k, v in ccube.items() if k[3] == "1")
    ras.log(f"{name}: admitted {acc['admitted']:,} (spliced {acc['spliced']:,}, mono "
            f"{acc['mono']:,}); exact chain -> 1 model: GENCODE {u_gc / sp:.1%}, "
            f"joint {u_j / sp:.1%} of spliced; {time.time() - t0:.0f}s")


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
