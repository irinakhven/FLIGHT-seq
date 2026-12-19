#!/usr/bin/env python3
"""
read_junction_position_scan.py
==============================

Why do longer reads not give more complete-chain matches? This scan looks at
every splice junction of every admitted spliced molecule (same gates as the
chain scans) and records where in the read it sits and what kind of junction it
is, so the "not in catalogue" chains can be taken apart junction by junction.

Per junction occurrence (one read x one junction):
  position      idx5 / idx3: junction number counted from the read's 5' / 3' end
                (transcript orientation); dist5: exonic bp from the read's 5' end;
                flank5 / flank3: aligned exon block lengths on each side
  status        GENCODE: known | novel_pair (both sites annotated, new pairing) |
                novel_one_site | novel_no_site; hybrid (GENCODE + pooled
                flightcollapse): known | novel. Sites snapped within junction_tol to
                the sites of the catalogue being scored (as in the chain scans).
  dist_site     novel sites only: bp to the nearest annotated GENCODE site
  sr            junction present in the short-read junction set the alignments were
                guided with (retinal_allweeks.shared_junctions BED12)
  motif         genomic dinucleotides of the raw read junction: GT-AG | GC-AG | AT-AC | other
  intron        intron length bin
  local_err     mismatches + indel events within +/- err_window bp of the junction on
                the read's exonic flanks (MD tag + CIGAR)
  read_len3, ident  read length (3 bins) and read identity (1 - NM/(M+I+D))

Per read: number of junctions, novel junctions (GENCODE, hybrid, GENCODE-novel
without short-read support), whether the read's 5'-most / either terminal junction
is novel.

Outputs (OUTDIR/<sample>/)
  <sample>.jpos_junction_cube.tsv.gz   junction occurrences over all stratifiers
  <sample>.jpos_read_cube.tsv.gz       spliced reads over all stratifiers
  <sample>.jpos_accounting.tsv

Catalogue = the cached GENCODE + pooled flightcollapse catalogue of
read_catalogue_compare_scan.py (built there; reused here). Samples, BAMs, gates,
tolerances from read_ambiguity_scan.CONFIG.
CONFIG-driven, no argparse:  python read_junction_position_scan.py
Summary + figure: read_junction_position_summary.py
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
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

import pysam

import read_ambiguity_scan as ras
import read_catalogue_compare_scan as rcc


# =============================================================================
CONFIG = {
    "sr_junction_bed": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/junctions/"
                       "retinal_allweeks.shared_junctions.GRCh38_ucsc.bed12",
    "genome_fasta": f"{_FLIGHTSEQ_DATA}/references/GRCh38.primary_assembly.genome.fa",
    "err_window": 20,                   # bp on each exonic flank for local errors
    "samples_to_run": None,             # None = every library of read_ambiguity_scan.CONFIG
    "pilot_contigs": None,              # e.g. ["chr22"]
    "outdir": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/results_jpos_v2",
    "workers": 16,
    "write_per_read": False,            # debug/test: one row per read and per junction
}
# =============================================================================

JUNC_COLS = ["read_len3", "ident", "idx5", "idx3", "dist5", "flank5", "flank3",
             "st_gencode", "st_hybrid", "sr", "motif", "intron", "dist_site", "local_err"]
READ_COLS = ["read_len", "ident", "n_junc", "nov_gencode", "nov_hybrid", "nov_gencode_nosr",
             "nov_5p_most", "nov_terminal"]
MASK_G, MASK_H = rcc.VIEWS["gencode"], rcc.VIEWS["hybrid"]
_MD_RE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")
_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
SR = {}                                  # contig -> set((strand, a, b)); filled before fork


def merged_config():
    cfg = copy.deepcopy(ras.CONFIG)
    cfg.update(copy.deepcopy(rcc.CONFIG))
    cfg.update(copy.deepcopy(CONFIG))
    return cfg


# ----------------------------------------------------------------------------
# bins
# ----------------------------------------------------------------------------
def b_idx(i):
    return str(i) if i <= 3 else ("4-5" if i <= 5 else ("6-10" if i <= 10 else "11+"))


def b_dist5(d):
    for hi, lab in ((100, "<100"), (300, "100-300"), (1000, "300-1k"), (2000, "1-2k")):
        if d < hi:
            return lab
    return "2k+"


def b_flank(n):
    return "<=30" if n <= 30 else ("31-100" if n <= 100 else ">100")


def b_len3(n):
    return "<1.5k" if n < 1500 else ("1.5-2.5k" if n < 2500 else "2.5k+")


def b_ident(x):
    for lo, lab in ((.995, ">=99.5"), (.99, "99-99.5"), (.98, "98-99"), (.97, "97-98")):
        if x >= lo:
            return lab
    return "<97"


def b_intron(n):
    return "<80" if n < 80 else ("80-500" if n < 500 else ("500-5k" if n < 5000 else "5k+"))


def b_site(d):
    if d is None:
        return "na"
    for hi, lab in ((10, "6-10"), (30, "11-30"), (100, "31-100")):
        if d <= hi:
            return lab
    return ">100"


def b_err(n):
    return "0" if n == 0 else ("1" if n == 1 else ("2-3" if n <= 3 else "4+"))


def b_n(n, top):
    return str(n) if n < top else f"{top}+"


def b_njunc(n):
    if n <= 2:
        return str(n)
    for hi, lab in ((5, "3-5"), (10, "6-10"), (15, "11-15")):
        if n <= hi:
            return lab
    return "16+"


# ----------------------------------------------------------------------------
# inputs
# ----------------------------------------------------------------------------
def load_sr_bed(path, contigs):
    """BED12 junctions (1-bp anchor blocks) -> {contig: {(strand, a, b)}}, 0-based introns."""
    out = defaultdict(set)
    contigs = set(contigs)
    with open(path) as fh:
        for line in fh:
            if line.startswith(("track", "#")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12 or f[0] not in contigs:
                continue
            s = int(f[1])
            sizes = [int(x) for x in f[10].rstrip(",").split(",")]
            starts = [int(x) for x in f[11].rstrip(",").split(",")]
            if len(sizes) < 2:
                continue
            a, b = s + sizes[0], s + starts[1]
            for st in ((f[5],) if f[5] in "+-" else ("+", "-")):
                out[f[0]].add((st, a, b))
    return dict(out)


def error_positions(read, nm_unused=None):
    """Sorted reference positions of mismatches (MD) and indel events (CIGAR I/D)."""
    pos = read.reference_start
    msegs, errs = [], []
    for op, ln in read.cigartuples:
        if op in (0, 7, 8):
            msegs.append((pos, ln))
            pos += ln
        elif op == 2:
            errs.append(pos)
            pos += ln
        elif op == 3:
            pos += ln
        elif op == 1:
            errs.append(pos)
    if read.has_tag("MD"):
        md = read.get_tag("MD")
        si, off = 0, 0                    # segment index, offset inside it
        for num, dele, mm in _MD_RE.findall(md):
            if num:
                n = int(num)
                while n and si < len(msegs):
                    take = min(n, msegs[si][1] - off)
                    off += take
                    n -= take
                    if off == msegs[si][1]:
                        si, off = si + 1, 0
            elif mm:
                if si < len(msegs):
                    errs.append(msegs[si][0] + off)
                    off += 1
                    if off == msegs[si][1]:
                        si, off = si + 1, 0
            # deletions (^XYZ) consume no M positions; already counted from CIGAR
    errs.sort()
    return errs


def count_in(errs, lo, hi):
    return bisect.bisect_left(errs, hi) - bisect.bisect_left(errs, lo)


def motif_of(fa, contig, strand, a, b, cache):
    k = (strand, a, b)
    m = cache.get(k)
    if m is None:
        try:
            d = fa.fetch(contig, a, a + 2).upper()
            ac = fa.fetch(contig, b - 2, b).upper()
        except (KeyError, ValueError):
            d, ac = "NN", "NN"
        if strand == "-":
            d, ac = ac.translate(_RC)[::-1], d.translate(_RC)[::-1]
        mot = f"{d}-{ac}"
        m = mot if mot in ("GT-AG", "GC-AG", "AT-AC") else "other"
        cache[k] = m
    return m


def nearest(sites, x):
    i = bisect.bisect_left(sites, x)
    best = None
    for j in (i - 1, i):
        if 0 <= j < len(sites):
            d = abs(sites[j] - x)
            best = d if best is None or d < best else best
    return best


def junction_status(a, b, st, cat, jt):
    """GENCODE status (4 classes) + snapped GENCODE coords + nearest-site distance,
    and hybrid known/novel."""
    jsrc = cat[f"jsrc{st}"]
    out = {}
    for name, mask in (("g", MASK_G), ("h", MASK_H)):
        don, acc = cat[f"don{st}"][mask], cat[f"acc{st}"][mask]
        if jsrc.get((a, b), 0) & mask:
            out[name] = ("known", a, b, None)
            continue
        a2, b2 = ras._snap(a, don, jt), ras._snap(b, acc, jt)
        if jsrc.get((a2, b2), 0) & mask:
            out[name] = ("known", a2, b2, None)
            continue
        dk = (a2 in set_cache(don, cat, st, mask, "d"))
        ak = (b2 in set_cache(acc, cat, st, mask, "a"))
        cls = "novel_pair" if dk and ak else ("novel_one_site" if dk or ak else "novel_no_site")
        dists = []
        if not dk:
            dists.append(nearest(don, a))
        if not ak:
            dists.append(nearest(acc, b))
        dists = [x for x in dists if x is not None]
        out[name] = (cls, a2, b2, max(dists) if dists else None)
    return out


_SETS = {}


def set_cache(lst, cat, st, mask, kind):
    k = (id(cat), st, mask, kind)
    s = _SETS.get(k)
    if s is None:
        if len(_SETS) > 16:
            _SETS.clear()
        s = _SETS[k] = set(lst)
    return s


# ----------------------------------------------------------------------------
# worker
# ----------------------------------------------------------------------------
def scan_chunk(task):
    sample, bam_path, contig, start, end, cat_path, cfg = task
    cat = rcc.load_cat(cat_path)
    sr = SR.get(contig, set())
    fa = pysam.FastaFile(cfg["genome_fasta"])
    jt, W = cfg["junction_tol"], cfg["err_window"]
    unstr = cfg["strand_mode"] == "unstranded"
    jcube, rcube, acc = Counter(), Counter(), Counter()
    per_read = [] if cfg["write_per_read"] else None
    mcache, scache = {}, {}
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
            ident = None
            if read.has_tag("NM"):
                denom = nm + ni + nd
                ident = 1.0 - read.get_tag("NM") / denom if denom else 0.0
            if cfg["min_aln_identity"] is not None and ident is not None \
                    and ident < cfg["min_aln_identity"]:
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
            st = "-" if read.is_reverse else "+"
            if unstr:
                st = "+"       # positions then refer to the genomic orientation
            k = len(introns)
            acc["junctions"] += k
            aln_len = sum(e - s for s, e in blocks)
            rl3, idb = b_len3(nm + ni + cl + cr), b_ident(ident if ident is not None else 1.0)
            errs = error_positions(read)
            # exonic bp upstream (5') of each junction in transcript orientation
            cum = [0]
            for s_, e_ in blocks:
                cum.append(cum[-1] + e_ - s_)
            nov_g = nov_h = nov_g_nosr = 0
            nov5 = novt = False
            for i, (a, b) in enumerate(introns):
                if st == "+":
                    i5, i3, d5 = i + 1, k - i, cum[i + 1]
                    f5, f3 = blocks[i][1] - blocks[i][0], blocks[i + 1][1] - blocks[i + 1][0]
                else:
                    i5, i3, d5 = k - i, i + 1, aln_len - cum[i + 1]
                    f5, f3 = blocks[i + 1][1] - blocks[i + 1][0], blocks[i][1] - blocks[i][0]
                key_s = (st, a, b)
                stat = scache.get(key_s)
                if stat is None:
                    stat = scache[key_s] = junction_status(a, b, st, cat, jt)
                g_cls, ga, gb, dsite = stat["g"]
                h_cls = stat["h"][0]
                is_sr = (st, a, b) in sr or (st, ga, gb) in sr
                le = count_in(errs, a - W, a) + count_in(errs, b, b + W)
                mot = motif_of(fa, contig, st, a, b, mcache)
                jkey = (rl3, idb, b_idx(i5), b_idx(i3), b_dist5(d5), b_flank(f5), b_flank(f3),
                        g_cls, "known" if h_cls == "known" else "novel", "yes" if is_sr else "no",
                        mot, b_intron(b - a), b_site(dsite) if g_cls != "known" else "na",
                        b_err(le))
                jcube[jkey] += 1
                if per_read is not None:
                    per_read.append((read.query_name, f"j{i5}") + jkey)
                if g_cls != "known":
                    nov_g += 1
                    if not is_sr:
                        nov_g_nosr += 1
                    if i5 == 1:
                        nov5 = True
                    if i5 == 1 or i3 == 1:
                        novt = True
                if h_cls != "known":
                    nov_h += 1
            rkey = (rcc.rcs.spliced_len_bin(aln_len), idb, b_njunc(k), b_n(nov_g, 3),
                    b_n(nov_h, 3), b_n(nov_g_nosr, 2), str(int(nov5)), str(int(novt)))
            rcube[rkey] += 1
            if per_read is not None:
                per_read.append((read.query_name, "read") + rkey)
            if len(mcache) > 500_000:
                mcache.clear()
            if len(scache) > 500_000:
                scache.clear()
    fa.close()
    return jcube, rcube, acc, per_read


# ----------------------------------------------------------------------------
# driver
# ----------------------------------------------------------------------------
def run_sample(s, cfg, cdir, pool):
    name = s["sample"]
    out = Path(cfg["outdir"]) / name
    out.mkdir(parents=True, exist_ok=True)
    contigs = cfg["pilot_contigs"] or cfg["contigs"]
    with pysam.AlignmentFile(s["bam"], "rb") as bam:
        lengths = dict(zip(bam.references, bam.lengths))
    tasks = [(name, s["bam"], c, st, min(st + cfg["chunk_bp"], lengths[c]),
              str(cdir / f"{c}.pkl"), cfg)
             for c in contigs if c in lengths
             for st in range(0, lengths[c], cfg["chunk_bp"])]
    ras.log(f"{name}: junction position scan, {len(tasks)} chunks")
    jcube, rcube, acc = Counter(), Counter(), Counter()
    pr_rows = []
    t0 = time.time()
    for i, (jc, rc, ac, pr) in enumerate(pool.imap_unordered(scan_chunk, tasks), 1):
        if pr:
            pr_rows.extend(pr)
        jcube.update(jc)
        rcube.update(rc)
        acc.update(ac)
        if i % 50 == 0 or i == len(tasks):
            ras.log(f"  {name}: {i}/{len(tasks)} chunks, {acc['spliced']:,} spliced, "
                    f"{time.time() - t0:.0f}s")
    for fname, cols, cube in (("jpos_junction_cube", JUNC_COLS, jcube),
                              ("jpos_read_cube", READ_COLS, rcube)):
        with gzip.open(out / f"{name}.{fname}.tsv.gz", "wt") as fh:
            fh.write("\t".join(cols + ["n"]) + "\n")
            for k, v in sorted(cube.items()):
                fh.write("\t".join(k) + f"\t{v}\n")
    if cfg["write_per_read"]:
        with gzip.open(out / f"{name}.jpos_per_read.tsv.gz", "wt") as fh:
            for r in sorted(pr_rows):
                fh.write("\t".join(r) + "\n")
    with open(out / f"{name}.jpos_accounting.tsv", "w") as fh:
        fh.write("key\tcount\n")
        for k in sorted(acc):
            fh.write(f"{k}\t{acc[k]}\n")
    J = max(acc["junctions"], 1)
    i_g = JUNC_COLS.index("st_gencode")
    ng = sum(v for k, v in jcube.items() if k[i_g] != "known")
    ras.log(f"{name}: {acc['spliced']:,} spliced, {J / max(acc['spliced'], 1):.2f} junctions/read, "
            f"GENCODE-novel junctions {ng / J:.2%}; {time.time() - t0:.0f}s")


def main():
    cfg = merged_config()
    samples = [ras.resolve_sample(s, cfg) for s in cfg["samples"]]
    if cfg["samples_to_run"]:
        samples = [s for s in samples if s["sample"] in set(cfg["samples_to_run"])]
    ras.check_inputs(samples, cfg)
    Path(cfg["outdir"]).mkdir(parents=True, exist_ok=True)
    gdir = ras.gencode_cache(cfg)
    cdir = rcc.catalogue_cache(cfg, gdir)
    SR.clear()
    SR.update(load_sr_bed(cfg["sr_junction_bed"], cfg["contigs"]))
    ras.log(f"short-read junctions: {sum(len(v) for v in SR.values()):,}")
    with mp.get_context("fork").Pool(cfg["workers"], maxtasksperchild=40) as pool:
        for s in samples:
            run_sample(s, cfg, cdir, pool)
    ras.log("done")


if __name__ == "__main__":
    main()
