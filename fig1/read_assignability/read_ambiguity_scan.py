#!/usr/bin/env python3
"""
read_ambiguity_scan.py
======================

How much of a long-read library can be assigned UNAMBIGUOUSLY to one transcript
model of a joint catalogue (GENCODE + the sample's flightcollapse models)?

This is the structural counterpart of the InfRV analysis. Instead of bootstrapping
an EM, every aligned molecule is tested against every model it could have come
from, and the size of that compatible set is recorded. Nothing is quantified;
the output is the distribution of ambiguity itself.

Catalogue
---------
One merged catalogue per sample, built per contig:
  * GENCODE (default v49), all transcript types unless filtered in CONFIG.
  * the sample's flightcollapse models, minus those REDUNDANT with a GENCODE
    transcript: identical intron chain AND both ends within MERGE_END_TOL
    (same rule as the earlier joint-catalogue work; alt-end / NIC / NNC models
    are kept, so their extra ambiguity is visible, not hidden).
Because GENCODE is a strict subset of the joint catalogue, the GENCODE-only view
is read off the same pass (compatible set restricted to GENCODE models).

Per-read compatibility levels (nested, strictest last)
------------------------------------------------------
Read intron chain R (splice sites snapped to catalogue sites within JUNCTION_TOL,
the number of snapped sites is recorded so the strict view is recoverable).

  L1  "compatible"   R is a contiguous sub-chain of the model's chain, and the
                     read does not run into a model intron (EXON_TOL at internal
                     exon boundaries; TERMINAL_OVERHANG past the model's own
                     TSS/TES). Truncation-tolerant: a 5'-truncated read is
                     compatible with every model that contains its chain.
                     Mono-exonic reads: contained in one model exon.
  L1_3p              L1 + the read's 3' end is within END_TOL_3P of the model's
                     3' end (read covers the model's terminal exon). This is the
                     natural level for an oligo-dT, 3'-anchored protocol.
  FSM                identical intron chain (spliced reads), or a mono-exonic
                     model (mono reads). Ends free.
  FSM_ends           FSM + 5' end within END_TOL_5P and 3' end within END_TOL_3P.

For each level the number of compatible models is counted, binned 0/1/2/3/4/5+.
"Unambiguous" at a level == exactly one compatible model.

Read category (one per read, priority order)
  spliced:  FSM_gencode   chain identical to >=1 GENCODE transcript
            FSM_fc        chain identical only to a flightcollapse model
            ISM           sub-chain of >=1 model, no identical chain
            chain_overhang  chain matches but the read runs past model bounds
            novel_combination  every junction is in the catalogue, chain is not
            novel_junction     >=1 junction absent from the catalogue
  mono:     mono_model    contained in a mono-exonic model
            mono_in_exon  contained in an exon of a multi-exon model only
            mono_nomatch  no containing exon (intronic / intergenic)
  strict = no splice site needed snapping (FSM_gencode & strict == the exact
  reference splice-chain answer).

Unit: one BAM record = one unit of read mass. The default BAMs are the
flightcollapse 0.5.0 preprocess dedup BAMs (one record per molecule), i.e. the
same molecules flightcollapse modelled. Point bam_template at the fltnc BAMs to
count raw reads instead (PCR duplicates included).

Outputs (per sample, in OUTDIR/<sample>/)
  <sample>.read_cube.tsv.gz        contingency counts over all stratifiers
  <sample>.model_support.tsv.gz    per model: compatible / unique / fractional reads
  <sample>.accounting.tsv          BAM record accounting and gate rejections
  <sample>.catalogue_summary.tsv   merged-catalogue composition (kept / redundant)
  <sample>.per_read.tsv.gz         only if WRITE_PER_READ (large)

CONFIG-driven, no argparse. Edit CONFIG and run:
    python read_ambiguity_scan.py
Summaries and figures: read_ambiguity_summary.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import bisect
import gc
import gzip
import hashlib
import json
import multiprocessing as mp
import os
import pickle
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import pysam


# =============================================================================
# --- sample roster (December 2026) ------------------------------------------
# Every library is scored against GENCODE v49 ONLY ("fc_gtf": None): the figure
# metrics are GENCODE-based, and the flightcollapse runs now span two versions
# (0.5.0 for the summer batch was removed; 0.6.3 for the rest), so a GENCODE-only
# catalogue keeps all libraries strictly comparable. All BAMs are UMI-deduplicated
# (one record per molecule).
ROOT = f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2"
BAM_OLD = ROOT + "/preprocessed_oldsamples/organoids/{s}/{s}.dedup.untrimmed.bam"
BAM_SEP = ROOT + "/postprocess_merged_20261007/samples/{s}/preprocess/{s}.dedup.untrimmed.bam"
BAM_OCT = ROOT + "/postprocess_BD69_BD182c_BD186a_1419_20261116/samples/{s}/preprocess/{s}.dedup.untrimmed.bam"
BAM_NOV = ROOT + "/postprocess_PB601_9samples_20261121/samples/{s}/preprocess/{s}.dedup.untrimmed.bam"
BAM_10X = ROOT + "/aligned/{s}.dedup.minimap2_allweeks_junc.aligned.bam"


def _smp(sample, group, bam_tpl, run="", material="cells", bam_name=None):
    """group: protocol (+ 'nuclei' suffix for nuclei libraries, kept out of main figures)."""
    return {"sample": sample, "group": group, "run": run, "material": material,
            "bam": bam_tpl.format(s=bam_name or sample), "fc_gtf": None}


SAMPLES = [
    # FLIGHT-seq, cells
    _smp("BD14", "FLIGHT-seq", BAM_OLD),
    _smp("BD45_FS_ctrl", "FLIGHT-seq", BAM_OLD, "PB457"),
    _smp("BD46", "FLIGHT-seq", BAM_OLD, "PB457"),
    _smp("BD67", "FLIGHT-seq", BAM_OLD, "PB457"),
    _smp("BD70", "FLIGHT-seq", BAM_OLD),
    _smp("BD166b", "FLIGHT-seq", BAM_OLD, "PB556"),
    _smp("BD174a", "FLIGHT-seq", BAM_OLD, "PB556"),
    _smp("BD176c", "FLIGHT-seq", BAM_OLD, "PB556"),
    _smp("BD178b", "FLIGHT-seq", BAM_OLD, "PB556"),
    _smp("BD117c", "FLIGHT-seq", BAM_SEP, "PB562"),
    _smp("BD132", "FLIGHT-seq", BAM_SEP, "PB562"),
    _smp("BD154", "FLIGHT-seq", BAM_SEP, "PB562"),
    _smp("BD180c", "FLIGHT-seq", BAM_SEP),
    _smp("BD69", "FLIGHT-seq", BAM_OCT, "PB573"),
    _smp("BD182c", "FLIGHT-seq", BAM_OCT, "PB573"),
    _smp("BD201c", "FLIGHT-seq", BAM_NOV, "PB601"),
    _smp("BD206a", "FLIGHT-seq", BAM_NOV, "PB601"),
    _smp("BD207a", "FLIGHT-seq", BAM_NOV, "PB601"),
    _smp("BD208a", "FLIGHT-seq", BAM_NOV, "PB601"),
    _smp("BD209c", "FLIGHT-seq", BAM_NOV, "PB601"),
    _smp("BD180c_ribo", "FLIGHT-seq", BAM_NOV, "PB601", bam_name="BD180c_ribodepleted"),
    # 10x long reads, cells
    _smp("10x_SC", "10x", BAM_10X),
    _smp("10x_FL", "10x", BAM_10X),
    _smp("Lib1450", "10x", BAM_NOV, "PB601"),
    _smp("Lib1471", "10x", BAM_NOV, "PB601"),
    _smp("Lib1472", "10x", BAM_NOV, "PB601"),
    # nuclei: metrics computed, kept out of the main figure
    _smp("BD186a", "FLIGHT-seq nuclei", BAM_OCT, "PB573", "nuclei"),
    _smp("1419", "10x nuclei", BAM_OCT, "PB573", "nuclei"),
]

CONFIG = {
    # --- samples ------------------------------------------------------------
    # per-sample keys override the templates: "bam", "fc_gtf", "fc_models".
    # "fc_gtf": None -> GENCODE-only catalogue for that sample (e.g. a 10x
    # library with no flightcollapse run; or point it at a FLIGHT sample's GTF
    # to score both protocols against the same catalogue).
    "samples": SAMPLES,
    "samples_to_run": None,             # None = all, or e.g. ["BD208a"]

    "bam_template":       f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/runs_050/preprocess/organoids/{{sample}}/{{sample}}.dedup.untrimmed.bam",
    "fc_gtf_template":    f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/runs_050/organoids/{{sample}}/{{sample}}.gtf",
    "fc_models_template": f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/runs_050/organoids/{{sample}}/{{sample}}.models.tsv",

    "gencode_gtf": f"{_FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf",
    "gencode_exclude_transcript_types": [],   # e.g. ["retained_intron"]
    "gencode_basic_only": False,

    "contigs": [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"],
    "pilot_contigs": None,              # e.g. ["chr22"] for a fast pilot run

    "outdir":    f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/results_v2",
    "cache_dir": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/cache",

    # --- read gates (mirrors flightcollapse 0.5.0 gates) ---------------------
    "min_mapq": 0,
    "min_aln_identity": 0.95,           # 1 - NM/(M+I+D); None to disable
    "min_aln_coverage": 0.90,           # aligned query / query; None to disable
    "coverage_excludes_3p_clip": True,  # polyA tail sits in the 3' soft clip
    "min_intron_len": 20,               # shorter N ops are treated as deletions
    "strand_mode": "alignment",         # "alignment" (oriented reads, minimap2 -uf) | "unstranded"

    # --- compatibility tolerances (bp) --------------------------------------
    "junction_tol": 5,                  # snap splice sites to catalogue sites
    "exon_tol": 10,                     # overhang into a model intron
    "terminal_overhang": 200,           # overhang past model TSS/TES
    "end_tol_5p": 100,                  # FSM_ends / 5' criterion
    "end_tol_3p": 50,                   # L1_3p / FSM_ends 3' criterion
    "mono_min_overlap_frac": 0.5,       # mono read must overlap the exon this much
    "merge_end_tol": 50,                # fc model redundant with GENCODE if both ends within

    # --- execution ----------------------------------------------------------
    "workers": 16,
    "chunk_bp": 10_000_000,
    "write_per_read": False,
    "rebuild_catalogue": False,
}
# =============================================================================

GENCODE_CACHE_VERSION = 2
MERGED_CACHE_VERSION = 2
SRC_GENCODE, SRC_FC = 0, 1

SPLICED_CATS = ["FSM_gencode", "FSM_fc", "ISM", "chain_overhang",
                "novel_combination", "novel_junction"]
MONO_CATS = ["mono_model", "mono_in_exon", "mono_nomatch"]
CUBE_COLS = ["category", "strict", "n_l1", "n_l1_gencode", "n_l1_3p", "n_fsm",
             "n_fsm_gencode", "n_fsm_ends", "n_chains", "n_genes", "read_exons",
             "gene_models", "unique_source"]


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ----------------------------------------------------------------------------
# small helpers
# ----------------------------------------------------------------------------
def cbin(n):
    return "0" if n == 0 else ("5+" if n >= 5 else str(n))


def exons_bin(n):
    if n <= 2:
        return str(n)
    if n <= 5:
        return "3-5"
    if n <= 10:
        return "6-10"
    return "11+"


def models_bin(n):
    if n == 0:
        return "none"
    for lo, hi, lab in ((1, 1, "1"), (2, 2, "2"), (3, 4, "3-4"), (5, 9, "5-9"),
                        (10, 19, "10-19"), (20, 49, "20-49")):
        if lo <= n <= hi:
            return lab
    return "50+"


def strip_version(g):
    if not g:
        return g
    base, _, rest = g.partition(".")
    # keep PAR suffixes (ENSG..._PAR_Y) distinct
    return base + ("_PAR_Y" if rest.endswith("_PAR_Y") else "")


_ATTR_RE = {}


def get_attr(attrs, key):
    """GTF (key "value";) or GFF3 (key=value;)."""
    r = _ATTR_RE.get(key)
    if r is None:
        r = re.compile(r'(?:^|;)\s*' + re.escape(key) + r'(?:\s+"([^"]*)"|=([^;]*))')
        _ATTR_RE[key] = r
    m = r.search(attrs)
    if not m:
        return None
    return m.group(1) if m.group(1) is not None else m.group(2).strip()


def file_sig(path, extra=""):
    st = os.stat(path)
    h = hashlib.sha1(f"{os.path.abspath(path)}|{st.st_size}|{int(st.st_mtime)}|{extra}".encode())
    return h.hexdigest()[:12]


# ----------------------------------------------------------------------------
# GTF parsing -> {contig: [transcript records]}
# record = (tid, strand, gene_id, gene_name, ttype, exons[(s0, e)] sorted)
# coordinates are 0-based half-open
# ----------------------------------------------------------------------------
def parse_gtf(path, contigs, exclude_types=(), basic_only=False, label="gtf"):
    contigs = set(contigs)
    exclude_types = set(exclude_types or ())
    tx = {}
    n_lines = 0
    opener = gzip.open if str(path).endswith(".gz") else open
    t0 = time.time()
    with opener(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t", 8)
            if len(f) < 9 or f[2] != "exon" or f[0] not in contigs:
                continue
            n_lines += 1
            attrs = f[8]
            tid = get_attr(attrs, "transcript_id") or get_attr(attrs, "Parent")
            if tid is None:
                continue
            rec = tx.get(tid)
            if rec is None:
                ttype = get_attr(attrs, "transcript_type") or get_attr(attrs, "transcript_biotype") or ""
                if ttype in exclude_types:
                    tx[tid] = False
                    continue
                if basic_only and 'tag "basic"' not in attrs and "tag=basic" not in attrs:
                    tx[tid] = False
                    continue
                rec = [f[0], f[6], get_attr(attrs, "gene_id") or "",
                       get_attr(attrs, "gene_name") or "", ttype, []]
                tx[tid] = rec
            elif rec is False:
                continue
            rec[5].append((int(f[3]) - 1, int(f[4])))
    out = defaultdict(list)
    for tid, rec in tx.items():
        if rec is False:
            continue
        contig, strand, gid, gname, ttype, exons = rec
        exons.sort()
        # merge touching/overlapping exon rows defensively
        merged = [list(exons[0])]
        for s, e in exons[1:]:
            if s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        out[contig].append((tid, strand, gid, gname, ttype, [tuple(x) for x in merged]))
    log(f"  parsed {label}: {sum(len(v) for v in out.values()):,} transcripts "
        f"from {n_lines:,} exon rows in {time.time() - t0:.0f}s")
    return out


def introns_of(exons):
    return tuple((exons[i][1], exons[i + 1][0]) for i in range(len(exons) - 1))


# ----------------------------------------------------------------------------
# catalogue building
# ----------------------------------------------------------------------------
def gencode_cache(cfg):
    extra = json.dumps([GENCODE_CACHE_VERSION, sorted(cfg["contigs"]),
                        sorted(cfg["gencode_exclude_transcript_types"]),
                        cfg["gencode_basic_only"]])
    d = Path(cfg["cache_dir"]) / f"gencode_{file_sig(cfg['gencode_gtf'], extra)}"
    done = d / "DONE"
    if done.exists() and not cfg["rebuild_catalogue"]:
        return d
    d.mkdir(parents=True, exist_ok=True)
    log(f"Parsing GENCODE {cfg['gencode_gtf']}")
    g = parse_gtf(cfg["gencode_gtf"], cfg["contigs"],
                  cfg["gencode_exclude_transcript_types"], cfg["gencode_basic_only"],
                  label="GENCODE")
    for contig in cfg["contigs"]:
        with open(d / f"{contig}.pkl", "wb") as fh:
            pickle.dump(g.get(contig, []), fh, protocol=pickle.HIGHEST_PROTOCOL)
    done.write_text("ok\n")
    return d


def load_fc_categories(path):
    if not path or not os.path.exists(path):
        return {}
    cats = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_id, i_cat = header.index("model_id"), header.index("category")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            cats[f[i_id]] = f[i_cat]
    return cats


def _end_index(records):
    """key (strand, introns) -> sorted list of (start, end, tid)."""
    idx = defaultdict(list)
    for tid, strand, gid, gname, ttype, exons in records:
        idx[(strand, introns_of(exons))].append((exons[0][0], exons[-1][1], tid))
    for v in idx.values():
        v.sort()
    return idx


def _redundant(idx, strand, chain, s, e, tol):
    lst = idx.get((strand, chain))
    if not lst:
        return None
    i = bisect.bisect_left(lst, (s - tol, -1, ""))
    while i < len(lst) and lst[i][0] <= s + tol:
        if abs(lst[i][1] - e) <= tol:
            return lst[i][2]
        i += 1
    return None


def build_contig_catalogue(gencode_recs, fc_recs, fc_cats, cfg):
    """Return (catalogue dict, summary Counter) for one contig."""
    tol = cfg["merge_end_tol"]
    summ = Counter()
    models = []   # (id, src, gene_key, gene_name, category, strand, exons, introns)
    for tid, strand, gid, gname, ttype, exons in gencode_recs:
        models.append((tid, SRC_GENCODE, strip_version(gid), gname, ttype or "gencode",
                       strand, exons, introns_of(exons)))
        summ["gencode"] += 1
    gidx = _end_index(gencode_recs)
    for tid, strand, gid, gname, ttype, exons in fc_recs:
        cat = fc_cats.get(tid, ttype or "fc")
        chain = introns_of(exons)
        summ["fc_input"] += 1
        summ[f"fc_input|{cat}"] += 1
        hit = _redundant(gidx, strand, chain, exons[0][0], exons[-1][1], tol)
        if hit is not None:
            summ["fc_redundant"] += 1
            summ[f"fc_redundant|{cat}"] += 1
            continue
        summ["fc_kept"] += 1
        summ[f"fc_kept|{cat}"] += 1
        models.append(("fc|" + tid, SRC_FC, strip_version(gid) or ("fcgene|" + tid),
                       gname, cat, strand, exons, chain))

    n = len(models)
    cat = {
        "ids": [m[0] for m in models],
        "src": [m[1] for m in models],
        "gene": [m[2] for m in models],
        "gene_name": [m[3] for m in models],
        "category": [m[4] for m in models],
        "strand": [m[5] for m in models],
        "es": [tuple(x[0] for x in m[6]) for m in models],
        "ee": [tuple(x[1] for x in m[6]) for m in models],
        "introns": [m[7] for m in models],
    }
    gene_n = Counter(cat["gene"])
    cat["gene_nmodels"] = dict(gene_n)
    for strand in "+-":
        iidx = defaultdict(list)
        don, acc = set(), set()
        bins = defaultdict(list)
        for m in range(n):
            if cat["strand"][m] != strand:
                continue
            for pos, (a, b) in enumerate(cat["introns"][m]):
                iidx[(a, b)].append((m, pos))
                don.add(a)
                acc.add(b)
            for j, (s, e) in enumerate(zip(cat["es"][m], cat["ee"][m])):
                for bn in range(s >> 14, ((e - 1) >> 14) + 1):
                    bins[bn].append((m, j))
        cat[f"iidx{strand}"] = dict(iidx)
        cat[f"don{strand}"] = sorted(don)
        cat[f"acc{strand}"] = sorted(acc)
        cat[f"bins{strand}"] = dict(bins)
    return cat, summ


def merged_cache(sample_cfg, cfg, gdir):
    fc_gtf = sample_cfg.get("fc_gtf")
    fc_models = sample_cfg.get("fc_models")
    sig_src = fc_gtf if fc_gtf else cfg["gencode_gtf"]
    extra = json.dumps([MERGED_CACHE_VERSION, str(gdir), cfg["merge_end_tol"],
                        fc_gtf, fc_models])
    # GENCODE-only catalogues are identical for every sample: build once, share
    tag = sample_cfg["sample"] if fc_gtf else "GENCODEONLY"
    d = Path(cfg["cache_dir"]) / f"merged_{tag}_{file_sig(sig_src, extra)}"
    done = d / "DONE"
    if done.exists() and not cfg["rebuild_catalogue"]:
        return d
    d.mkdir(parents=True, exist_ok=True)
    fc = {}
    fc_cats = {}
    if fc_gtf:
        log(f"Parsing flightcollapse models {fc_gtf}")
        fc = parse_gtf(fc_gtf, cfg["contigs"], label="flightcollapse")
        fc_cats = load_fc_categories(fc_models)
    summ_all = Counter()
    for contig in cfg["contigs"]:
        with open(gdir / f"{contig}.pkl", "rb") as fh:
            g = pickle.load(fh)
        cat, summ = build_contig_catalogue(g, fc.get(contig, []), fc_cats, cfg)
        summ_all.update(summ)
        with open(d / f"{contig}.pkl", "wb") as fh:
            pickle.dump(cat, fh, protocol=pickle.HIGHEST_PROTOCOL)
    with open(d / "catalogue_summary.tsv", "w") as fh:
        fh.write("key\tcount\n")
        for k in sorted(summ_all):
            fh.write(f"{k}\t{summ_all[k]}\n")
    log(f"  merged catalogue {sample_cfg['sample']}: gencode {summ_all['gencode']:,}, "
        f"fc kept {summ_all['fc_kept']:,} / {summ_all['fc_input']:,} "
        f"({summ_all['fc_redundant']:,} redundant with GENCODE)")
    done.write_text("ok\n")
    return d


# ----------------------------------------------------------------------------
# read -> blocks
# ----------------------------------------------------------------------------
def read_structure(read, min_intron):
    """Return (blocks[(s,e)], introns[(a,b)], n_match, n_ins, n_del, clip_l, clip_r)."""
    pos = read.reference_start
    blocks, introns = [], []
    bs = pos
    nm = ni = nd = 0
    clip_l = clip_r = 0
    ct = read.cigartuples
    for k, (op, ln) in enumerate(ct):
        if op in (0, 7, 8):
            pos += ln
            nm += ln
        elif op == 2:
            pos += ln
            nd += ln
        elif op == 3:
            if ln >= min_intron:
                blocks.append((bs, pos))
                introns.append((pos, pos + ln))
                pos += ln
                bs = pos
            else:
                pos += ln
                nd += ln
        elif op == 1:
            ni += ln
        elif op == 4:
            if k == 0 or (k == 1 and ct[0][0] == 5):
                clip_l += ln
            else:
                clip_r += ln
    blocks.append((bs, pos))
    return blocks, introns, nm, ni, nd, clip_l, clip_r


# ----------------------------------------------------------------------------
# classification (pure; unit-tested)
# ----------------------------------------------------------------------------
def _snap(x, sites, tol):
    if tol <= 0 or not sites:
        return x
    i = bisect.bisect_left(sites, x)
    best, bd = x, tol + 1
    for j in (i - 1, i):
        if 0 <= j < len(sites):
            d = abs(sites[j] - x)
            if d < bd:
                best, bd = sites[j], d
    return best if bd <= tol else x


def classify(S, E, introns, strands, cat, cfg):
    """Classify one read against one contig catalogue.

    S, E     : read alignment span, 0-based half-open
    introns  : read introns [(a, b)] ascending (half-open intron coords)
    strands  : iterable of strands to test
    Returns dict (see keys below); compat sets are sets of model indices.
    """
    jt, xt, to = cfg["junction_tol"], cfg["exon_tol"], cfg["terminal_overhang"]
    t5, t3 = cfg["end_tol_5p"], cfg["end_tol_3p"]
    es_all, ee_all, in_all = cat["es"], cat["ee"], cat["introns"]

    l1, l1_3p, fsm, fsm_e = set(), set(), set(), set()
    n_snapped_best = None
    known_all_any = False
    overhang_only = False
    k = len(introns)

    for strand in strands:
        iidx = cat[f"iidx{strand}"]
        if k:
            don, acc = cat[f"don{strand}"], cat[f"acc{strand}"]
            R = []
            n_snap = 0
            known_all = True
            for a, b in introns:
                if (a, b) not in iidx:
                    a2, b2 = _snap(a, don, jt), _snap(b, acc, jt)
                    n_snap += (a2 != a) + (b2 != b)
                    a, b = a2, b2
                    if (a, b) not in iidx:
                        known_all = False
                R.append((a, b))
            if n_snapped_best is None or n_snap < n_snapped_best:
                n_snapped_best = n_snap
            known_all_any |= known_all
            if not known_all:
                continue
            R = tuple(R)
            for m, p in iidx[R[0]]:
                IM = in_all[m]
                n = len(IM)
                if p + k > n or IM[p:p + k] != R:
                    continue
                ES, EE = es_all[m], ee_all[m]
                ltol = to if p == 0 else xt
                rtol = to if p + k == n else xt
                if S < ES[p] - ltol or E > EE[p + k] + rtol:
                    overhang_only = True
                    continue
                l1.add(m)
                full = (p == 0 and p + k == n)
                if strand == "+":
                    has3 = (p + k == n)
                    d3 = abs(E - EE[-1])
                    d5 = abs(S - ES[0])
                else:
                    has3 = (p == 0)
                    d3 = abs(S - ES[0])
                    d5 = abs(E - EE[-1])
                if has3 and d3 <= t3:
                    l1_3p.add(m)
                if full:
                    fsm.add(m)
                    if d3 <= t3 and d5 <= t5:
                        fsm_e.add(m)
        else:
            bins = cat[f"bins{strand}"]
            seen = set()
            rl = max(E - S, 1)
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
                    ov = min(E, EE[j]) - max(S, ES[j])
                    if ov < cfg["mono_min_overlap_frac"] * rl:
                        continue
                    l1.add(m)
                    if strand == "+":
                        has3 = (j == n - 1)
                        d3 = abs(E - EE[-1])
                        d5 = abs(S - ES[0])
                    else:
                        has3 = (j == 0)
                        d3 = abs(S - ES[0])
                        d5 = abs(E - EE[-1])
                    if has3 and d3 <= t3:
                        l1_3p.add(m)
                    if n == 1:
                        fsm.add(m)
                        if d3 <= t3 and d5 <= t5:
                            fsm_e.add(m)

    src = cat["src"]
    n_fsm_gc = sum(1 for m in fsm if src[m] == SRC_GENCODE)
    if k:
        if n_fsm_gc:
            category = "FSM_gencode"
        elif fsm:
            category = "FSM_fc"
        elif l1:
            category = "ISM"
        elif overhang_only:
            category = "chain_overhang"
        elif known_all_any:
            category = "novel_combination"
        else:
            category = "novel_junction"
    else:
        category = "mono_model" if fsm else ("mono_in_exon" if l1 else "mono_nomatch")
    return {
        "category": category,
        "n_snapped": n_snapped_best or 0,
        "l1": l1, "l1_3p": l1_3p, "fsm": fsm, "fsm_e": fsm_e,
        "n_fsm_gencode": n_fsm_gc,
    }


# ----------------------------------------------------------------------------
# worker
# ----------------------------------------------------------------------------
_CAT_CACHE = {"key": None, "cat": None}


def _load_cat(path):
    if _CAT_CACHE["key"] != path:
        _CAT_CACHE["cat"] = None
        gc.collect()
        with open(path, "rb") as fh:
            _CAT_CACHE["cat"] = pickle.load(fh)
        _CAT_CACHE["key"] = path
    return _CAT_CACHE["cat"]


def scan_chunk(task):
    sample, bam_path, contig, start, end, cat_path, per_read_path, cfg = task
    cat = _load_cat(cat_path)
    src, genes, nmod = cat["src"], cat["gene"], cat["gene_nmodels"]
    introns_all = cat["introns"]
    cube = Counter()
    acc = Counter()
    # per model: [n_compat, n_unique, share, n_unique_3p, n_unique_fsm_ends, n_fsm_ends_any]
    msup = defaultdict(lambda: [0, 0, 0.0, 0, 0, 0])
    unstr = cfg["strand_mode"] == "unstranded"
    pr = gzip.open(per_read_path, "wt") if per_read_path else None

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(contig, start, end):
            if read.reference_start < start or read.reference_start >= end:
                continue
            if read.is_unmapped:
                continue
            if read.is_secondary:
                acc["secondary"] += 1
                continue
            if read.is_supplementary:
                acc["supplementary"] += 1
                continue
            acc["primary"] += 1
            if read.mapping_quality < cfg["min_mapq"]:
                acc["gate_mapq"] += 1
                continue
            blocks, introns, nm, ni, nd, cl, cr = read_structure(read, cfg["min_intron_len"])
            if cfg["min_aln_identity"] is not None and read.has_tag("NM"):
                denom = nm + ni + nd
                if denom == 0 or 1.0 - read.get_tag("NM") / denom < cfg["min_aln_identity"]:
                    acc["gate_identity"] += 1
                    continue
            if cfg["min_aln_coverage"] is not None:
                qlen = nm + ni + cl + cr
                if cfg["coverage_excludes_3p_clip"]:
                    if unstr:
                        qlen -= max(cl, cr)
                    else:
                        qlen -= (cl if read.is_reverse else cr)
                if qlen <= 0 or (nm + ni) / qlen < cfg["min_aln_coverage"]:
                    acc["gate_coverage"] += 1
                    continue
            acc["admitted"] += 1
            S, E = blocks[0][0], blocks[-1][1]
            strands = ("+", "-") if unstr else (("-",) if read.is_reverse else ("+",))
            r = classify(S, E, introns, strands, cat, cfg)
            l1, l1_3p, fsm, fsm_e = r["l1"], r["l1_3p"], r["fsm"], r["fsm_e"]
            n_l1 = len(l1)
            n_l1_gc = sum(1 for m in l1 if src[m] == SRC_GENCODE)
            gcount = Counter(genes[m] for m in l1)
            gene = gcount.most_common(1)[0][0] if gcount else ""
            n_chains = len({introns_all[m] for m in l1})
            uniq_src = ""
            if n_l1 == 1:
                (um,) = tuple(l1)
                uniq_src = "gencode" if src[um] == SRC_GENCODE else "fc"
            key = (r["category"],
                   "strict" if (not introns or r["n_snapped"] == 0) else "snapped",
                   cbin(n_l1), cbin(n_l1_gc), cbin(len(l1_3p)), cbin(len(fsm)),
                   cbin(r["n_fsm_gencode"]), cbin(len(fsm_e)), cbin(n_chains),
                   "0" if not gcount else ("1" if len(gcount) == 1 else "2+"),
                   exons_bin(len(blocks)),
                   models_bin(nmod.get(gene, 0)) if gene else "none",
                   uniq_src)
            cube[key] += 1
            acc["spliced" if introns else "mono"] += 1
            if n_l1:
                w = 1.0 / n_l1
                for m in l1:
                    s = msup[m]
                    s[0] += 1
                    s[2] += w
                if n_l1 == 1:
                    msup[next(iter(l1))][1] += 1
            if len(l1_3p) == 1:
                msup[next(iter(l1_3p))][3] += 1
            if len(fsm_e) == 1:
                msup[next(iter(fsm_e))][4] += 1
            for m in fsm_e:
                msup[m][5] += 1
            if pr is not None:
                um = cat["ids"][next(iter(l1))] if n_l1 == 1 else ""
                pr.write("\t".join(map(str, (
                    read.query_name, contig, strands[0] if not unstr else ".", S, E,
                    len(blocks), r["category"], r["n_snapped"], n_l1, n_l1_gc,
                    len(l1_3p), len(fsm), r["n_fsm_gencode"], len(fsm_e), n_chains,
                    len(gcount), gene, um))) + "\n")
    if pr is not None:
        pr.close()
    return contig, cube, acc, dict(msup)


# ----------------------------------------------------------------------------
# driver
# ----------------------------------------------------------------------------
def resolve_sample(s, cfg):
    s = dict(s)
    name = s["sample"]
    s.setdefault("bam", cfg["bam_template"].format(sample=name))
    if "fc_gtf" not in s:
        s["fc_gtf"] = cfg["fc_gtf_template"].format(sample=name) if cfg["fc_gtf_template"] else None
    if "fc_models" not in s:
        s["fc_models"] = (cfg["fc_models_template"].format(sample=name)
                          if cfg["fc_models_template"] and s["fc_gtf"] else None)
    return s


def check_inputs(samples, cfg):
    bad = []
    if not os.path.exists(cfg["gencode_gtf"]):
        bad.append(cfg["gencode_gtf"])
    for s in samples:
        for k in ("bam", "fc_gtf"):
            if s.get(k) and not os.path.exists(s[k]):
                bad.append(f"{s['sample']}:{k} {s[k]}")
        if s.get("bam") and os.path.exists(s["bam"]) and not (
                os.path.exists(s["bam"] + ".bai") or os.path.exists(s["bam"][:-4] + ".bai")
                or os.path.exists(s["bam"] + ".csi")):
            bad.append(f"{s['sample']}: BAM index missing for {s['bam']}")
    if bad:
        raise SystemExit("Missing inputs:\n  " + "\n  ".join(bad))


def run_sample(s, cfg, gdir, pool):
    name = s["sample"]
    out = Path(cfg["outdir"]) / name
    out.mkdir(parents=True, exist_ok=True)
    mdir = merged_cache(s, cfg, gdir)

    contigs = cfg["pilot_contigs"] or cfg["contigs"]
    with pysam.AlignmentFile(s["bam"], "rb") as bam:
        lengths = dict(zip(bam.references, bam.lengths))
        idx = {st.contig: st.mapped for st in bam.get_index_statistics()}
    missing = [c for c in contigs if c not in lengths]
    if missing:
        log(f"  [warn] {name}: contigs absent from BAM header: {missing}")
    tasks = []
    for c in contigs:
        if c not in lengths:
            continue
        for st in range(0, lengths[c], cfg["chunk_bp"]):
            en = min(st + cfg["chunk_bp"], lengths[c])
            prp = (str(out / "per_read_chunks" / f"{c}_{st}.tsv.gz")
                   if cfg["write_per_read"] else None)
            tasks.append((name, s["bam"], c, st, en, str(mdir / f"{c}.pkl"), prp, cfg))
    if cfg["write_per_read"]:
        (out / "per_read_chunks").mkdir(exist_ok=True)

    log(f"{name}: scanning {len(tasks)} chunks over {len(contigs)} contigs "
        f"with {cfg['workers']} workers")
    cube, acc = Counter(), Counter()
    msup = {}
    t0 = time.time()
    done = 0
    for contig, cb, ac, ms in pool.imap_unordered(scan_chunk, tasks):
        cube.update(cb)
        acc.update(ac)
        d = msup.setdefault(contig, {})
        for m, v in ms.items():
            if m in d:
                d[m] = [a + b for a, b in zip(d[m], v)]
            else:
                d[m] = v
        done += 1
        if done % 25 == 0 or done == len(tasks):
            log(f"  {name}: {done}/{len(tasks)} chunks, {acc['admitted']:,} admitted, "
                f"{time.time() - t0:.0f}s")

    # records on contigs outside the analysis set (idxstats counts mapped records)
    acc["mapped_records_other_contigs"] = sum(v for c, v in idx.items() if c not in contigs)

    # --- cube
    with gzip.open(out / f"{name}.read_cube.tsv.gz", "wt") as fh:
        fh.write("\t".join(CUBE_COLS + ["n_reads"]) + "\n")
        for k, v in sorted(cube.items()):
            fh.write("\t".join(k) + f"\t{v}\n")
    # --- accounting
    with open(out / f"{name}.accounting.tsv", "w") as fh:
        fh.write("key\tcount\n")
        for k in sorted(acc):
            fh.write(f"{k}\t{acc[k]}\n")
    # --- model support (all catalogue models, zeros included)
    with gzip.open(out / f"{name}.model_support.tsv.gz", "wt") as fh:
        fh.write("contig\tmodel_id\tsource\tcategory\tgene_id\tgene_name\tstrand\tn_exons\t"
                 "gene_n_models\tn_compat\tn_unique\tshare\tn_unique_3p\tn_unique_fsm_ends\t"
                 "n_fsm_ends\n")
        for c in contigs:
            if c not in lengths:
                continue
            with open(mdir / f"{c}.pkl", "rb") as f2:
                cat = pickle.load(f2)
            d = msup.get(c, {})
            for m, mid in enumerate(cat["ids"]):
                v = d.get(m, (0, 0, 0.0, 0, 0, 0))
                fh.write(f"{c}\t{mid}\t{'gencode' if cat['src'][m] == SRC_GENCODE else 'fc'}\t"
                         f"{cat['category'][m]}\t{cat['gene'][m]}\t{cat['gene_name'][m]}\t"
                         f"{cat['strand'][m]}\t{len(cat['es'][m])}\t"
                         f"{cat['gene_nmodels'][cat['gene'][m]]}\t"
                         f"{v[0]}\t{v[1]}\t{v[2]:.4f}\t{v[3]}\t{v[4]}\t{v[5]}\n")
            del cat
    # --- catalogue summary + run metadata
    (out / f"{name}.catalogue_summary.tsv").write_text(
        (mdir / "catalogue_summary.tsv").read_text())
    meta = {k: v for k, v in cfg.items() if k != "samples"}
    meta["sample"] = s
    (out / f"{name}.run_config.json").write_text(json.dumps(meta, indent=2, default=str))

    if cfg["write_per_read"]:
        hdr = ("read_id\tcontig\tstrand\tstart\tend\tn_exons\tcategory\tn_snapped\tn_l1\t"
               "n_l1_gencode\tn_l1_3p\tn_fsm\tn_fsm_gencode\tn_fsm_ends\tn_chains\tn_genes\t"
               "gene\tunique_model\n")
        with gzip.open(out / f"{name}.per_read.tsv.gz", "wt") as fh:
            fh.write(hdr)
            for t in tasks:
                with gzip.open(t[6], "rt") as f2:
                    for line in f2:
                        fh.write(line)
                os.remove(t[6])
        (out / "per_read_chunks").rmdir()

    adm = max(acc["admitted"], 1)
    uniq = sum(v for k, v in cube.items() if k[2] == "1")
    fsmgc_strict = sum(v for k, v in cube.items()
                       if k[0] == "FSM_gencode" and k[1] == "strict")
    log(f"{name}: admitted {acc['admitted']:,}; L1-unique {uniq / adm:.1%}; "
        f"exact GENCODE chain (strict) {fsmgc_strict / adm:.1%}; "
        f"{time.time() - t0:.0f}s")


def main():
    cfg = CONFIG
    samples = [resolve_sample(s, cfg) for s in cfg["samples"]]
    if cfg["samples_to_run"]:
        samples = [s for s in samples if s["sample"] in set(cfg["samples_to_run"])]
    check_inputs(samples, cfg)
    Path(cfg["outdir"]).mkdir(parents=True, exist_ok=True)
    gdir = gencode_cache(cfg)
    ctx = mp.get_context("fork")
    with ctx.Pool(cfg["workers"], maxtasksperchild=40) as pool:
        for s in samples:
            run_sample(s, cfg, gdir, pool)
    log("done")


if __name__ == "__main__":
    main()
