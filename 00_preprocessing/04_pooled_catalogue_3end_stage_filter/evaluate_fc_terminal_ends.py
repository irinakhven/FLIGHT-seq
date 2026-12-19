#!/usr/bin/env python3
"""Evaluate flightcollapse 3' model ends with the BD-aware molecule parser, and compare two runs read by read.

Runs (CONFIG["RUNS"]): the production 0.6.3 run ("default") and the run with every 3'-end consolidation
switched off ("no3p", run_no3p.sh). Both were run on the same BAM, so every molecule can be followed from
its no3p model (the end its own molecules define) into the default model it was collapsed into.

Per molecule (from the BAM; read -> model from each run's read_stat):
  nt        non-templated A's between the aligned 3' end and the UMI (BD linker TGTC...(9)...TCAC located);
            when no linker is found within CLIP_SCAN, the leading A-run of the clip (long tails exceed the scan)
  absorbed  tolerant genomic A-tract ending at the aligned end (non-A <= 15%, never two adjacent)
  total     nt + absorbed. Oligo-dT-only molecules sit at ~OLIGO_DT (25) nt.

Per model, from its OWN molecules, scored at the molecules' modal end (not the annotation-named end):
  frac_long (nt >= 35), frac_oligo (total within OLIGO_DT +- 3), frac_bc, end dispersion,
  genomic context at the modal end (A-tract up/down, Svoboda A-SNR within +-20, PAS variant -40..-10),
  PolyA_DB v4.1 strong (3'READS+) / PolyASite 2.0 within 10 bp, pooled genome-wide zone class (+-20 bp).
  verdict (same logic as the site classifier, applied to the model's molecules):
    low_information        < MIN_MOL molecules or < 50% with the BD linker
    A-tract at the end:    frac_long <= 0.08 -> internal_priming
                           frac_long >= 0.15 -> real_with_IP_mixture (frac_oligo >= 0.4) else supported
                           otherwise ambiguous
    no A-tract:            frac_long >= 0.15 -> supported
                           frac_long <= 0.05 and frac_oligo >= 0.6 -> oligo_only_no_tract
                           otherwise ambiguous

Stages:  split | parse | aggregate | compare | all
  python evaluate_fc_terminal_ends.py all --workers 12
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import argparse
import glob
import gzip
import json
import os
import re
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import pysam

# ----------------------------------------------------------------------------------------------
CONFIG = dict(
    SAMPLE="BD176c",
    RUNS={"default": f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/runs_063/organoids/BD176c",
          "no3p": f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/runs_063_no3p/BD176c"},
    BAM=None,                         # None = take it from the default run's config.json
    FASTA=f"{_FLIGHTSEQ_DATA}/references/GRCh38.primary_assembly.genome.fa",
    POLYADB_MAIN=f"{_FLIGHTSEQ_DATA}/utr3_analysis/terminal_parser_20261021/external/HumanPas/hg38.PAS.main.tsv",
    POLYASITE=f"{_FLIGHTSEQ_DATA}/references/polyasite/atlas.clusters.2.0.GRCh38.96.bed.gz",
    ZONES=f"{_FLIGHTSEQ_DATA}/utr3_analysis/terminal_parser_20261021/classified/sites_classified.{{contig}}.tsv.gz",
    OUT_DIR=f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/runs_063_no3p/evaluation_BD176c",
    CONTIGS=[f"chr{i}" for i in range(1, 23)] + ["chrX"],
    CLIP_SCAN=400, LINKER_MAX_MM=1,
    TRACT_NONA_FRAC=0.15, TRACT_MAX_LEN=80,
    OLIGO_DT=25, OLIGO_TOL=3, LONG_NT=35, TRACT_MIN=8,
    MIN_MOL=5, EXT_BP=10, ZONE_BP=20,
    PAS_VARIANTS=["AATAAA", "ATTAAA", "AGTAAA", "TATAAA", "CATAAA", "GATAAA", "AATATA", "AATACA",
                  "AAGAAA", "AATAGA", "ACTAAA", "AAAAAG"],
    HIST_MAX=120,
    DN_PCTA_WINDOW=20,                # tecap basecomp: %A of the 20 nt of genome 3' of the end (annotation only)
    WORKERS=12,
)
# --preset overrides (python evaluate_fc_terminal_ends.py all --preset pooled)
PRESETS = dict(
    BD176c={},
    pooled=dict(
        SAMPLE="organoids_pooled",
        RUNS={"default": f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/pooled/flightcollapse_063_dedup",
              "no3p": f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/pooled/flightcollapse_063_dedup_no3p"},
        OUT_DIR=f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/pooled/evaluation_no3p",
        CONTIGS=[f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"],
        WORKERS=6,                # chr1 holds ~27M pooled reads: ~4-6 GB per parse worker
    ),
)
# one sample of the organoid postprocess pipeline; fill SAMPLE / RUNS / OUT_DIR from the command line
PRESETS["persample"] = dict(CONTIGS=[f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"], WORKERS=6)
# ----------------------------------------------------------------------------------------------

RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(RC)[::-1]


def md(df, index=True):
    try:
        return df.to_markdown(index=index)
    except ImportError:          # tabulate not installed
        return "```\n" + df.to_string(index=index) + "\n```"


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


def opener(p, mode="rt"):
    return gzip.open(p, mode) if p.endswith(".gz") else open(p, mode)


def run_file(run_dir, sample, suffix):
    for cand in (os.path.join(run_dir, f"{sample}{suffix}"), os.path.join(run_dir, f"{sample}{suffix}.gz")):
        if os.path.exists(cand):
            return cand
    raise FileNotFoundError(f"{sample}{suffix}[.gz] not in {run_dir}")


# ------------------------------------------------------------------ sequence helpers ----------
def find_umi_start(clip, max_mm=1):
    a, b, gap, off = "TGTC", "TCAC", 13, 17
    i = clip.find(a, off)
    while 0 <= i <= len(clip) - gap - 4:
        if clip[i + gap:i + gap + 4] == b:
            return i - off
        i = clip.find(a, i + 1)
    if max_mm:
        for i in range(off, len(clip) - gap - 3):
            m = sum(x != y for x, y in zip(clip[i:i + 4], a)) + sum(x != y for x, y in zip(clip[i + gap:i + gap + 4], b))
            if m <= max_mm:
                return i - off
    return -1


def leading_a(s):
    n = 0
    for ch in s:
        if ch != "A":
            break
        n += 1
    return n


def tract_ending_at(s, frac=0.15, maxlen=80):
    if not s or s[-1] != "A":
        return 0
    L = non = best = 0
    prev = False
    for ch in reversed(s[-maxlen:]):
        L += 1
        if ch == "A":
            prev = False
            if non <= max(1, int(frac * L)):
                best = L
        else:
            if prev or non + 1 > max(1, int(frac * maxlen)):
                break
            non += 1
            prev = True
    return best


def sense_context(G, L, pos, strand, up, down):
    if strand == "+":
        return G[max(0, pos - up):pos], G[pos:min(L, pos + down)]
    return revcomp(G[pos:min(L, pos + up)]), revcomp(G[max(0, pos - down):pos])


# ------------------------------------------------------------------ stage: split ---------------
def stage_split(cfg):
    """read_stat -> per-run, per-contig 'read_name<TAB>model_id' files (model contig from models.tsv)."""
    for run, d in cfg["RUNS"].items():
        out = os.path.join(cfg["OUT_DIR"], "split", run)
        os.makedirs(out, exist_ok=True)
        if os.path.exists(os.path.join(out, ".done")):
            log(f"[split] {run}: already split")
            continue
        m = pd.read_csv(run_file(d, cfg["SAMPLE"], ".models.tsv"), sep="\t", usecols=["model_id", "contig"],
                        low_memory=False)
        contig_of = dict(zip(m.model_id.astype(str), m.contig.astype(str)))
        fhs = {}
        n = 0
        with opener(run_file(d, cfg["SAMPLE"], ".read_stat.txt")) as fh:
            fh.readline()
            for line in fh:
                t = line.rstrip("\n").split("\t")
                c = contig_of.get(t[4])
                if c is None:
                    continue
                if c not in fhs:
                    fhs[c] = gzip.open(os.path.join(out, f"{c}.tsv.gz"), "wt")
                fhs[c].write(f"{t[0]}\t{t[4]}\n")
                n += 1
        for f in fhs.values():
            f.close()
        open(os.path.join(out, ".done"), "w").close()
        log(f"[split] {run}: {n:,} read assignments over {len(fhs)} contigs")


# ------------------------------------------------------------------ stage: parse ---------------
def load_read_map(path):
    """split file -> (sorted 64-bit hashes of read names, model index per hash, model names).
    hash() is process-local (PYTHONHASHSEED) but build and lookup happen in the same worker."""
    from array import array
    hs, ms, idx = array("q"), array("i"), {}
    if os.path.exists(path):
        with gzip.open(path, "rt") as fh:
            for line in fh:
                a, b = line.rstrip("\n").split("\t")
                hs.append(hash(a))
                j = idx.get(b)
                if j is None:
                    j = idx[b] = len(idx)
                ms.append(j)
    h = np.frombuffer(hs, dtype=np.int64)
    m = np.frombuffer(ms, dtype=np.int32)
    o = np.argsort(h, kind="stable")
    names = np.empty(len(idx), dtype=object)
    for k, v in idx.items():
        names[v] = k
    return h[o], m[o], names


def lookup(h_sorted, m_sorted, q):
    if len(h_sorted) == 0:
        return np.full(len(q), -1, dtype=np.int32)
    j = np.clip(np.searchsorted(h_sorted, q), 0, len(h_sorted) - 1)
    return np.where(h_sorted[j] == q, m_sorted[j], -1).astype(np.int32)


def parse_contig(args):
    cfg, contig, bam_path = args
    runs = list(cfg["RUNS"])
    maps = {r: load_read_map(os.path.join(cfg["OUT_DIR"], "split", r, f"{contig}.tsv.gz")) for r in runs}
    fa = pysam.FastaFile(cfg["FASTA"])
    L = fa.get_reference_length(contig)
    G = fa.fetch(contig).upper()
    bam = pysam.AlignmentFile(bam_path, "rb")
    from array import array
    rec = dict(end3=array("i"), strand=array("b"), nt=array("h"), bc=array("b"), absorbed=array("h"), qh=array("q"))
    tcache = {}
    for aln in bam.fetch(contig):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        rev = aln.is_reverse
        end3 = aln.reference_start if rev else aln.reference_end
        cig = aln.cigartuples or []
        seq = aln.query_sequence or ""
        if rev:
            k = cig[0][1] if cig and cig[0][0] == 4 else 0
            clip = revcomp(seq[max(0, k - cfg["CLIP_SCAN"]):k]) if k else ""
        else:
            k = cig[-1][1] if cig and cig[-1][0] == 4 else 0
            clip = seq[len(seq) - k:len(seq) - k + cfg["CLIP_SCAN"]] if k else ""
        u = find_umi_start(clip, cfg["LINKER_MAX_MM"]) if clip else -1
        nt = u if u >= 0 else leading_a(clip)
        key = (end3, rev)
        if key not in tcache:
            up, _ = sense_context(G, L, end3, "-" if rev else "+", cfg["TRACT_MAX_LEN"] + 4, 0)
            tcache[key] = tract_ending_at(up, cfg["TRACT_NONA_FRAC"], cfg["TRACT_MAX_LEN"])
        rec["end3"].append(end3)
        rec["strand"].append(1 if rev else 0)
        rec["nt"].append(min(nt, 32000))
        rec["bc"].append(1 if u >= 0 else 0)
        rec["absorbed"].append(tcache[key])
        rec["qh"].append(hash(aln.query_name))
    qh = np.frombuffer(rec.pop("qh"), dtype=np.int64)
    arrs = {k: np.frombuffer(v, dtype={"i": np.int32, "b": np.int8, "h": np.int16}[v.typecode]).copy()
            for k, v in rec.items()}
    hit = {r: lookup(maps[r][0], maps[r][1], qh) for r in runs}
    keep = np.zeros(len(qh), dtype=bool)
    for r in runs:
        keep |= hit[r] >= 0
    # one record per read (primary alignments are unique; guard against duplicates anyway)
    _, first = np.unique(qh[keep], return_index=True)
    sel = np.nonzero(keep)[0][np.sort(first)]
    arrs = {k: v[sel] for k, v in arrs.items()}
    for r in runs:
        arrs[f"m_{r}"] = hit[r][sel]
        arrs[f"names_{r}"] = maps[r][2]
    out = os.path.join(cfg["OUT_DIR"], "parsed", f"{contig}.npz")
    np.savez_compressed(out, **arrs)
    n_assigned = {r: len(maps[r][0]) for r in runs}
    n_found = {r: int((arrs[f"m_{r}"] >= 0).sum()) for r in runs}
    return contig, n_assigned, n_found


def bam_from_cfg(cfg):
    if cfg["BAM"]:
        return cfg["BAM"]
    j = json.load(open(run_file(cfg["RUNS"]["default"], cfg["SAMPLE"], ".config.json")))
    return j["bam"]


def stage_parse(cfg):
    os.makedirs(os.path.join(cfg["OUT_DIR"], "parsed"), exist_ok=True)
    bam = bam_from_cfg(cfg)
    log(f"[parse] BAM {bam}")
    jobs = [(cfg, c, bam) for c in cfg["CONTIGS"]
            if not os.path.exists(os.path.join(cfg["OUT_DIR"], "parsed", f"{c}.npz"))]
    with ProcessPoolExecutor(max_workers=cfg["WORKERS"]) as ex:
        for c, na, nf in ex.map(parse_contig, jobs):
            miss = {r: na[r] - nf[r] for r in na}
            log(f"[parse] {c}: assigned {na} found in BAM {nf} (missing {miss})")


# ------------------------------------------------------------------ stage: aggregate -----------
def load_polyadb_strong(cfg):
    m = pd.read_csv(cfg["POLYADB_MAIN"], sep="\t", low_memory=False,
                    usecols=["PAS_ID", "PAS_hexamer", "PSE.3READS", "AvgRPM.3READS"])
    m = m[((pd.to_numeric(m["PSE.3READS"], errors="coerce") >= 5) |
           (pd.to_numeric(m["AvgRPM.3READS"], errors="coerce") >= 1)) & (m.PAS_hexamer.astype(str) != "A-rich")]
    p = m.PAS_ID.str.split(":", expand=True)
    df = pd.DataFrame(dict(contig=p[0], strand=p[1], pos=p[2].astype(int)))
    return {k: np.sort(g.pos.values) for k, g in df.groupby(["contig", "strand"])}


def load_polyasite(cfg):
    """PolyASite 2.0 BED: col 10 = cluster type (TE/EX/IN/DS/AE/AI/AU/IG), col 11 = PAS hexamer or NA."""
    a = pd.read_csv(cfg["POLYASITE"], sep="\t", header=None, usecols=[0, 1, 2, 5, 9, 10], dtype={0: str, 10: str},
                    keep_default_na=False)
    a.columns = ["c", "a", "b", "s", "t", "h"]
    a["c"] = "chr" + a.c
    a["p"] = ~a.h.isin(["NA", ""])
    out = {}
    for k, g in a.groupby(["c", "s"]):
        g = g.sort_values("a")
        out[k] = (g.a.values, g.b.values, g.t.values, g.p.values)
    return out


def near_point(idx, c, s, pos, bp):
    arr = idx.get((c, s))
    if arr is None or len(arr) == 0:
        return False
    j = np.searchsorted(arr, pos)
    return any(0 <= t < len(arr) and abs(int(arr[t]) - pos) <= bp for t in (j - 1, j))


def polyasite_hit(idx, c, s, pos, bp):
    """(hit, cluster types joined by ',', any hit cluster carries a PAS hexamer)."""
    v = idx.get((c, s))
    if v is None:
        return False, "", False
    a, b, t_, p_ = v
    j = np.searchsorted(a, pos, "right") - 1
    hits = [t for t in (j - 1, j, j + 1) if 0 <= t < len(a) and a[t] - bp <= pos <= b[t] + bp]
    if not hits:
        return False, "", False
    return True, ",".join(sorted({str(t_[t]) for t in hits})), bool(any(p_[t] for t in hits))


def near_interval(idx, c, s, pos, bp):
    return polyasite_hit(idx, c, s, pos, bp)[0]


def verdict(n, frac_bc, frac_long, frac_oligo, tract_end, cfg):
    if n < cfg["MIN_MOL"] or frac_bc < 0.5:
        return "low_information"
    if tract_end:
        if frac_long <= 0.08:
            return "internal_priming"
        if frac_long >= 0.15:
            return "real_with_IP_mixture" if frac_oligo >= 0.4 else "supported"
        return "ambiguous"
    if frac_long >= 0.15:
        return "supported"
    if frac_long <= 0.05 and frac_oligo >= 0.6:
        return "oligo_only_no_tract"
    return "ambiguous"


def aggregate_contig(args):
    cfg, contig, pdb, pas, models_by_run = args
    p = os.path.join(cfg["OUT_DIR"], "parsed", f"{contig}.npz")
    if not os.path.exists(p):
        return contig, {}
    with np.load(p, allow_pickle=True) as zf:   # materialise once: NpzFile decompresses on every z[key] access
        z = {k: zf[k] for k in zf.files}
    fa = pysam.FastaFile(cfg["FASTA"])
    L = fa.get_reference_length(contig)
    G = fa.fetch(contig).upper()
    zpath = cfg["ZONES"].format(contig=contig)
    zones = pd.read_csv(zpath, sep="\t", usecols=["strand", "mode_pos", "site_class", "n_mol"]) \
        if os.path.exists(zpath) else pd.DataFrame(columns=["strand", "mode_pos", "site_class", "n_mol"])
    zidx = {s: g.sort_values("mode_pos") for s, g in zones.groupby("strand")}
    tot_all = z["nt"].astype(np.int64) + z["absorbed"]
    lo, hi = cfg["OLIGO_DT"] - cfg["OLIGO_TOL"], cfg["OLIGO_DT"] + cfg["OLIGO_TOL"]
    out = {}
    for r in cfg["RUNS"]:
        mi = z[f"m_{r}"]
        names = z[f"names_{r}"]
        meta = models_by_run[r]
        rows = []
        ok = mi >= 0
        if not ok.any():
            out[r] = pd.DataFrame()
            continue
        order = np.argsort(mi[ok], kind="stable")
        sel = np.nonzero(ok)[0][order]
        mids = mi[sel]
        bounds = np.searchsorted(mids, np.arange(len(names) + 1))
        for k, name in enumerate(names):
            s0, s1 = bounds[k], bounds[k + 1]
            if s1 <= s0:
                continue
            ii = sel[s0:s1]
            e = z["end3"][ii]
            strand = "-" if int(np.bincount(z["strand"][ii]).argmax()) == 1 else "+"
            vals, cnt = np.unique(e, return_counts=True)
            mode = int(vals[np.argmax(cnt)])
            nt = z["nt"][ii].astype(np.int64)
            tot = tot_all[ii]
            n = len(ii)
            up, dn = sense_context(G, L, mode, strand, 100, 60)
            up_tract = tract_ending_at(up, cfg["TRACT_NONA_FRAC"], cfg["TRACT_MAX_LEN"])
            dn_tract = tract_ending_at(dn[:80][::-1], cfg["TRACT_NONA_FRAC"], cfg["TRACT_MAX_LEN"])
            win = up[-20:] + dn[:20]
            asnr = int(any(len(m_.group(1)) >= 10 for m_ in re.finditer(r"(?=(A+(?:[CGT]A+)?))", win)))
            pw = up[-40:-4]
            pas_rank = next((i for i, v in enumerate(cfg["PAS_VARIANTS"]) if v in pw), len(cfg["PAS_VARIANTS"]))
            dnw = dn[:cfg["DN_PCTA_WINDOW"]]
            dn_pcta = round(dnw.count("A") / len(dnw), 3) if len(dnw) == cfg["DN_PCTA_WINDOW"] else np.nan
            pas_hit, pas_types, pas_hex = polyasite_hit(pas, contig, strand, mode, cfg["EXT_BP"])
            frac_bc = float(z["bc"][ii].mean())
            frac_long = float((nt >= cfg["LONG_NT"]).mean())
            frac_oligo = float(((tot >= lo) & (tot <= hi)).mean())
            tract_end = max(up_tract, dn_tract) >= cfg["TRACT_MIN"] or asnr == 1
            zg = zidx.get(strand)
            zcls, zdist = "", np.nan
            if zg is not None and len(zg):
                j = int(np.argmin(np.abs(zg.mode_pos.values - mode)))
                zdist = abs(int(zg.mode_pos.values[j]) - mode)
                if zdist <= cfg["ZONE_BP"]:
                    zcls = zg.site_class.values[j]
            md = meta.get(name, {})
            named_end = md.get("end") if strand == "+" else md.get("start")
            rows.append(dict(
                run=r, model_id=name, contig=contig, strand=strand, n_mol=n,
                category=md.get("category", ""), structural_category=md.get("structural_category", ""),
                gene_name=md.get("gene_name", ""), parent_transcript=md.get("parent_transcript", ""),
                named_end=named_end, mode_end=mode,
                mode_share=round(float(cnt.max() / n), 4), end_iqr=int(np.percentile(e, 75) - np.percentile(e, 25)),
                frac_bc=round(frac_bc, 4), nt_med=float(np.median(nt)), frac_long=round(frac_long, 4),
                frac_oligo=round(frac_oligo, 4), tot_med=float(np.median(tot)),
                up_tract=up_tract, dn_tract=dn_tract, asnr10_pm20=asnr, pas_rank=pas_rank,
                polyadb_strong=int(near_point(pdb, contig, strand, mode, cfg["EXT_BP"])),
                polyasite=int(pas_hit), polyasite_types=pas_types, polyasite_pas_hexamer=int(pas_hex),
                dn20_pctA=dn_pcta,
                pooled_zone_class=zcls, pooled_zone_dist=zdist,
                verdict=verdict(n, frac_bc, frac_long, frac_oligo, tract_end, cfg)))
        out[r] = pd.DataFrame(rows)
    return contig, out


def load_models_meta(cfg):
    meta = {}
    for r, d in cfg["RUNS"].items():
        m = pd.read_csv(run_file(d, cfg["SAMPLE"], ".models.tsv"), sep="\t", low_memory=False,
                        usecols=lambda c: c in ("model_id", "contig", "start", "end", "category",
                                                "structural_category", "gene_name", "parent_transcript"))
        meta[r] = {c: {row.model_id: row._asdict() for row in g.itertuples(index=False)}
                   for c, g in m.groupby("contig")}
    return meta


def stage_aggregate(cfg):
    pdb, pas = load_polyadb_strong(cfg), load_polyasite(cfg)
    meta = load_models_meta(cfg)
    frames = defaultdict(list)
    jobs = [(cfg, c, {k: v for k, v in pdb.items() if k[0] == c}, {k: v for k, v in pas.items() if k[0] == c},
             {r: meta[r].get(c, {}) for r in meta}) for c in cfg["CONTIGS"]]
    with ProcessPoolExecutor(max_workers=cfg["WORKERS"]) as ex:
        for c, out in ex.map(aggregate_contig, jobs):
            for r, df in out.items():
                frames[r].append(df)
            log(f"[aggregate] {c} done")
    for r, fl in frames.items():
        df = pd.concat([f for f in fl if len(f)], ignore_index=True)
        df.to_csv(os.path.join(cfg["OUT_DIR"], f"models_eval_{r}.tsv.gz"), sep="\t", index=False)
        log(f"[aggregate] {r}: {len(df):,} models, {df.n_mol.sum():,} molecules")


# ------------------------------------------------------------------ stage: compare -------------
def stage_compare(cfg):
    od = cfg["OUT_DIR"]
    ev = {r: pd.read_csv(os.path.join(od, f"models_eval_{r}.tsv.gz"), sep="\t", low_memory=False)
          for r in cfg["RUNS"]}
    order = ["supported", "real_with_IP_mixture", "ambiguous", "oligo_only_no_tract", "internal_priming",
             "low_information"]
    lines = [f"# 3' end evaluation: {cfg['SAMPLE']} flightcollapse 0.6.3 default vs no-3'-collapse\n"]

    # 1. verdict composition per run
    comp = []
    for r, df in ev.items():
        g = df.groupby("verdict").agg(models=("model_id", "size"), molecules=("n_mol", "sum"))
        g["model_share"] = g.models / g.models.sum()
        g["molecule_share"] = g.molecules / g.molecules.sum()
        g = g.reindex(order).fillna(0)
        g["run"] = r
        comp.append(g.reset_index())
    comp = pd.concat(comp)
    comp.to_csv(os.path.join(od, "verdict_by_run.tsv"), sep="\t", index=False)
    lines.append("## Verdict of model ends, by run\n")
    lines.append(md(comp.round(4), index=False) + "\n")

    # 2. verdict x category per run
    for r, df in ev.items():
        t = pd.crosstab(df.category, df.verdict, values=df.n_mol, aggfunc="sum").fillna(0).astype(int)
        t = t.reindex(columns=[c for c in order if c in t.columns])
        t.to_csv(os.path.join(od, f"verdict_by_category_{r}.tsv"), sep="\t")
        lines.append(f"## Molecules by FC category x verdict ({r})\n")
        lines.append(md(t) + "\n")

    # 3. read-level join: which no3p end verdicts were merged into each default model
    runs = list(cfg["RUNS"])
    if "default" in runs and "no3p" in runs:
        vmap_no3p = dict(zip(ev["no3p"].model_id, ev["no3p"].verdict))
        vmap_def = dict(zip(ev["default"].model_id, ev["default"].verdict))
        pair_counts = defaultdict(int)
        for p in sorted(glob.glob(os.path.join(od, "parsed", "*.npz"))):
            z = np.load(p, allow_pickle=True)
            a, b = z["m_default"], z["m_no3p"]
            na, nb = z["names_default"], z["names_no3p"]
            ok = (a >= 0) & (b >= 0)
            if not ok.any():
                continue
            pairs, cnt = np.unique(np.stack([a[ok], b[ok]], 1), axis=0, return_counts=True)
            for (i, j), c in zip(pairs, cnt):
                pair_counts[(na[i], nb[j])] += int(c)
        pc = pd.DataFrame([(d, n, c) for (d, n), c in pair_counts.items()],
                          columns=["default_model", "no3p_model", "molecules"])
        pc["default_verdict"] = pc.default_model.map(vmap_def)
        pc["no3p_verdict"] = pc.no3p_model.map(vmap_no3p)
        pc.to_csv(os.path.join(od, "read_join_default_vs_no3p.tsv.gz"), sep="\t", index=False)
        flow = pc.groupby(["no3p_verdict", "default_verdict"]).molecules.sum().unstack(fill_value=0)
        flow = flow.reindex(index=[c for c in order if c in flow.index], columns=[c for c in order if c in flow.columns])
        flow.to_csv(os.path.join(od, "molecule_flow_no3p_to_default.tsv"), sep="\t")
        lines.append("## Molecule flow: verdict of the no-collapse end -> verdict of the default model it ended up in\n")
        lines.append(md(flow) + "\n")
        # default models whose mass partly came from internal-priming ends
        dm = pc.groupby("default_model").apply(lambda d: pd.Series(dict(
            molecules=d.molecules.sum(),
            from_ip=d.molecules[d.no3p_verdict == "internal_priming"].sum(),
            from_supported=d.molecules[d.no3p_verdict.isin(["supported", "real_with_IP_mixture"])].sum(),
            n_no3p_models=d.no3p_model.nunique())), include_groups=False).reset_index()
        dm["frac_from_ip"] = dm.from_ip / dm.molecules
        dm = dm.merge(ev["default"][["model_id", "category", "gene_name", "verdict", "mode_end"]],
                      left_on="default_model", right_on="model_id", how="left")
        dm.to_csv(os.path.join(od, "default_models_ip_contamination.tsv.gz"), sep="\t", index=False)
        sup = dm[dm.verdict.isin(["supported", "real_with_IP_mixture"])]
        lines.append("## Default models judged supported: how much of their mass came from internal-priming ends\n")
        bins = pd.cut(sup.frac_from_ip, [-0.001, 0, 0.05, 0.2, 0.5, 1.0])
        t = sup.groupby(bins, observed=True).agg(models=("default_model", "size"), molecules=("molecules", "sum"))
        lines.append(md(t) + "\n")
        top = dm.sort_values("from_ip", ascending=False).head(30)
        lines.append("## Top default models by molecules drawn from internal-priming ends\n")
        lines.append(md(top[["default_model", "gene_name", "category", "verdict", "molecules", "from_ip",
                             "frac_from_ip", "n_no3p_models"]], index=False) + "\n")
        # real-tail molecules moved onto a model whose end is internal priming
        bad = pc[(pc.no3p_verdict.isin(["supported", "real_with_IP_mixture"])) & (pc.default_verdict == "internal_priming")]
        lines.append(f"## Real-tail ends folded into a default model that ends at internal priming\n\n"
                     f"{bad.molecules.sum():,} molecules from {bad.no3p_model.nunique():,} no-collapse models "
                     f"into {bad.default_model.nunique():,} default models.\n")

    # 4. no-collapse run: end variants per chain (models sharing parent transcript + gene)
    n3 = ev.get("no3p")
    if n3 is not None and len(n3):
        key = n3.parent_transcript.fillna("") + "|" + n3.gene_name.fillna("")
        g = n3.assign(key=key).groupby("key")
        per = g.agg(n_ends=("model_id", "size"), molecules=("n_mol", "sum"),
                    n_ip=("verdict", lambda v: (v == "internal_priming").sum()),
                    n_sup=("verdict", lambda v: v.isin(["supported", "real_with_IP_mixture"]).sum()))
        per.to_csv(os.path.join(od, "no3p_end_variants_per_parent.tsv.gz"), sep="\t")
        lines.append("## No-collapse run: 3'-end models per parent transcript\n")
        lines.append(md(per.n_ends.clip(upper=6).value_counts().sort_index().rename("parents").to_frame()) + "\n")
    with open(os.path.join(od, "SUMMARY.md"), "w") as fh:
        fh.write("\n".join(lines))
    log(f"[compare] wrote {od}/SUMMARY.md")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["split", "parse", "aggregate", "compare", "all"])
    ap.add_argument("--preset", choices=list(PRESETS), default="BD176c")
    ap.add_argument("--workers", type=int)
    ap.add_argument("--contigs", nargs="*")
    ap.add_argument("--sample", help="run prefix (overrides the preset)")
    ap.add_argument("--default-dir", help="production flightcollapse run directory")
    ap.add_argument("--no3p-dir", help="no-3'-collapse run directory")
    ap.add_argument("--out-dir")
    a = ap.parse_args()
    cfg = dict(CONFIG)
    cfg.update(PRESETS[a.preset])
    if a.sample:
        cfg["SAMPLE"] = a.sample
    if a.default_dir or a.no3p_dir:
        if not (a.default_dir and a.no3p_dir):
            sys.exit("--default-dir and --no3p-dir go together")
        cfg["RUNS"] = {"default": a.default_dir, "no3p": a.no3p_dir}
    if a.out_dir:
        cfg["OUT_DIR"] = a.out_dir
    if a.preset == "persample" and not (a.sample and a.default_dir and a.out_dir):
        sys.exit("--preset persample needs --sample, --default-dir, --no3p-dir and --out-dir")
    if a.workers:
        cfg["WORKERS"] = a.workers
    if a.contigs:
        cfg["CONTIGS"] = a.contigs
    os.makedirs(cfg["OUT_DIR"], exist_ok=True)
    for r, d in cfg["RUNS"].items():
        if not os.path.isdir(d):
            sys.exit(f"run directory for '{r}' not found: {d}")
        if r == "no3p" and not os.path.exists(os.path.join(d, ".done")):
            print(f"warning: {d} has no .done marker -- is the no-collapse run finished?", flush=True)
    if a.stage in ("split", "all"):
        stage_split(cfg)
    if a.stage in ("parse", "all"):
        stage_parse(cfg)
    if a.stage in ("aggregate", "all"):
        stage_aggregate(cfg)
    if a.stage in ("compare", "all"):
        stage_compare(cfg)
    log("done")


if __name__ == "__main__":
    main()
