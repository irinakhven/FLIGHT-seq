#!/usr/bin/env python3
"""
isoform_read_structure.py
=========================
Read-level check of the strongest exclusive isoform pairs: which isoform is
which, and are the 5'-end differences real alternative TSS/promoters or
5'-truncated molecules being assigned to a shorter model?

For each gene in PAIRS (isoform A vs B, from the co-occurrence results):

  structure  GENCODE models of A and B: transcript name, tags, biotype, TSS,
             first exon, CDS start, introns unique to each, and how B's 5' end
             relates to A (unique first exon / TSS inside an A intron / TSS
             inside an A exon, i.e. indistinguishable from a truncated A read).
  reads      every read in the locus from the per-sample BAMs, split at
             N (and D >= MIN_GAP, so XBP1's 26-nt IRE1 'intron' counts),
             tested for compatibility with every GENCODE transcript of the
             gene (intron chain match +- JUNCTION_TOL, no unannotated sequence
             beyond the 5' end). Classes: A_only, B_only, both, neither.
  5' ends    where reads start relative to each annotated TSS. A real TSS
             gives a pile-up of 5' ends at the TSS; truncation gives 5' ends
             spread through the body. TSS enrichment = 5'-end density in
             +-TSS_WIN bp / density over the transcript body.
  verdict    'internal difference' (5' truncation cannot create it),
             'alt TSS supported' (unique-sequence reads or a clear 5' pile-up),
             or 'truncation-like' (B indistinguishable from truncated A and no
             5' pile-up at B's TSS).

Outputs (OUT_DIR): pair_summary.tsv, per_sample_counts.tsv, <GENE>.json (for
the artifact: models, 5'-end histograms, a sample of reads), <GENE>_reads.png
and read_structure.pdf (IGV-like views, editable text).

Edit CONFIG and run:  python isoform_read_structure.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import re
import glob
import gzip
import json
import time

import numpy as np
import pandas as pd

ATLAS = f"{_FLIGHTSEQ_DATA}/oranoids_matrices/gencode_as_pipeline/atlas/n12_b05eb43a"
CONFIG = {
    "GTF": f"{_FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf",
    "BAM_ROOT": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2",
    "BAMS": "auto",                    # "auto" or {sample: bam_path}
    "BAM_DIR_PRIORITY": ["aligned_merged", "aligned", "aligned_reseq"],  # when a sample has several BAMs
    "SAMPLES": ["BD45", "BD46", "BD67", "BD70", "BD117c", "BD132", "BD154", "BD166b",
                "BD174a", "BD176c", "BD178b", "BD180c"],
    "OUT_DIR": os.path.join(ATLAS, "read_structure"),

    # gene: (isoform A, isoform B); A = first isoform of the exclusive pair
    "PAIRS": {
        "LDHA": ("ENST00000422447", "ENST00000379412"),
        "XBP1": ("ENST00000216037", "ENST00000344347"),
        "UNG": ("ENST00000336865", "ENST00000242576"),
        "DUT": ("ENST00000331200", "ENST00000455976"),
        "MCM7": ("ENST00000303887", "ENST00000425308"),
        "PCNA": ("ENST00000379143", "ENST00000379160"),
        "CENPS": ("ENST00000477755", "ENST00000309048"),
        "OTX2": ("ENST00000339475", "ENST00000408990"),
    },
    "FLANK": 2000,
    "MIN_MAPQ": 1,
    "STRAND_FILTER": True,             # keep reads aligned in the gene's orientation (oriented FLNC reads)
    "MAX_READS_PER_BAM": 5000,         # reservoir sample per gene per BAM
    "MIN_GAP": 20,                     # N or D >= this splits blocks (treated as an intron)
    "JUNCTION_TOL": 5,
    "END_SLACK_5": 30,                 # read may start <= this many bp upstream of a model's 5' end
    "END_SLACK_3": 500,
    "TSS_WIN": 50,
    "MIN_TX_READS_SHOW": 20,           # other transcripts drawn if >= this many compatible reads
    "N_READS_DRAW": 60,                # per class in the read panel
    "HIST_BIN": 10,
    "SEED": 0,
}

PRIMARY = {f"chr{i}" for i in list(range(1, 23)) + ["X", "Y", "M"]}


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def sv(x):
    return re.sub(r"\.\d+(_PAR_Y)?$", "", str(x))


# -----------------------------------------------------------------------------
# annotation
# -----------------------------------------------------------------------------
def read_models(gtf, gene_names):
    rx = re.compile(r'(\S+) "([^"]*)"')
    want = set(gene_names)
    tx = {}
    op = gzip.open if gtf.endswith(".gz") else open
    log(f"reading models for {sorted(want)} from {os.path.basename(gtf)}")
    with op(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9 or f[0] not in PRIMARY or f[2] not in ("transcript", "exon", "CDS", "start_codon"):
                continue
            if not any(f'gene_name "{g}";' in f[8] for g in want):
                continue
            att = rx.findall(f[8])
            d = dict(att)
            if d.get("gene_name") not in want:
                continue
            t = sv(d["transcript_id"])
            r = tx.setdefault(t, dict(id=d["transcript_id"], tid=t, gene=d["gene_name"], gene_id=d["gene_id"],
                                      chrom=f[0], strand=f[6], exons=[], cds=[], start_codon=None,
                                      name=d.get("transcript_name", ""), biotype=d.get("transcript_type", ""),
                                      tags=[], tsl=d.get("transcript_support_level", "")))
            s, e = int(f[3]) - 1, int(f[4])          # 0-based half-open
            if f[2] == "transcript":
                r["tags"] = [v for k, v in att if k == "tag"]
            elif f[2] == "exon":
                r["exons"].append((s, e))
            elif f[2] == "CDS":
                r["cds"].append((s, e))
            elif f[2] == "start_codon":
                pos = s if f[6] == "+" else e - 1
                r["start_codon"] = pos if r["start_codon"] is None else (
                    min(r["start_codon"], pos) if f[6] == "+" else max(r["start_codon"], pos))
    for r in tx.values():
        r["exons"].sort()
        r["cds"].sort()
        r["introns"] = [(r["exons"][i][1], r["exons"][i + 1][0]) for i in range(len(r["exons"]) - 1)]
        r["tss"] = r["exons"][0][0] if r["strand"] == "+" else r["exons"][-1][1] - 1
        r["tes"] = r["exons"][-1][1] - 1 if r["strand"] == "+" else r["exons"][0][0]
        r["length"] = sum(e - s for s, e in r["exons"])
        r["cds_len"] = sum(e - s for s, e in r["cds"])
    log(f"  {len(tx)} transcripts")
    return tx


def five_prime_exon(t):
    return t["exons"][0] if t["strand"] == "+" else t["exons"][-1]


def relation_5p(a, b):
    """How b's 5' end relates to a's structure."""
    fe = five_prime_exon(b)
    tss = b["tss"]
    if abs(tss - a["tss"]) <= 10:
        return "same_TSS"
    in_exon = any(s <= tss < e for s, e in a["exons"])
    ov = any(min(e, fe[1]) > max(s, fe[0]) for s, e in a["exons"])
    lo, hi = a["exons"][0][0], a["exons"][-1][1]
    if not (lo <= tss < hi):
        return "TSS_outside_A_span"
    if not ov:
        return "unique_first_exon"
    if in_exon:
        return "TSS_inside_A_exon"
    return "TSS_in_A_intron"


def describe_pair(a, b, tol):
    def uniq(x, y):
        return [i for i in x["introns"] if not any(abs(i[0] - j[0]) <= tol and abs(i[1] - j[1]) <= tol
                                                   for j in y["introns"])]
    ua, ub = uniq(a, b), uniq(b, a)
    sgn = 1 if a["strand"] == "+" else -1
    plus = sgn > 0

    def tx_order(t):
        return list(t["introns"]) if plus else list(reversed(t["introns"]))

    def same(i, j):
        return abs(i[0] - j[0]) <= tol and abs(i[1] - j[1]) <= tol
    ia_, ib_ = tx_order(a), tx_order(b)
    k = 0                                   # common 3' suffix of the intron chains
    while k < min(len(ia_), len(ib_)) and same(ia_[-1 - k], ib_[-1 - k]):
        k += 1
    tss_differ = abs(a["tss"] - b["tss"]) > 10
    five_only = False
    if k > 0 and tss_differ:
        x, y_pref = (b, ia_[:len(ia_) - k]) if sgn * (b["tss"] - a["tss"]) > 0 else (a, ib_[:len(ib_) - k])
        # the upstream-starting model's extra introns must begin upstream of the other's TSS
        five_only = all((i[0] < x["tss"]) if plus else (i[1] - 1 > x["tss"]) for i in y_pref)
    internal = not five_only and bool(ua or ub)
    return dict(
        unique_introns_A=";".join(f"{s}-{e}({e - s}nt)" for s, e in ua),
        unique_introns_B=";".join(f"{s}-{e}({e - s}nt)" for s, e in ub),
        tss_distance_B_minus_A=int(sgn * (b["tss"] - a["tss"])),
        B_5p_relation_to_A=relation_5p(a, b),
        A_5p_relation_to_B=relation_5p(b, a),
        difference_type="internal" if internal else ("5prime_only" if (ua or ub or abs(a["tss"] - b["tss"]) > 10)
                                                      else "3prime_or_ends_only"),
    )


# -----------------------------------------------------------------------------
# BAMs
# -----------------------------------------------------------------------------
def find_bams(cfg):
    if isinstance(cfg["BAMS"], dict):
        return cfg["BAMS"]
    log(f"searching BAMs under {cfg['BAM_ROOT']}")
    paths = [p for p in glob.glob(os.path.join(cfg["BAM_ROOT"], "**", "*.bam"), recursive=True)
             if os.path.exists(p + ".bai") or os.path.exists(p + ".csi")
             or os.path.exists(p[:-4] + ".bai")]
    chosen = {}
    for s in cfg["SAMPLES"]:
        rx = re.compile(rf"(?<![A-Za-z0-9]){re.escape(s)}(?![A-Za-z0-9])")
        cand = [p for p in paths if rx.search(os.path.basename(p)) or rx.search(os.path.basename(os.path.dirname(p)))]
        if not cand:
            continue

        def key(p):
            parts = p.split(os.sep)
            pr = min([cfg["BAM_DIR_PRIORITY"].index(x) for x in parts if x in cfg["BAM_DIR_PRIORITY"]] or [99])
            return (pr, -os.path.getsize(p))
        chosen[s] = sorted(cand, key=key)[0]
    log(f"  {len(paths)} indexed BAMs found; using {len(chosen)}/{len(cfg['SAMPLES'])} samples:")
    for s, p in chosen.items():
        log(f"    {s}: {p}")
    if not chosen:
        raise FileNotFoundError("no indexed BAM matched the sample IDs; set CONFIG['BAMS'] = {sample: path}. "
                                f"First BAMs seen: {paths[:20]}")
    return chosen


def read_blocks(rd, min_gap):
    blocks, pos, start = [], rd.reference_start, rd.reference_start
    for op, ln in rd.cigartuples:
        if op in (0, 7, 8):
            pos += ln
        elif op == 2:
            if ln >= min_gap:
                blocks.append((start, pos))
                pos += ln
                start = pos
            else:
                pos += ln
        elif op == 3:
            blocks.append((start, pos))
            pos += ln
            start = pos
    blocks.append((start, pos))
    return [b for b in blocks if b[1] > b[0]]


def compatible(blocks, t, cfg):
    tol = cfg["JUNCTION_TOL"]
    rint = [(blocks[i][1], blocks[i + 1][0]) for i in range(len(blocks) - 1)]
    ex, ti = t["exons"], t["introns"]
    plus = t["strand"] == "+"
    s5 = cfg["END_SLACK_5"]
    s3 = cfg["END_SLACK_3"]
    lo_slack, hi_slack = (s5, s3) if plus else (s3, s5)
    if not rint:
        b = blocks[0]
        return any(b[0] >= s - (lo_slack if k == 0 else 0) and b[1] <= e + (hi_slack if k == len(ex) - 1 else 0)
                   for k, (s, e) in enumerate(ex))
    for k in range(len(ti) - len(rint) + 1):
        if all(abs(rint[m][0] - ti[k + m][0]) <= tol and abs(rint[m][1] - ti[k + m][1]) <= tol
               for m in range(len(rint))):
            first_ex, last_ex = ex[k], ex[k + len(rint)]
            lo = first_ex[0] - (lo_slack if k == 0 else 0)
            hi = last_ex[1] + (hi_slack if k + len(rint) == len(ex) - 1 else 0)
            return blocks[0][0] >= lo and blocks[-1][1] <= hi
    return False


def collect_reads(bams, chrom, lo, hi, strand, cfg, rng):
    import pysam
    out, anti, per_sample = [], 0, {}
    for s, p in bams.items():
        with pysam.AlignmentFile(p) as bf:
            c = chrom if chrom in bf.references else chrom.replace("chr", "")
            if c not in bf.references:
                continue
            res, seen = [], 0
            for rd in bf.fetch(c, lo, hi):
                if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.mapping_quality < cfg["MIN_MAPQ"]:
                    continue
                if cfg["STRAND_FILTER"] and ((rd.is_reverse and strand == "+") or
                                             (not rd.is_reverse and strand == "-")):
                    anti += 1
                    continue
                seen += 1
                item = (s, read_blocks(rd, cfg["MIN_GAP"]))
                if len(res) < cfg["MAX_READS_PER_BAM"]:
                    res.append(item)
                else:
                    j = rng.integers(0, seen)
                    if j < cfg["MAX_READS_PER_BAM"]:
                        res[j] = item
            per_sample[s] = seen
            out.extend(res)
    return out, anti, per_sample


# -----------------------------------------------------------------------------
def analyse_gene(gene, pair, models, bams, cfg, rng):
    txs = {k: v for k, v in models.items() if v["gene"] == gene}
    a_id, b_id = sv(pair[0]), sv(pair[1])
    if a_id not in txs or b_id not in txs:
        log(f"  {gene}: pair transcripts not in GTF ({a_id in txs}, {b_id in txs})")
        return None
    gid = txs[a_id]["gene_id"]
    txs = {k: v for k, v in txs.items() if v["gene_id"] == gid}
    A, B = txs[a_id], txs[b_id]
    chrom, strand = A["chrom"], A["strand"]
    lo = min(t["exons"][0][0] for t in txs.values()) - cfg["FLANK"]
    hi = max(t["exons"][-1][1] for t in txs.values()) + cfg["FLANK"]
    reads, anti, per_sample = collect_reads(bams, chrom, max(0, lo), hi, strand, cfg, rng)
    tot_seen = anti + sum(per_sample.values())
    if tot_seen and anti / tot_seen > 0.4:
        log(f"  WARNING {gene}: {anti / tot_seen:.0%} of reads antisense to the gene -- if the BAM "
            "reads are not strand-oriented, set STRAND_FILTER = False")
    ids = list(txs)
    comp = np.array([[compatible(bl, txs[t], cfg) for t in ids] for _, bl in reads], bool) \
        if reads else np.zeros((0, len(ids)), bool)
    ia, ib = ids.index(a_id), ids.index(b_id)
    ca, cb = comp[:, ia], comp[:, ib]
    cls = np.where(ca & ~cb, "A_only", np.where(cb & ~ca, "B_only", np.where(ca & cb, "both", "neither")))
    p5 = np.array([bl[0][0] if strand == "+" else bl[-1][1] - 1 for _, bl in reads]) if reads else np.zeros(0)
    sgn = 1 if strand == "+" else -1
    w = cfg["TSS_WIN"]

    def tss_stats(t, mask):
        if mask.sum() == 0:
            return 0, np.nan, np.nan
        d = sgn * (p5[mask] - t["tss"])
        inwin = (np.abs(d) <= w).sum()
        body = t["length"]
        frac = inwin / mask.sum()
        dens_win = inwin / (2 * w + 1)
        dens_body = max(mask.sum() - inwin, 1) / max(body - w, 1)
        return int(inwin), float(frac), float(dens_win / dens_body)
    d = describe_pair(A, B, cfg["JUNCTION_TOL"])
    nA, fA, eA = tss_stats(A, ca)
    nB, fB, eB = tss_stats(B, cb)
    nBo = int((cls == "B_only").sum())
    nAo = int((cls == "A_only").sum())
    nboth = int((cls == "both").sum())
    # verdict for the 5' end of whichever model starts downstream
    if d["difference_type"] == "internal":
        verdict = "internal difference (not explainable by 5' truncation)"
    else:
        down, other = (B, A) if d["tss_distance_B_minus_A"] > 0 else (A, B)
        lab = "B" if down is B else "A"
        rel = d["B_5p_relation_to_A"] if lab == "B" else d["A_5p_relation_to_B"]
        n_only = nBo if lab == "B" else nAo
        frac_win, enr = (fB, eB) if lab == "B" else (fA, eA)
        n_comp = int(cb.sum()) if lab == "B" else int(ca.sum())
        uniq_ok = rel in ("unique_first_exon", "TSS_in_A_intron") and n_only >= max(10, 0.2 * n_comp)
        pile_ok = (enr >= 5) and (frac_win >= 0.2)
        if uniq_ok:
            verdict = f"alt TSS supported ({lab}: {n_only} reads with sequence unique to its 5' end)"
        elif pile_ok:
            verdict = f"alt TSS supported ({lab}: 5'-end pile-up at its TSS, {enr:.0f}x body density)"
        elif rel == "TSS_inside_A_exon" or n_only < 10:
            verdict = (f"truncation-like ({lab} starts inside the other model; "
                       f"5' pile-up only {enr:.1f}x body, {frac_win:.0%} of its reads)")
        else:
            verdict = f"weak/unclear ({lab}: {n_only} unique reads, 5' pile-up {enr:.1f}x)"
    tagstr = lambda t: ",".join(x for x in t["tags"] if x in ("MANE_Select", "Ensembl_canonical", "basic"))
    row = dict(gene=gene, chrom=chrom, strand=strand,
               A=A["id"], A_name=A["name"], A_biotype=A["biotype"], A_tags=tagstr(A), A_exons=len(A["exons"]),
               A_length=A["length"], A_cds_nt=A["cds_len"], A_tss=A["tss"] + 1, A_start_codon=(A["start_codon"] or -1) + 1,
               B=B["id"], B_name=B["name"], B_biotype=B["biotype"], B_tags=tagstr(B), B_exons=len(B["exons"]),
               B_length=B["length"], B_cds_nt=B["cds_len"], B_tss=B["tss"] + 1, B_start_codon=(B["start_codon"] or -1) + 1,
               **d, reads_total=len(reads), reads_antisense_skipped=anti,
               reads_A_only=nAo, reads_B_only=nBo, reads_both=nboth, reads_neither=int((cls == "neither").sum()),
               A_reads_5p_in_TSS_window=nA, A_frac_5p_in_TSS_window=fA, A_TSS_enrichment=eA,
               B_reads_5p_in_TSS_window=nB, B_frac_5p_in_TSS_window=fB, B_TSS_enrichment=eB,
               verdict=verdict)
    samp = pd.DataFrame({"sample": [s for s, _ in reads], "cls": cls}) if reads else pd.DataFrame(columns=["sample", "cls"])
    ps = samp.groupby(["sample", "cls"]).size().unstack(fill_value=0).reset_index()
    ps.insert(0, "gene", gene)

    # artifact JSON
    ncomp = comp.sum(0)
    show = [t for k, t in enumerate(ids) if t in (a_id, b_id) or ncomp[k] >= cfg["MIN_TX_READS_SHOW"]]
    show = sorted(show, key=lambda t: (t not in (a_id, b_id), -ncomp[ids.index(t)]))[:10]
    hb = cfg["HIST_BIN"]
    edges = np.arange(lo, hi + hb, hb)
    hist = {k: np.histogram(p5[cls == k], edges)[0].tolist() for k in ("A_only", "B_only", "both")}
    draw = []
    for k in ("A_only", "B_only", "both"):
        ix = np.where(cls == k)[0]
        if len(ix):
            ix = rng.choice(ix, min(cfg["N_READS_DRAW"], len(ix)), replace=False)
            ix = ix[np.argsort(p5[ix] * sgn)]
            draw += [dict(cls=k, blocks=[list(map(int, b)) for b in reads[i][1]]) for i in ix]
    js = dict(gene=gene, chrom=chrom, strand=strand, start=int(lo), end=int(hi), hist_bin=hb,
              hist_start=int(lo), hist=hist, A=A["id"], B=B["id"], summary=row,
              transcripts=[dict(id=txs[t]["id"], name=txs[t]["name"], biotype=txs[t]["biotype"],
                                tags=tagstr(txs[t]), exons=txs[t]["exons"], cds=txs[t]["cds"],
                                tss=txs[t]["tss"], role="A" if t == a_id else "B" if t == b_id else "other",
                                compatible_reads=int(ncomp[ids.index(t)])) for t in show],
              reads=draw)
    log(f"  {gene}: {len(reads)} reads | A_only {nAo}, B_only {nBo}, both {nboth} | {d['difference_type']}, "
        f"B 5' {d['B_5p_relation_to_A']} | {verdict}")
    return row, ps, js


def plot_gene(js, path_png, pdf):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"A": "#2166ac", "B": "#d6604d", "other": "#999999",
           "A_only": "#2166ac", "B_only": "#d6604d", "both": "#bbbbbb"}
    txs = js["transcripts"]
    reads = js["reads"]
    lo = min(min(e[0] for e in t["exons"]) for t in txs) - 200
    hi = max(max(e[1] for e in t["exons"]) for t in txs) + 200
    h = [len(txs) * 0.28 + 0.4, 1.0, max(1.2, len(reads) * 0.022)]
    fig, axs = plt.subplots(3, 1, figsize=(9, sum(h) + 0.8), sharex=True,
                            gridspec_kw=dict(height_ratios=h))
    ax = axs[0]
    for k, t in enumerate(txs):
        y = len(txs) - k
        ax.plot([t["exons"][0][0], t["exons"][-1][1]], [y, y], c=col[t["role"]], lw=0.8)
        for s, e in t["exons"]:
            ax.add_patch(plt.Rectangle((s, y - 0.12), e - s, 0.24, color=col[t["role"]], lw=0))
        for s, e in t["cds"]:
            ax.add_patch(plt.Rectangle((s, y - 0.22), e - s, 0.44, color=col[t["role"]], lw=0))
        ax.text(lo, y, f"{t['name']} ({t['id'].split('.')[0]}) {t['tags']} n={t['compatible_reads']} ",
                ha="right", va="center", fontsize=6, color=col[t["role"]])
        ax.plot(t["tss"], y + 0.32, marker="v", ms=3, c=col[t["role"]])
    ax.set_ylim(0.4, len(txs) + 0.7)
    ax.set_yticks([])
    ax.set_title(f"{js['gene']} ({js['chrom']}:{js['start']}-{js['end']}, {js['strand']})   "
                 f"{js['summary']['verdict']}", fontsize=8, loc="left")
    ax = axs[1]
    x = js["hist_start"] + np.arange(len(js["hist"]["A_only"])) * js["hist_bin"]
    bottom = np.zeros(len(x))
    for k in ("both", "A_only", "B_only"):
        v = np.array(js["hist"][k])
        ax.bar(x, v, js["hist_bin"], bottom=bottom, color=col[k], lw=0, label=k, align="edge")
        bottom += v
    for t in txs:
        if t["role"] != "other":
            ax.axvline(t["tss"], c=col[t["role"]], lw=0.6, ls="--")
    ax.set_ylabel("read 5' ends", fontsize=7)
    ax.legend(frameon=False, fontsize=6, ncol=3, loc="upper right")
    ax = axs[2]
    for k, r in enumerate(reads):
        bl = r["blocks"]
        ax.plot([bl[0][0], bl[-1][1]], [k, k], c=col[r["cls"]], lw=0.3)
        for s, e in bl:
            ax.add_patch(plt.Rectangle((s, k - 0.35), e - s, 0.7, color=col[r["cls"]], lw=0))
    ax.set_ylim(-1, len(reads))
    ax.set_yticks([])
    ax.set_ylabel("sampled reads", fontsize=7)
    ax.set_xlim(lo, hi)
    if js["strand"] == "-":
        ax.invert_xaxis()
    ax.set_xlabel(f"{js['chrom']} position (transcript 5' -> 3' left to right)")
    fig.tight_layout()
    fig.savefig(path_png, dpi=200)
    pdf.savefig(fig)
    plt.close(fig)


def run(cfg=CONFIG):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 8,
                         "axes.spines.top": False, "axes.spines.right": False})
    t0 = time.time()
    os.makedirs(cfg["OUT_DIR"], exist_ok=True)
    rng = np.random.default_rng(cfg["SEED"])
    bams = find_bams(cfg)
    pd.Series(bams, name="bam").rename_axis("sample").to_csv(os.path.join(cfg["OUT_DIR"], "bams_used.tsv"), sep="\t")
    models = read_models(cfg["GTF"], list(cfg["PAIRS"]))
    rows, pss = [], []
    with PdfPages(os.path.join(cfg["OUT_DIR"], "read_structure.pdf")) as pdf:
        for gene, pair in cfg["PAIRS"].items():
            res = analyse_gene(gene, pair, models, bams, cfg, rng)
            if res is None:
                continue
            row, ps, js = res
            rows.append(row)
            pss.append(ps)
            with open(os.path.join(cfg["OUT_DIR"], f"{gene}.json"), "w") as fh:
                json.dump(js, fh, default=lambda o: o.tolist() if hasattr(o, "tolist") else int(o)
                          if isinstance(o, np.integer) else float(o))
            plot_gene(js, os.path.join(cfg["OUT_DIR"], f"{gene}_reads.png"), pdf)
    pd.DataFrame(rows).to_csv(os.path.join(cfg["OUT_DIR"], "pair_summary.tsv"), sep="\t", index=False)
    if pss:
        pd.concat(pss).fillna(0).to_csv(os.path.join(cfg["OUT_DIR"], "per_sample_counts.tsv"), sep="\t", index=False)
    log(f"done in {time.time() - t0:.0f}s -> {cfg['OUT_DIR']}")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Check transcript structures on the pooled std13 alignment.")
    parser.add_argument("--bam", required=True, help="Indexed, deduplicated pooled std13 BAM")
    parser.add_argument("--gtf", required=True, help="GENCODE v49 annotation")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    run(dict(CONFIG, BAMS={"std13_pooled": args.bam}, GTF=args.gtf, OUT_DIR=args.out, MAX_READS_PER_BAM=1_000_000))
