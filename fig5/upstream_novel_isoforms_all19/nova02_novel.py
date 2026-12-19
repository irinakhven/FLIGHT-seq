"""
nova02_novel.py
===============
Step 2 (all19 splice-chain atlas): novel splice chains, their splicing events, reproducibility by
library and stage, cell-type specificity, stage shifts within cell types.

Novel chain: a chain unit found only by flightcollapse (no GENCODE member with the same intron chain)
whose flightcollapse category is NIC or NNC. Fragments of GENCODE chains (ISM), fusions and
intergenic/genic models are counted in the summary but not analysed as novel splicing.

Counting unit: UMIs of the 51,923 QC'd atlas cells (step 1 pseudobulk), all chains kept.
Replicates: 18 independent libraries; BD180c_ribodepleted (same cDNA as BD180c) is reported but
never counts as a replicate.

Inputs: step 0/1 outputs in OUT_DIR, the chain catalogue metadata, the matrix reason counts, the pooled
junction table (motif, short-read support, lFDR).

Outputs (OUT_DIR):
  novel_chains.tsv            one row per novel chain: events, confidence, per-library and per-stage
                              usage, stage pattern, cell-type specificity, stage shift within cell type
  novel_events.tsv            one row per splicing event of a novel chain vs its closest annotated chain
  novel_junctions.tsv         unannotated junctions of novel chains with motif / short-read support
  gene_novelty.tsv            per gene: novel share and tier per library and stage; stage-reproducible flags
  celltype_psi.tsv.gz         novel chains x cell type: median library PSI and number of libraries
  class_summary.tsv, SUMMARY.md
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
MATRIX_ROOT = ROOT / "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial"
MATRIX_NAME = "organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint"
# ============================== CONFIG ======================================
CONFIG = {
    "OUT_DIR": Path(os.environ.get("OUT_DIR", ROOT / "novel_isoforms_all19")),
    "CHAIN_META": MATRIX_ROOT / "catalogue/organoids_pooled_3endfilt_stagefilt_joint_splice_chains_chain_metadata.tsv",
    "REASON_COUNTS": MATRIX_ROOT / f"matrix/{MATRIX_NAME}_isoform_reason_counts.tsv",
    "ISO_META": MATRIX_ROOT / f"matrix/{MATRIX_NAME}_isoform_metadata.txt",
    "JUNCTIONS": ROOT / "pooled/flightcollapse_063_dedup_no3p/organoids_pooled.junctions.tsv.gz",
    "SAMPLES_TSV": ROOT / "samples.tsv",
    "NOT_REPLICATE": ["BD180c_ribodepleted"],
    "STAGES": ["early", "intermediate", "adult"],
    "STAGE_LABEL": {"early": "w20-21", "intermediate": "w26-32", "adult": "w38"},
    "REPRO_FRAC": 2 / 3,                  # reproducible in a stage: observed in >= ceil(2/3 n) libraries
    "OBS_MIN_UMI": 5, "OBS_MIN_CELLS": 3,  # observed in a library
    "MIN_GENE_UMI": 50,                   # gene expressed in a library (for shares and tiers)
    "DOMINANT_SHARE": 0.5,                # novel-dominant: top chain novel and novel share >= this
    "NON_TARGET": ["Unresolved", "RGC-like", "Vascular"],   # not tested as cell-type targets
    "NOT_IN_OTHERS": ["Unresolved"],                         # left out of the 'other cells' arm
    "CT_MIN_GENE_UMI": 20, "CT_MIN_LIBS": 4, "CT_MIN_BATCHES": 3, "CT_MIN_DPSI": 0.20, "CT_AGREE": 0.80,
    "ST_MIN_LIBS": 2, "ST_MIN_DPSI": 0.20, "ST_AGREE": 0.80,
    "SMALL_SHIFT": 6,                     # alt site shifts <= this (bp) need short-read support
    "MICROEXON": 30,
    "CANONICAL": ["GT-AG", "GC-AG", "AT-AC"],
}
# ============================================================================

import json
import math
import time
import warnings
warnings.filterwarnings("ignore")
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy import sparse

from nova_classify import Annotation, classify_chain, diff_events, introns, parse_structures, pick_reference

NOVEL = ["fc_NIC", "fc_NNC"]


def log(*a):
    print(*a, flush=True)


def T(x):
    """strict truth for values that may be NaN / None / strings"""
    if x is None:
        return False
    if isinstance(x, float) and math.isnan(x):
        return False
    if isinstance(x, str):
        return x.strip().lower() in ("true", "1", "yes")
    return bool(x)


EVENT_PRIORITY = [
    ("exon_inclusion", "novel_exon"), ("alt_first_exon", "novel_junction"), ("alt_last_exon", "novel_junction"),
    ("alt_5ss", "novel_junction"), ("alt_3ss", "novel_junction"), ("exon_skipping", "novel_junction"),
    ("exon_inclusion", "novel_exon_boundaries"), ("complex", "novel_junction"), ("intron_retention", "known_junctions"),
    ("exon_inclusion", "known_exon"), ("exon_skipping", "known_junctions"), ("alt_first_exon", "known_junctions"),
    ("alt_last_exon", "known_junctions"), ("alt_5ss", "known_junctions"), ("alt_3ss", "known_junctions"),
    ("complex", "known_junctions"),
]
EVENT_LABEL = {
    ("exon_inclusion", "novel_exon"): "novel cassette exon",
    ("exon_inclusion", "novel_exon_boundaries"): "cassette exon with new boundaries",
    ("alt_first_exon", "novel_junction"): "novel first exon / TSS",
    ("alt_last_exon", "novel_junction"): "novel last exon",
    ("alt_5ss", "novel_junction"): "novel 5' splice site",
    ("alt_3ss", "novel_junction"): "novel 3' splice site",
    ("exon_skipping", "novel_junction"): "novel exon skipping",
    ("complex", "novel_junction"): "complex, novel junction",
    ("intron_retention", "known_junctions"): "intron retention",
    ("exon_inclusion", "known_exon"): "known exon in a new context",
    ("exon_skipping", "known_junctions"): "known skipping in a new context",
    ("alt_first_exon", "known_junctions"): "alternative first exon (known junction)",
    ("alt_last_exon", "known_junctions"): "alternative last exon (known junction)",
    ("alt_5ss", "known_junctions"): "known 5' site in a new context",
    ("alt_3ss", "known_junctions"): "known 3' site in a new context",
    ("complex", "known_junctions"): "new combination of known junctions",
}


class SpanIndex:
    """annotated chain spans per chrom/strand for overlap queries"""
    def __init__(self, structs, ids):
        by = defaultdict(list)
        for c in ids:
            if c in structs:
                ch_, s_, ex = structs[c]
                by[(ch_, s_)].append((ex[0][0], ex[-1][1], c))
        self.by = {}
        for k, v in by.items():
            v.sort()
            st = np.array([x[0] for x in v]); en = np.array([x[1] for x in v])
            self.by[k] = (st, en, np.maximum.accumulate(en), [x[2] for x in v])

    def overlapping(self, c, s, lo, hi):
        if (c, s) not in self.by:
            return []
        st, en, mx, ids = self.by[(c, s)]
        i = np.searchsorted(st, hi, side="right")
        j = np.searchsorted(mx[:i], lo, side="left")
        return [ids[x] for x in range(j, i) if en[x] >= lo]


def locus_keys(ch, structs):
    """version-less gene id; chains without a gene ('novelGene') are grouped by overlapping locus"""
    key = ch["gene_key"].astype(str).to_numpy().copy()
    novel = np.flatnonzero(np.char.find(key.astype(str), "novelGene") >= 0)
    spans = defaultdict(list)
    for i in novel:
        cid = ch.chain_id.iat[i]
        if cid in structs:
            c, s, ex = structs[cid]
            spans[(c, s)].append((ex[0][0], ex[-1][1], i))
    for (c, s), v in spans.items():
        v.sort()
        cur, end, members = None, -1, []
        def flush():
            if members:
                k = f"novelGene:{c}:{cur}-{end}{s}"
                for m in members:
                    key[m] = k
        for a, b, i in v:
            if a > end:
                flush(); cur, end, members = a, b, [i]
            else:
                end = max(end, b); members.append(i)
        flush()
    return key


def main(cfg=CONFIG):
    t0 = time.time()
    out = cfg["OUT_DIR"]
    # ------------------------------------------------------------------ inputs
    ch = pd.read_csv(out / "chains.tsv.gz", sep="\t", low_memory=False)
    pb = sparse.load_npz(out / "pb_lib_celltype.npz").tocsc()
    nc = sparse.load_npz(out / "pb_lib_cells.npz").tocsc()
    grp = pd.read_csv(out / "pb_lib_celltype_groups.tsv", sep="\t")
    libs = (out / "pb_libs.txt").read_text().split()
    smp = pd.read_csv(cfg["SAMPLES_TSV"], sep="\t").set_index("sample")
    stage_of = smp["stage"].to_dict()
    batch_of = smp["organoid_batch"].astype(str).to_dict()
    rep_libs = [l for l in libs if l not in cfg["NOT_REPLICATE"]]
    stage_libs = {st: [l for l in rep_libs if stage_of.get(l) == st] for st in cfg["STAGES"]}
    need = {st: math.ceil(cfg["REPRO_FRAC"] * len(v)) for st, v in stage_libs.items()}
    log(f"libraries: {len(libs)} ({len(rep_libs)} replicates); stage replicates "
        + ", ".join(f"{st} {len(v)} (need {need[st]})" for st, v in stage_libs.items()))
    rc = pd.read_csv(cfg["REASON_COUNTS"], sep="\t").set_index("transcript_id").reindex(ch.chain_id).fillna(0)
    sfrac = ((rc.fsm_exact + rc.ism_suffix + rc.monoexon) / rc.total.replace(0, np.nan)).fillna(1.0).to_numpy()
    ffrac = (rc.fsm_exact / rc.total.replace(0, np.nan)).fillna(0).to_numpy()
    ch["struct_frac"], ch["fsm_frac"] = sfrac, ffrac
    meta_x = pd.read_csv(cfg["ISO_META"], sep="\t", usecols=["transcript_id", "transcript_name", "mane_select"],
                         low_memory=False).set_index("transcript_id")
    cm = pd.read_csv(cfg["CHAIN_META"], sep="\t", usecols=["chain_id", "representative_transcript_id", "gene",
                                                           "genes", "source_class", "member_count"])
    log(f"inputs read ({time.time() - t0:.0f}s)")

    st = pd.read_csv(out / "chain_structures.tsv.gz", sep="\t")
    structs = parse_structures(st)
    ch["gene_key"] = locus_keys(ch, structs)
    nl = ch.gene_key.str.startswith("novelGene:")
    ch.loc[nl, "associated_gene"] = ch.loc[nl, "gene_key"]
    log(f"structures ({time.time() - t0:.0f}s)")

    # ------------------------------------------------------------------ aggregate matrices
    n = len(ch)
    L = sparse.csr_matrix((np.ones(len(grp)), (pd.Index(libs).get_indexer(grp["sample"]), np.arange(len(grp)))),
                          shape=(len(libs), len(grp)))
    chain_lib = np.asarray((L @ pb).todense())                     # libs x chains
    gcat = pd.Categorical(ch.gene_key.fillna("NA"))
    Gm = sparse.csr_matrix((np.ones(n), (np.arange(n), gcat.codes)), shape=(n, len(gcat.categories)))
    gene_lib = chain_lib @ Gm                                      # libs x genes (dense @ sparse)
    gene_lib = np.asarray(gene_lib)
    gene_grp = np.asarray((pb @ Gm).todense())                     # groups x genes
    struct_lib = chain_lib * sfrac[None, :]
    gene_struct_lib = np.asarray(struct_lib @ Gm)
    cells_lib = np.asarray(nc.todense())
    gidx = gcat.codes
    ch["umi"] = chain_lib.sum(0)
    is_nov = ch.chain_class.isin(NOVEL).to_numpy() & (ch.umi.to_numpy() > 0)
    nov_idx = np.flatnonzero(is_nov)
    log(f"novel chains with QC-cell UMIs: {len(nov_idx):,} ({time.time() - t0:.0f}s)")

    # top chain per gene and library (raw and structural)
    top_raw = np.zeros((len(libs), len(gcat.categories)), dtype=np.int64) - 1
    top_str = np.zeros_like(top_raw) - 1
    order = np.argsort(gidx, kind="stable")
    bounds = np.flatnonzero(np.r_[True, np.diff(gidx[order]) != 0, True])
    for li in range(len(libs)):
        v, w = chain_lib[li, order], struct_lib[li, order]
        for a, b in zip(bounds[:-1], bounds[1:]):
            g = gidx[order[a]]
            if v[a:b].max() > 0:
                top_raw[li, g] = order[a + int(np.argmax(v[a:b]))]
                top_str[li, g] = order[a + int(np.argmax(w[a:b]))]
    log(f"top chains ({time.time() - t0:.0f}s)")

    # ------------------------------------------------------------------ structures and events
    ann = Annotation(structs, cm.chain_id[cm.source_class.isin(["gencode", "shared"])])
    log(f"annotation: {len(ann.jx):,} junctions ({time.time() - t0:.0f}s)")
    needk = set()
    for i in nov_idx:
        c, s, ex = structs[ch.chain_id.iat[i]]
        for a, b in introns(ex):
            needk.add((c, a, b))
    jtd = {}
    use = ["contig", "strand", "donor", "acceptor", "n_mols", "motif", "motif_class", "sr_uniq", "sr_supported", "lfdr"]
    for part in pd.read_csv(cfg["JUNCTIONS"], sep="\t", usecols=use, chunksize=1_000_000):
        k = list(zip(part.contig, part.donor, part.acceptor))
        part = part[[x in needk for x in k]]
        for r in part.itertuples(index=False):
            rec = dict(motif=r.motif, sr_uniq=r.sr_uniq, sr_supported=r.sr_supported, lfdr=r.lfdr, n_mols=r.n_mols)
            key = (r.contig, r.strand, r.donor, r.acceptor)
            if key not in jtd or r.n_mols > jtd[key]["n_mols"]:
                jtd[key] = rec
            k2 = (r.contig, r.donor, r.acceptor)
            if k2 not in jtd or r.n_mols > jtd[k2]["n_mols"]:
                jtd[k2] = rec
    log(f"junction table: {len(jtd):,} keys ({time.time() - t0:.0f}s)")
    gene_of = dict(zip(cm.chain_id, cm.gene))
    span_idx = SpanIndex(structs, cm.chain_id[cm.source_class.isin(["gencode", "shared"])])
    ann_by_gene = cm[cm.source_class != "flightcollapse"].groupby("gene").chain_id.apply(list).to_dict()
    umi_of = dict(zip(ch.chain_id, ch.umi))
    canon = set(cfg["CANONICAL"])
    rows, ev_rows, jx_rows = [], [], []
    for i in nov_idx:
        cid = ch.chain_id.iat[i]
        c, s, ex = structs[cid]
        k = classify_chain(c, s, ex, ann, jtd)
        lo, hi = ex[0][0], ex[-1][1]
        cands = [x for x in ann_by_gene.get(gene_of.get(cid), []) if x in structs and structs[x][0] == c
                 and structs[x][1] == s and structs[x][2][0][0] <= hi and structs[x][2][-1][1] >= lo]
        if not cands:
            cands = span_idx.overlapping(c, s, lo, hi)
        ref = pick_reference(introns(ex), (ex[0][0], ex[-1][1]), cands, structs, umi_of) if cands else None
        evs = diff_events(c, s, ex, structs[ref][2], ann) if ref else []
        prim = None
        for key in EVENT_PRIORITY:
            hit = [e for e in evs if (e["type"], e["novelty"]) == key]
            if hit:
                prim = hit[0]; break
        if prim is None and evs:
            prim = evs[0]
        # junction-level confidence
        jj = k.pop("jinfo")
        small = False
        for j in jj:
            j.update(chain_id=cid, gene=ch.associated_gene.iat[i])
            jx_rows.append(j)
            if j["type"] in ("alt_5ss", "alt_3ss") and j["shift"] is not None and abs(j["shift"]) <= cfg["SMALL_SHIFT"] \
                    and not T(j["srs"]):
                small = True
        canon_all = all(j["motif"] in canon for j in jj)
        sr_all = all(T(j["srs"]) for j in jj)
        lf_all = all(j["lfdr"] is not None and not pd.isna(j["lfdr"]) and j["lfdr"] <= 0.05 for j in jj)
        ev_label = EVENT_LABEL.get((prim["type"], prim["novelty"]), f"{prim['type']} ({prim['novelty']})") if prim else \
            "no annotated reference"
        if jj:
            conf = "high" if (canon_all and sr_all and not small and sfrac[i] >= 0.5) else \
                "medium" if (canon_all and (sr_all or lf_all) and not small) else "low"
        else:   # only known junctions: the combination itself must be read end to end
            conf = "high" if (ffrac[i] >= 0.3 and sfrac[i] >= 0.5) else "medium" if sfrac[i] >= 0.5 else "low"
        for e in evs:
            e2 = dict(e); e2.update(chain_id=cid, gene=ch.associated_gene.iat[i], reference=ref,
                                     label=EVENT_LABEL.get((e["type"], e["novelty"]), e["type"]))
            ev_rows.append(e2)
        size = None
        if prim and prim["type"] in ("exon_inclusion", "exon_skipping") and ":" in prim["detail"]:
            size = int(prim["detail"].split(":")[1])
        rows.append(dict(chain_id=cid, **k, reference_chain=ref,
                         reference_name=meta_x.transcript_name.get(ref, "") if ref else "",
                         n_events=len(evs), event=ev_label, event_type=prim["type"] if prim else "",
                         event_novelty=prim["novelty"] if prim else "", event_detail=prim["detail"] if prim else "",
                         event_size=size, microexon=bool(size is not None and size <= cfg["MICROEXON"]),
                         frame_preserving=(size % 3 == 0) if size is not None else None,
                         all_events=";".join(f"{e['type']}:{e['novelty']}:{e['detail']}" for e in evs),
                         canonical_all=canon_all if jj else None, sr_supported_all=sr_all if jj else None,
                         small_shift_no_sr=small, confidence=conf))
    nv = pd.DataFrame(rows)
    log(f"events classified ({time.time() - t0:.0f}s)")

    # ------------------------------------------------------------------ usage per library / stage
    base = ch.iloc[nov_idx][["chain_id", "associated_gene", "gene_id", "gene_key", "chrom", "strand", "exons",
                             "structural_category", "subcategory", "associated_transcript", "umi", "struct_frac",
                             "fsm_frac"]].reset_index(drop=True)
    nv = base.merge(nv, on="chain_id", how="left")
    gi = gidx[nov_idx]
    U = chain_lib[:, nov_idx]
    Gt = gene_lib[:, gi]
    C1 = cells_lib[:, nov_idx]
    share = np.divide(U, Gt, out=np.zeros_like(U), where=Gt > 0)
    obs = (U >= cfg["OBS_MIN_UMI"]) & (C1 >= cfg["OBS_MIN_CELLS"])
    expr = Gt >= cfg["MIN_GENE_UMI"]
    cols = {}
    for li, l in enumerate(libs):
        cols[f"umis::{l}"] = U[li]
        cols[f"share::{l}"] = np.round(share[li], 4)
        cols[f"cells::{l}"] = C1[li]
        cols[f"obs::{l}"] = obs[li]
        cols[f"top::{l}"] = top_raw[li, gi] == nov_idx
    nv = pd.concat([nv, pd.DataFrame(cols)], axis=1)
    nv["gene_umi"] = gene_lib[:, gi].sum(0)
    nv["share_all"] = np.round(nv.umi / nv.gene_umi.replace(0, np.nan), 4)
    li_of = {l: i for i, l in enumerate(libs)}
    nv["n_libs_observed"] = obs[[li_of[l] for l in rep_libs]].sum(0)
    rep = {}
    for stg, ll in stage_libs.items():
        ix = [li_of[l] for l in ll]
        nv[f"{stg}::n_obs"] = obs[ix].sum(0)
        nv[f"{stg}::n_expr"] = expr[ix].sum(0)
        rep[stg] = nv[f"{stg}::n_obs"].to_numpy() >= need[stg]
        nv[f"{stg}::reproducible"] = rep[stg]
        u, g = U[ix].sum(0), Gt[ix].sum(0)
        nv[f"{stg}::umis"] = u
        nv[f"{stg}::share"] = np.round(np.divide(u, g, out=np.zeros_like(u), where=g > 0), 4)
    nrep = sum(rep[s].astype(int) for s in rep)
    nv["n_stages_reproducible"] = nrep
    pat = []
    for k in range(len(nv)):
        r = [s for s in cfg["STAGES"] if rep[s][k]]
        if len(r) == 3:
            pat.append("all_stages")
        elif len(r) == 2:
            pat.append("multi_stage")
        elif len(r) == 1:
            s0 = r[0]; others = [s for s in cfg["STAGES"] if s != s0]
            seen_other = any(nv[f"{o}::n_obs"].iat[k] > 0 for o in others)
            expr_other = all(nv[f"{o}::n_expr"].iat[k] > 0 for o in others)
            sh0 = nv[f"{s0}::share"].iat[k]
            if not seen_other and expr_other:
                pat.append(f"stage_restricted:{s0}")
            elif all(sh0 >= 2 * nv[f"{o}::share"].iat[k] for o in others):
                pat.append(f"stage_enriched:{s0}")
            else:
                pat.append(f"one_stage:{s0}")
        else:
            pat.append("not_reproducible")
    nv["stage_pattern"] = pat
    nv = nv.copy()
    log(f"stage reproducibility ({time.time() - t0:.0f}s)")

    # ------------------------------------------------------------------ cell types
    cts = sorted(grp.cell_type.unique())
    targets = [c for c in cts if c not in cfg["NON_TARGET"]]
    gU = np.asarray(pb[:, nov_idx].todense())                        # groups x novel chains
    gG = gene_grp[:, gi]
    gkey = {(a, b): i for i, (a, b) in enumerate(zip(grp["sample"], grp["cell_type"]))}
    ct_med = {}
    ct_n = {}
    best = dict(ct=np.array([""] * len(nov_idx), dtype=object), d=np.zeros(len(nov_idx)),
                nl=np.zeros(len(nov_idx), int), nb=np.zeros(len(nov_idx), int), agree=np.zeros(len(nov_idx)))
    for t in cts:
        ps = []
        for l in rep_libs:
            i = gkey.get((l, t))
            if i is None:
                ps.append(np.full(len(nov_idx), np.nan)); continue
            ok = gG[i] >= cfg["CT_MIN_GENE_UMI"]
            ps.append(np.where(ok, np.divide(gU[i], gG[i], out=np.zeros(len(nov_idx)), where=gG[i] > 0), np.nan))
        ps = np.vstack(ps)
        with np.errstate(all="ignore"):
            ct_med[t] = np.nanmedian(ps, axis=0)
        ct_n[t] = np.isfinite(ps).sum(0)
    others_ok = [c for c in cts if c not in cfg["NOT_IN_OTHERS"]]
    for t in targets:
        deltas, bats = [], []
        for l in rep_libs:
            i = gkey.get((l, t))
            if i is None:
                continue
            oi = [gkey[(l, o)] for o in others_ok if o != t and (l, o) in gkey]
            gt, ut = gG[i], gU[i]
            go, uo = gG[oi].sum(0), gU[oi].sum(0)
            ok = (gt >= cfg["CT_MIN_GENE_UMI"]) & (go >= cfg["CT_MIN_GENE_UMI"])
            d = np.where(ok, np.divide(ut, gt, out=np.zeros_like(ut), where=gt > 0)
                         - np.divide(uo, go, out=np.zeros_like(uo), where=go > 0), np.nan)
            deltas.append(d); bats.append(batch_of.get(l, l))
        if not deltas:
            continue
        D = np.vstack(deltas)
        fin = np.isfinite(D)
        nl = fin.sum(0)
        nb = np.array([len({bats[r] for r in np.flatnonzero(fin[:, k])}) for k in range(D.shape[1])])
        with np.errstate(all="ignore"):
            med = np.nanmedian(D, axis=0)
            agree = np.where(nl > 0, np.nansum(np.sign(D) == np.sign(med)[None, :], axis=0) / np.maximum(nl, 1), 0)
        ok = (nl >= cfg["CT_MIN_LIBS"]) & (nb >= cfg["CT_MIN_BATCHES"]) & (np.abs(med) >= cfg["CT_MIN_DPSI"]) & \
             (agree >= cfg["CT_AGREE"])
        better = ok & (np.abs(np.nan_to_num(med)) > np.abs(best["d"]))
        best["ct"][better] = t; best["d"][better] = med[better]; best["nl"][better] = nl[better]
        best["nb"][better] = nb[better]; best["agree"][better] = agree[better]
    nv["celltype_specific"] = best["ct"]
    nv["celltype_dpsi"] = np.round(best["d"], 3)
    nv["celltype_n_libs"] = best["nl"]
    nv["celltype_n_batches"] = best["nb"]
    nv["celltype_agreement"] = np.round(best["agree"], 2)
    ctp = pd.DataFrame({f"psi::{t}": np.round(ct_med[t], 4) for t in cts})
    for t in cts:
        ctp[f"n::{t}"] = ct_n[t]
    ctp.insert(0, "chain_id", nv.chain_id.values)
    ctp.to_csv(out / "celltype_psi.tsv.gz", sep="\t", index=False)
    log(f"cell-type specificity: {int((nv.celltype_specific != '').sum()):,} chains ({time.time() - t0:.0f}s)")

    # ------------------------------------------------------------------ stage shift within a cell type
    sh_best = dict(ct=np.array([""] * len(nov_idx), dtype=object), d=np.zeros(len(nov_idx)),
                   hi=np.array([""] * len(nov_idx), dtype=object), lo=np.array([""] * len(nov_idx), dtype=object),
                   agree=np.zeros(len(nov_idx)))
    for t in targets:
        per = {}
        for stg, ll in stage_libs.items():
            arr = []
            for l in ll:
                i = gkey.get((l, t))
                if i is None:
                    continue
                ok = gG[i] >= cfg["CT_MIN_GENE_UMI"]
                arr.append(np.where(ok, np.divide(gU[i], gG[i], out=np.zeros(len(nov_idx)), where=gG[i] > 0), np.nan))
            per[stg] = np.vstack(arr) if arr else np.full((1, len(nov_idx)), np.nan)
        for a in cfg["STAGES"]:
            for b in cfg["STAGES"]:
                if a == b:
                    continue
                A, B = per[a], per[b]
                na, nb_ = np.isfinite(A).sum(0), np.isfinite(B).sum(0)
                with np.errstate(all="ignore"):
                    d = np.nanmedian(A, 0) - np.nanmedian(B, 0)
                    # fraction of library pairs ordered as a > b
                    gt = (A[:, None, :] > B[None, :, :]) & np.isfinite(A[:, None, :]) & np.isfinite(B[None, :, :])
                    pairs = (np.isfinite(A[:, None, :]) & np.isfinite(B[None, :, :])).sum((0, 1))
                    ag = gt.sum((0, 1)) / np.maximum(pairs, 1)
                ok = (na >= cfg["ST_MIN_LIBS"]) & (nb_ >= cfg["ST_MIN_LIBS"]) & (d >= cfg["ST_MIN_DPSI"]) & \
                     (ag >= cfg["ST_AGREE"])
                better = ok & (np.nan_to_num(d) > sh_best["d"])
                sh_best["ct"][better] = t; sh_best["d"][better] = d[better]; sh_best["hi"][better] = a
                sh_best["lo"][better] = b; sh_best["agree"][better] = ag[better]
    nv["stage_shift_celltype"] = sh_best["ct"]
    nv["stage_shift_dpsi"] = np.round(sh_best["d"], 3)
    nv["stage_shift_up_in"] = sh_best["hi"]
    nv["stage_shift_vs"] = sh_best["lo"]
    nv["stage_shift_agreement"] = np.round(sh_best["agree"], 2)
    log(f"stage shifts within a cell type: {int((nv.stage_shift_celltype != '').sum()):,} chains ({time.time() - t0:.0f}s)")

    # ------------------------------------------------------------------ gene level
    cls = ch.chain_class.to_numpy()
    novel_mask = np.isin(cls, NOVEL)
    nov_g_raw = (chain_lib * novel_mask[None, :]) @ Gm
    nov_g_str = (struct_lib * novel_mask[None, :]) @ Gm
    nov_g_raw, nov_g_str = np.asarray(nov_g_raw), np.asarray(nov_g_str)
    conf_of = dict(zip(nv.chain_id, nv.confidence))
    genes = pd.DataFrame({"gene_key": gcat.categories})
    sym = ch.groupby("gene_key").associated_gene.agg(lambda x: x.value_counts().index[0])
    genes["gene"] = genes.gene_key.map(sym)
    has_nov = nov_g_raw.sum(0) > 0
    genes = genes[has_nov].copy()
    gk = np.flatnonzero(has_nov)
    tierA = np.zeros((len(libs), len(gk)), bool); tierB = tierA.copy(); tierC = tierA.copy()
    for li, l in enumerate(libs):
        g_raw, g_str = gene_lib[li, gk], gene_struct_lib[li, gk]
        s_raw = np.divide(nov_g_raw[li, gk], g_raw, out=np.zeros(len(gk)), where=g_raw > 0)
        s_str = np.divide(nov_g_str[li, gk], g_str, out=np.zeros(len(gk)), where=g_str > 0)
        tr, ts = top_raw[li, gk], top_str[li, gk]
        top_nov_raw = (tr >= 0) & novel_mask[np.maximum(tr, 0)]
        top_nov_str = (ts >= 0) & novel_mask[np.maximum(ts, 0)]
        ok = g_raw >= cfg["MIN_GENE_UMI"]
        cand_raw = ok & top_nov_raw & (s_raw >= cfg["DOMINANT_SHARE"])
        cand_str = ok & top_nov_str & (s_str >= cfg["DOMINANT_SHARE"])
        hi = np.array([conf_of.get(ch.chain_id.iat[t], "") == "high" if t >= 0 else False for t in tr])
        tierA[li] = cand_raw & cand_str & hi
        tierB[li] = cand_raw & cand_str & ~hi
        tierC[li] = cand_raw ^ cand_str
        genes[f"umis::{l}"] = g_raw
        genes[f"novel_share::{l}"] = np.round(s_raw, 4)
        genes[f"novel_share_struct::{l}"] = np.round(s_str, 4)
        genes[f"tier::{l}"] = np.where(tierA[li], "A", np.where(tierB[li], "B", np.where(tierC[li], "C", "")))
        genes[f"top_chain::{l}"] = [ch.chain_id.iat[t] if t >= 0 else "" for t in tr]
    for stg, ll in stage_libs.items():
        ix = [li_of[l] for l in ll]
        ab = (tierA[ix] | tierB[ix]).sum(0)
        genes[f"{stg}::n_dominant"] = ab
        genes[f"{stg}::reproducible_dominant"] = ab >= need[stg]
        g = gene_lib[ix][:, gk].sum(0)
        genes[f"{stg}::novel_share"] = np.round(np.divide(nov_g_raw[ix][:, gk].sum(0), g, out=np.zeros(len(gk)), where=g > 0), 4)
    ri = [li_of[l] for l in rep_libs]
    genes["n_libs_dominant"] = (tierA[ri] | tierB[ri]).sum(0)
    genes["n_libs_tierA"] = tierA[ri].sum(0)
    genes["umis_all"] = gene_lib[ri][:, gk].sum(0)
    genes["novel_share_all"] = np.round(nov_g_raw[ri][:, gk].sum(0) / np.maximum(genes.umis_all, 1), 4)
    genes = genes.sort_values(["n_libs_tierA", "n_libs_dominant", "umis_all"], ascending=False)
    genes.to_csv(out / "gene_novelty.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ write
    nv = nv.sort_values("umi", ascending=False)
    nv.to_csv(out / "novel_chains.tsv", sep="\t", index=False)
    pd.DataFrame(ev_rows).to_csv(out / "novel_events.tsv", sep="\t", index=False)
    pd.DataFrame(jx_rows).to_csv(out / "novel_junctions.tsv", sep="\t", index=False)

    # class summary (all chain classes, QC cells)
    cs = ch.groupby("chain_class").agg(chains=("chain_id", "size"), expressed=("umi", lambda x: int((x > 0).sum())),
                                        umis=("umi", "sum"))
    cs["umi_share"] = (cs.umis / cs.umis.sum()).round(4)
    cs.to_csv(out / "class_summary.tsv", sep="\t")
    write_summary(cfg, out, nv, genes, cs, stage_libs, need, rep_libs)
    log(f"done ({time.time() - t0:.0f}s)")


def write_summary(cfg, out, nv, genes, cs, stage_libs, need, rep_libs):
    L = []
    w = L.append
    w("# Novel splice chains in the all19 atlas\n")
    w(f"QC'd atlas cells: 51,923; replicate libraries: {len(rep_libs)} "
      f"({', '.join(f'{s} {len(v)} need {need[s]}' for s, v in stage_libs.items())}).\n")
    w("## Chain classes (UMIs in QC cells)\n")
    w(cs.to_markdown() if hasattr(cs, "to_markdown") else cs.to_string())
    w("")
    ex = nv[nv.umi >= 20]
    w(f"## Novel chains (NIC/NNC, flightcollapse-only chain units)\n")
    w(f"- expressed in QC cells: {len(nv):,}; with >= 20 UMIs: {len(ex):,}")
    w(f"- confidence (>= 20 UMIs): {ex.confidence.value_counts().to_dict()}")
    w(f"- stage pattern (>= 20 UMIs): {ex.stage_pattern.value_counts().to_dict()}")
    w(f"- cell-type specific: {int((ex.celltype_specific != '').sum()):,}; "
      f"stage shift within a cell type: {int((ex.stage_shift_celltype != '').sum()):,}\n")
    tab = ex.groupby("event").agg(chains=("chain_id", "size"), umis=("umi", "sum"),
                                  high=("confidence", lambda x: int((x == "high").sum())),
                                  repro_all=("stage_pattern", lambda x: int((x == "all_stages").sum())),
                                  celltype=("celltype_specific", lambda x: int((x != "").sum())),
                                  stage_shift=("stage_shift_celltype", lambda x: int((x != "").sum())))
    w("### By event (vs the closest annotated chain)\n")
    w(tab.sort_values("umis", ascending=False).to_string())
    w("")
    hi = ex[(ex.confidence == "high") & (ex.n_stages_reproducible >= 2)]
    w(f"### High confidence and reproducible in >= 2 stages: {len(hi):,} chains in {hi.associated_gene.nunique():,} genes\n")
    for evn, d in hi.groupby("event"):
        top = d.sort_values("umi", ascending=False).head(12)
        w(f"- **{evn}**: " + ", ".join(f"{r.associated_gene} ({int(r.umi):,}; {r.share_all:.0%})" for r in top.itertuples()))
    w("")
    w("## Novel-dominant genes (tier A/B in >= 2/3 of a stage's libraries)\n")
    for s in cfg["STAGES"]:
        g = genes[genes[f"{s}::reproducible_dominant"]].sort_values(f"{s}::n_dominant", ascending=False)
        w(f"- {cfg['STAGE_LABEL'][s]}: {len(g)} genes: " + ", ".join(g.gene.astype(str).head(40)))
    w("")
    ct = ex[(ex.celltype_specific != "") & (ex.confidence != "low")].sort_values("celltype_dpsi", key=abs, ascending=False)
    w("## Cell-type-specific novel chains (top by |dPSI|)\n")
    for t, d in ct.groupby("celltype_specific"):
        w(f"- {t}: " + ", ".join(f"{r.associated_gene} ({r.celltype_dpsi:+.2f}, {r.event})" for r in d.head(10).itertuples()))
    w("")
    ss = ex[(ex.stage_shift_celltype != "") & (ex.confidence != "low")].sort_values("stage_shift_dpsi", ascending=False)
    w("## Stage shifts within a cell type (top)\n")
    for r in ss.head(30).itertuples():
        w(f"- {r.associated_gene}: +{r.stage_shift_dpsi:.2f} in {r.stage_shift_up_in} vs {r.stage_shift_vs} "
          f"({r.stage_shift_celltype}; {r.event})")
    (out / "SUMMARY.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
