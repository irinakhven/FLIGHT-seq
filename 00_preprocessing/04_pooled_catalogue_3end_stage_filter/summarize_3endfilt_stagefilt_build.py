#!/usr/bin/env python3
"""Acceptance checks for the 3endfilt + stagefilt hybrid build -> <OUT_ROOT>/SUMMARY.md

Checks (HANDOFF_3endfilt_hybrid_catalogue.md, "Acceptance checks"):
  1  native 3' handling was off in the flightcollapse run used
  2  3endfilt model set == end_decisions keep rows; 3endfilt counts include re-assigned molecules
  3  model counts per step: no3p -> 3endfilt -> stagefilt -> kept after merge
  4  every flightcollapse model in the merged catalogue is 3'-kept and stage-kept
  5  merge verdicts and alternative_ends 3' distance buckets, next to production
  6  13/13 samples complete (status=0); pooled matrix shape / nnz
  7  atlas subset: matched / missing cells, qc20 shape
  8  spot check of large internal-priming removals (H3-3B, H3-3A, PEBP1, VAMP2, HSP90AA1, VIM, CALM1)
  9  exact commands run (from the driver's commands log)

Every check is reported as PASS / FAIL / INFO; a failing or missing input does not stop the others.

Run:  python summarize_3endfilt_stagefilt_build.py [--set KEY=VALUE ...]
"""

from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import argparse
import glob
import json
import os
import re
import sys
import time
import traceback

import numpy as np
import pandas as pd

ROOT = f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063"
POOLED = f"{ROOT}/pooled"
CONFIG = dict(
    NO3P_DIR=f"{POOLED}/flightcollapse_063_dedup_no3p",
    PROD_FC_DIR=f"{POOLED}/flightcollapse_063_dedup",
    NO3P_LOG=f"{POOLED}/logs/fc_dedup_no3p.log",
    FILT_DIR=f"{POOLED}/flightcollapse_063_dedup_no3p_3endfilt",
    FILT_PREFIX="organoids_pooled.3endfilt",
    STAGE_DIR=f"{POOLED}/flightcollapse_063_dedup_no3p_3endfilt_stagefilt",
    STAGE_PREFIX="organoids_pooled.3endfilt.stagefilt",
    OUT_ROOT=f"{ROOT}/hybrid_matrix_3endfilt_stagefilt",
    CATALOGUE="3endfilt_stagefilt",
    PROD_ROOT=f"{ROOT}/hybrid_matrix_stagefilt",
    PROD_CATALOGUE="stagefilt",
    SAMPLES_TSV=f"{ROOT}/samples.tsv",  # the pool's manifest (sample count for the matrix check)
    EXPECT_NO3P=537_604,        # expected model counts of the reused runs; 0 = new pool, report only
    EXPECT_KEEP=276_349,
    RUN_COUNT=True,             # False: catalogue-only build (matrix section reported as skipped)
    RUN_ATLAS=True,             # False: atlas subset not built for this pool (section reported as skipped)
    REF_NAME="production",      # label of the reference build (PROD_ROOT) in the tables
    NOTE="",                    # one extra line for the header (what this pool is)
    SPOT_GENES="H3-3B,H3-3A,PEBP1,VAMP2,HSP90AA1,VIM,CALM1",
    SPOT_TOP=2,                 # largest removed internal-priming ends per gene
    SPOT_MATRIX_SUMS=True,      # stream the new and production pooled matrices for target-row UMI totals
    MTX_CHUNK=20_000_000,
    OUTPUT="",                  # default <OUT_ROOT>/SUMMARY.md
)

NATIVE_3P_KEYS = [  # handoff table: key, value wanted (native OFF)
    ("secondpass.end3_filter", False),
    ("posthoc.end3_tolerance", -1),
    ("terminal.prune_terminal_variants", False),
    ("terminal.promote_terminal_ends", False),
    ("ends.snap_to_gene_level_3p_ends", False),
    ("ends.require_polya_evidence_for_utr_variant", False),
    ("ends.min_end_share", 0.0),
    ("ends.max_utr_variants_per_parent", 1000),
    ("ends.emit_unresolved_3p", True),
]
VERDICTS = ["novel_chain", "alternative_ends", "redundant_with_gencode", "novel_monoexon"]
KEPT_VERDICTS = {"novel_chain", "alternative_ends", "novel_monoexon"}


def log(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


def coerce(v, cur):
    if isinstance(cur, bool):
        return v.lower() in ("1", "true", "yes")
    if isinstance(cur, int):
        return int(v)
    return v


def fmt(x):
    if isinstance(x, (bool, np.bool_)):
        return str(bool(x)).lower()
    if isinstance(x, (int, np.integer)):
        return f"{int(x):,}"
    if isinstance(x, (float, np.floating)):
        return f"{x:,.3f}" if abs(x) < 100 else f"{x:,.0f}"
    return "" if x is None else str(x)


def table(rows, header):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(fmt(v) for v in r) + " |" for r in rows]
    return "\n".join(out)


def flat(d, p=""):
    o = {}
    for k, v in d.items():
        if isinstance(v, dict):
            o.update(flat(v, p + k + "."))
        else:
            o[p + k] = v
    return o


def read_ids(path):
    with open(path) as fh:
        return [l.rstrip("\n") for l in fh if l.strip()]


def gtf_transcript_ids(path):
    rx = re.compile(r'transcript_id "([^"]+)"')
    ids = set()
    with open(path) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            t = line.split("\t", 3)
            if len(t) > 2 and t[2] == "transcript":
                m = rx.search(line)
                if m:
                    ids.add(m.group(1))
    return ids


def mtx_header(path):
    with open(path) as fh:
        n = 0
        for line in fh:
            n += 1
            if not line.startswith("%"):
                r, c, nnz = map(int, line.split())
                return n, r, c, nnz
    raise ValueError(f"no header in {path}")


def mtx_row_sums(path, isoforms, wanted, chunk):
    """UMI total per wanted isoform id from an isoform x cell (or cell x isoform) MatrixMarket file."""
    wanted = [w for w in wanted if w in isoforms]
    if not wanted:
        return {}
    pos = {k: i + 1 for i, k in enumerate(isoforms)}
    skip, nr, nc, _ = mtx_header(path)
    col = 0 if nr == len(isoforms) else 1
    if (nr if col == 0 else nc) != len(isoforms):
        raise ValueError(f"{path}: {nr}x{nc} does not match {len(isoforms)} isoforms")
    idx = np.array([pos[w] for w in wanted], dtype=np.int64)
    tot = np.zeros(len(idx), dtype=np.int64)
    for ch in pd.read_csv(path, sep=" ", header=None, skiprows=skip, dtype=np.int64, chunksize=chunk):
        a = ch.values
        hit = np.isin(a[:, col], idx)
        if hit.any():
            s = pd.Series(a[hit, 2]).groupby(a[hit, col]).sum()
            for j, k in enumerate(idx):
                tot[j] += int(s.get(k, 0))
    return dict(zip(wanted, tot.tolist()))


def merge_buckets(report_path):
    """'<=500:   10,677  ( 17.2%)   cumulative   24,151 ( 39.0%)' lines of the alternative_ends block."""
    rows = []
    rx = re.compile(r"^\s*([<>]=?[\dk]+):\s+([\d,]+)\s+\(\s*([\d.]+)%\)\s+cumulative\s+([\d,]+)\s+\(\s*([\d.]+)%\)")
    with open(report_path) as fh:
        for line in fh:
            m = rx.match(line)
            if m:
                rows.append((m.group(1), int(m.group(2).replace(",", "")), float(m.group(3)), float(m.group(5))))
    return rows


class Report:
    def __init__(self):
        self.lines = []
        self.status = []

    def h(self, s):
        self.lines += ["", f"## {s}", ""]

    def p(self, s=""):
        self.lines.append(s)

    def check(self, name, ok, detail=""):
        tag = "INFO" if ok is None else ("PASS" if ok else "FAIL")
        self.status.append((tag, name, detail))
        self.lines.append(f"- **{tag}** {name}" + (f": {detail}" if detail else ""))

    def section(self, title, fn):
        self.h(title)
        try:
            fn()
        except Exception as e:  # keep going; record the failure
            self.check(f"{title} could not be evaluated", False, f"{type(e).__name__}: {e}")
            log(f"ERROR in section '{title}':\n{traceback.format_exc()}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    args = ap.parse_args()
    cfg = dict(CONFIG)
    for ov in args.set:
        k, v = ov.split("=", 1)
        if k not in cfg:
            sys.exit(f"unknown CONFIG key {k}")
        cfg[k] = coerce(v, cfg[k])
    log("CONFIG", cfg)

    out_root, cat = cfg["OUT_ROOT"], cfg["CATALOGUE"]
    filt = os.path.join(cfg["FILT_DIR"], cfg["FILT_PREFIX"])
    stage = os.path.join(cfg["STAGE_DIR"], cfg["STAGE_PREFIX"])
    cat_prefix = f"{out_root}/catalogue/organoids_pooled_{cat}_gencode_v49_joint"
    prod_cat_prefix = f"{cfg['PROD_ROOT']}/catalogue/organoids_pooled_{cfg['PROD_CATALOGUE']}_gencode_v49_joint"
    mat_prefix = f"{out_root}/matrix/organoids_pooled_{cat}_joint"
    prod_mat_prefix = f"{cfg['PROD_ROOT']}/matrix/organoids_pooled_{cfg['PROD_CATALOGUE']}_joint"
    atlas_prefix = f"{out_root}/matrix_atlas_cells/organoids_pooled_{cat}_joint_atlas_cells"

    R = Report()
    S = {}  # shared state between sections

    def load_decisions():
        if "dec" not in S:
            log("reading end_decisions.tsv.gz")
            S["dec"] = pd.read_csv(os.path.join(cfg["FILT_DIR"], "end_decisions.tsv.gz"), sep="\t",
                                   low_memory=False,
                                   usecols=["model_id", "gene_name", "category", "n_molecules", "verdict",
                                            "decision", "reason", "target_model", "reassign_dist", "reassign"])
        return S["dec"]

    def load_presence():
        if "pres" not in S:
            S["pres"] = pd.read_csv(stage + ".presence.tsv.gz", sep="\t",
                                    usecols=["model_id", "total_umi", "keep"]).set_index("model_id")
        return S["pres"]

    def load_verdicts(prefix):
        return pd.read_csv(prefix + "_merge_verdicts.tsv", sep="\t", dtype=str)

    # 1 ---------------------------------------------------------------------------------------------------------
    def s_native():
        a = flat(json.load(open(os.path.join(cfg["NO3P_DIR"], "organoids_pooled.config.json"))))
        b = flat(json.load(open(os.path.join(cfg["PROD_FC_DIR"], "organoids_pooled.config.json"))))
        rows, ok = [], True
        for k, want in NATIVE_3P_KEYS:
            got = a.get(k)
            good = got == want
            ok &= good
            rows.append((k, b.get(k), got, "yes" if good else "NO"))
        R.p(f"Config used: `{cfg['NO3P_DIR']}/organoids_pooled.config.json` (production: `{cfg['PROD_FC_DIR']}`).")
        R.p()
        R.p(table(rows, ["key", "production (native ON)", "this build", "native OFF value"]))
        R.p()
        R.check("end3_filter=false and end3_tolerance=-1",
                a.get("secondpass.end3_filter") is False and a.get("posthoc.end3_tolerance") == -1,
                f"secondpass.end3_filter={a.get('secondpass.end3_filter')}, "
                f"posthoc.end3_tolerance={a.get('posthoc.end3_tolerance')}")
        R.check("all 9 native-3' keys at their OFF value", ok)
        if os.path.exists(cfg["NO3P_LOG"]):
            txt = open(cfg["NO3P_LOG"]).read()
            n0 = len(re.findall(r"\b0 merged at 3' tolerance -1 bp", txt))
            nany = len(re.findall(r"merged at 3' tolerance", txt))
            R.check("flightcollapse log: no 3' merges", n0 == nany and nany > 0,
                    f"{n0}/{nany} contig post-hoc lines read '0 merged at 3' tolerance -1 bp'")

    # 2 ---------------------------------------------------------------------------------------------------------
    def s_filter_integrity():
        dec = load_decisions()
        keep = set(dec.model_id[dec.decision == "keep"])
        log("reading 3endfilt GTF transcript ids")
        gtf = gtf_transcript_ids(filt + ".gtf")
        iso = set(read_ids(filt + "_isoforms.txt"))
        R.check("3endfilt GTF model ids == end_decisions keep rows", gtf == keep,
                f"GTF {len(gtf):,}, keep {len(keep):,}, GTF-only {len(gtf - keep):,}, keep-only {len(keep - gtf):,}")
        R.check("3endfilt matrix isoforms == keep rows", iso == keep, f"{len(iso):,} isoforms")
        pres = load_presence()
        post = pres.total_umi
        R.check("stage-filter presence table covers every 3endfilt model", set(post.index) == keep,
                f"{len(post):,} rows")
        own = dec[dec.decision == "keep"].set_index("model_id").n_molecules.fillna(0)
        rem = dec[(dec.decision != "keep") & dec.reassign.fillna("").str.startswith("compatible")]
        inflow = rem.groupby("target_model").n_molecules.sum()
        exp = own.add(inflow, fill_value=0).reindex(post.index).fillna(0)
        own_r = own.reindex(post.index).fillna(0)
        gained = post - own_r
        tot_post, tot_own, tot_in = int(post.sum()), int(own.sum()), int(inflow.sum())
        tot_drop = int(dec[(dec.decision != "keep") & dec.reassign.fillna("").str.startswith("dropped")]
                       .n_molecules.sum())
        R.p(table([("own molecules of kept models (end_decisions n_molecules)", tot_own),
                   ("re-assigned from removed ends", tot_in),
                   ("dropped (no compatible kept model)", tot_drop),
                   ("expected post-filter total (own + re-assigned)", tot_own + tot_in),
                   ("3endfilt matrix total (stage-filter input)", tot_post)], ["molecules", "n"]))
        R.p()
        recv = inflow.reindex(post.index).fillna(0) > 0
        # end_decisions n_molecules (models.tsv) and the matrix column sums need not agree exactly, so the test is
        # per target: every model that received molecules carries at least its own + the re-assigned ones
        n_ok = int((post[recv] >= exp[recv]).sum())
        R.check("3endfilt counts include the re-assigned molecules",
                n_ok == int(recv.sum()) and tot_post >= tot_own + tot_in,
                f"{n_ok:,} / {int(recv.sum()):,} target models >= own + re-assigned; matrix total {tot_post:,} vs "
                f"own {tot_own:,} + re-assigned {tot_in:,} ({tot_post / max(tot_own + tot_in, 1):.4f})")
        R.check("models receiving re-assigned molecules gained them", None,
                f"{int(recv.sum()):,} target models; matrix count >= own + re-assigned for "
                f"{int((post[recv] >= exp[recv]).sum()):,}, gained > 0 for {int((gained[recv] > 0).sum()):,}; "
                f"exact own + re-assigned for {int((post == exp).sum()):,} / {len(post):,} kept models")

    # 3 ---------------------------------------------------------------------------------------------------------
    def s_counts():
        dec = load_decisions()
        n_no3p = len(read_ids(os.path.join(cfg["NO3P_DIR"], "organoids_pooled_isoforms.txt")))
        n_keep = int((dec.decision == "keep").sum())
        n_stage = len(read_ids(stage + ".keep.txt"))
        v = load_verdicts(cat_prefix)
        n_merge_in = len(v)
        n_merge_kept = int(v.verdict.isin(KEPT_VERDICTS).sum())
        S["n"] = dict(no3p=n_no3p, keep=n_keep, stage=n_stage, merge_in=n_merge_in, merge_kept=n_merge_kept)
        e_no3p, e_keep = cfg["EXPECT_NO3P"], cfg["EXPECT_KEEP"]
        R.p(table([("flightcollapse 0.6.3, native 3' off", len(dec), f"{e_no3p:,}" if e_no3p else ""),
                   ("after 3'-end filter (keep)", n_keep, f"{e_keep:,}" if e_keep else ""),
                   ("after stage filter", n_stage, "production (13 samples, native 3' on): 206,915 of 343,876"),
                   ("into GENCODE merge", n_merge_in, ""),
                   ("kept after merge", n_merge_kept, "production: 170,462")],
                  ["step", "models", "expected / production"]))
        R.p()
        R.check("no3p model count", (len(dec) == e_no3p if e_no3p else None) if n_no3p == len(dec) else False,
                f"end_decisions {len(dec):,}, no3p matrix isoforms {n_no3p:,}")
        R.check("3'-end filter kept models", n_keep == e_keep if e_keep else None,
                f"{n_keep:,} of {len(dec):,} ({n_keep / max(len(dec), 1):.1%})")
        R.check("stage filter keeps fewer than the 3'-kept set", n_stage < n_keep, f"{n_stage:,} ({n_stage / n_keep:.1%})")
        R.check("merge input == stage-filtered set", n_merge_in == n_stage, f"{n_merge_in:,}")
        summ = stage + ".summary.md"
        if os.path.exists(summ):
            R.p()
            R.p("<details><summary>stage filter summary</summary>")
            R.p()
            R.p(re.sub(r"^#+ ", "#### ", open(summ).read(), flags=re.M))
            R.p("</details>")

    # 4 ---------------------------------------------------------------------------------------------------------
    def s_membership():
        dec = load_decisions()
        keep = set(dec.model_id[dec.decision == "keep"])
        removed = set(dec.model_id[dec.decision != "keep"])
        stage_keep = set(read_ids(stage + ".keep.txt"))
        v = load_verdicts(cat_prefix)
        kept = set(v.transcript_id[v.verdict.isin(KEPT_VERDICTS)])
        R.check("every merged-catalogue flightcollapse model has decision == keep", kept <= keep,
                f"{len(kept - keep):,} violations")
        R.check("every merged-catalogue flightcollapse model passed the stage filter", kept <= stage_keep,
                f"{len(kept - stage_keep):,} violations")
        R.check("no 3'-removed model reached the merge", not (set(v.transcript_id) & removed),
                f"{len(set(v.transcript_id) & removed):,} found")
        iso_path = mat_prefix + "_isoforms.txt"
        if os.path.exists(iso_path):
            iso = set(read_ids(iso_path))
            stripped = {i.split("flightcollapse:", 1)[-1] for i in iso}
            # a removed model named like an FSM (bare ENST id) shares its id with the GENCODE transcript, which
            # is legitimately in the matrix; novel models carry '|' and must be gone
            bad = {b for b in stripped & removed if "|" in b}
            R.check("no 3'-removed novel model (id with '|') in the pooled matrix rows", not bad,
                    f"{len(bad):,} found")

    # 5 ---------------------------------------------------------------------------------------------------------
    def s_merge():
        v = load_verdicts(cat_prefix).verdict.value_counts()
        pv = load_verdicts(prod_cat_prefix).verdict.value_counts() if os.path.exists(
            prod_cat_prefix + "_merge_verdicts.tsv") else pd.Series(dtype=int)
        rows = [(k, int(v.get(k, 0)), int(pv.get(k, 0))) for k in VERDICTS]
        rows.append(("kept", int(sum(v.get(k, 0) for k in KEPT_VERDICTS)),
                     int(sum(pv.get(k, 0) for k in KEPT_VERDICTS))))
        R.p(table(rows, ["verdict", "this build", cfg["REF_NAME"]]))
        R.p()
        R.check("merge verdicts reported", None, "production reference 82,910 / 61,975 / 36,453 / 25,577")
        R.h("3' ends of kept alternative_ends models vs the same-chain GENCODE transcript")
        nb = merge_buckets(cat_prefix + "_merge_report.txt")
        pb = {b[0]: b for b in merge_buckets(prod_cat_prefix + "_merge_report.txt")} \
            if os.path.exists(prod_cat_prefix + "_merge_report.txt") else {}
        rows = [(b[0], b[1], f"{b[2]:.1f}%", f"{b[3]:.1f}%",
                 pb.get(b[0], (None, None, None, None))[1],
                 f"{pb[b[0]][2]:.1f}%" if b[0] in pb else "", f"{pb[b[0]][3]:.1f}%" if b[0] in pb else "")
                for b in nb]
        rn = cfg["REF_NAME"]
        R.p(table(rows, ["3' distance", "models", "%", "cumulative %", f"{rn} models", f"{rn} %",
                         f"{rn} cumulative %"]))
        R.p()
        c500 = next((b[3] for b in nb if b[0] == "<=500"), None)
        p500 = pb.get("<=500", (None, None, None, None))[3]
        if c500 is not None:
            R.check("alternative_ends > 500 bp from the GENCODE end", None,
                    f"{100 - c500:.1f}% here vs {100 - p500:.1f}% in {cfg['REF_NAME']}" if p500 is not None
                    else f"{100 - c500:.1f}%")

    # 6 ---------------------------------------------------------------------------------------------------------
    def s_matrix():
        if not cfg["RUN_COUNT"]:
            R.check("matrix not built (catalogue-only build, RUN_COUNT=0)", None,
                    f"catalogue: {cat_prefix}.gtf")
            return
        logs = sorted(glob.glob(f"{out_root}/logs/run_*.log"))
        status, done = None, set()
        for lp in logs:
            txt = open(lp).read()
            for m in re.finditer(r"BY-SAMPLE PIPELINE EXIT: status=(\d+)", txt):
                status = (int(m.group(1)), os.path.basename(lp))
            for m in re.finditer(r"\[\d+/\d+\] (\S+): complete", txt):
                done.add(m.group(1))
        R.check("wrapper exit status 0", status is not None and status[0] == 0,
                f"last exit line: status={status[0]} in {status[1]}" if status else "no exit line found")
        n_samples = len(pd.read_csv(cfg["SAMPLES_TSV"], sep="\t", usecols=["sample"]))
        R.check(f"{n_samples} samples complete", len(done) == n_samples, f"{len(done)}: {', '.join(sorted(done))}")
        mtx = mat_prefix + "_umi_corrected_isoform_matrix.mtx"
        _, nr, nc, nnz = mtx_header(mtx)
        S["mtx"] = (nr, nc, nnz)
        rows = [("this build", nr, nc, nnz)]
        pm = prod_mat_prefix + "_umi_corrected_isoform_matrix.mtx"
        if os.path.exists(pm):
            _, a, b, c = mtx_header(pm)
            rows.append((cfg["REF_NAME"], a, b, c))
        R.p(table(rows, ["pooled matrix", "isoforms", "cells", "nnz"]))
        R.p()
        ncells = len(read_ids(filt + "_cells.txt"))
        R.check("pooled matrix columns == 3endfilt cell universe", nc == ncells, f"{nc:,} vs {ncells:,}")

    # 7 ---------------------------------------------------------------------------------------------------------
    def s_atlas():
        if not cfg["RUN_ATLAS"]:
            R.check("atlas subset not built for this pool (RUN_ATLAS=0)", None,
                    "the 31,583-cell atlas covers the old 12 samples only")
            return
        rows = []
        for tag, p in (("atlas_cells", atlas_prefix), ("atlas_cells_qc20", atlas_prefix + "_qc20")):
            a = json.load(open(p + "_filter_audit.json"))
            S["audit"] = a
            rows.append((tag, a["atlas_cells"], a["matched_cells"], a["missing_cells"],
                         "x".join(map(str, a["cell_filtered_shape"])), a["cell_filtered_nnz"],
                         "x".join(map(str, a["qc20_shape"])), a["qc20_nnz"]))
        R.p(table(rows, ["audit", "atlas cells", "matched", "missing", "cell-filtered shape", "nnz",
                         "qc20 shape", "qc20 nnz"]))
        R.p()
        a = S["audit"]
        R.check("31,583 / 31,583 atlas cells matched, 0 missing",
                a["matched_cells"] == 31_583 and a["missing_cells"] == 0,
                f"matched {a['matched_cells']:,}, missing {a['missing_cells']:,}")
        R.check("qc20 shape", None, f"{a['qc20_shape'][0]:,} isoforms x {a['qc20_shape'][1]:,} cells "
                                    "(production 116,683 x 31,583)")

    # 8 ---------------------------------------------------------------------------------------------------------
    def s_spot():
        dec = load_decisions()
        pres = load_presence()
        genes = [g for g in cfg["SPOT_GENES"].split(",") if g]
        v = load_verdicts(cat_prefix).set_index("transcript_id").verdict
        iso_path = mat_prefix + "_isoforms.txt"
        iso = read_ids(iso_path) if os.path.exists(iso_path) else []
        iso_set = set(iso)
        piso_path = prod_mat_prefix + "_isoforms.txt"
        piso = read_ids(piso_path) if os.path.exists(piso_path) else []
        own = dec.set_index("model_id").n_molecules
        rem_all = dec[(dec.decision != "keep") & dec.reassign.fillna("").str.startswith("compatible")]
        inflow = rem_all.groupby("target_model").n_molecules.sum()
        picks = (dec[(dec.decision == "remove_IP") & dec.gene_name.isin(genes)]
                 .sort_values("n_molecules", ascending=False).groupby("gene_name").head(cfg["SPOT_TOP"]))
        picks = picks.set_index("gene_name").loc[[g for g in genes if g in set(picks.gene_name)]].reset_index()

        def matrix_row(t):
            if not isinstance(t, str) or not t:
                return ""
            for cand in (f"flightcollapse:{t}", t):  # renamed copy first (id clash with GENCODE)
                if cand in iso_set and v.get(t) in KEPT_VERDICTS:
                    return cand
            if v.get(t) == "redundant_with_gencode" and "|" not in t and t in iso_set:
                return t  # represented by the GENCODE transcript of the same id
            return ""

        rows_ids = sorted({matrix_row(t) for t in picks.target_model} - {""})
        new_sum, prod_sum = {}, {}
        if cfg["SPOT_MATRIX_SUMS"] and rows_ids:
            log(f"streaming the new pooled matrix for {len(rows_ids)} target rows")
            new_sum = mtx_row_sums(mat_prefix + "_umi_corrected_isoform_matrix.mtx", iso, rows_ids, cfg["MTX_CHUNK"])
            if piso:
                log("streaming the production pooled matrix for the same rows")
                prod_sum = mtx_row_sums(prod_mat_prefix + "_umi_corrected_isoform_matrix.mtx", piso, rows_ids,
                                        cfg["MTX_CHUNK"])
        rows, all_ok = [], True
        for _, r in picks.iterrows():
            t = r.target_model if isinstance(r.target_model, str) else ""
            absent = r.model_id not in v.index and not ("|" in r.model_id and r.model_id in iso_set)
            post = int(pres.total_umi.get(t, 0)) if t else 0
            moved = r.reassign.startswith("compatible")
            got = (post >= int(r.n_molecules)) if moved else None
            stage_kept = bool(pres.keep.get(t, 0)) if t else False
            mrow = matrix_row(t)
            ok = absent and (got is not False)
            all_ok &= ok
            rows.append((r.gene_name, r.model_id, int(r.n_molecules), r.reassign, t or "-",
                         int(own.get(t, 0)) if t else 0, int(inflow.get(t, 0)) if t else 0, post,
                         "yes" if stage_kept else "no", v.get(t, "-") if t else "-", mrow or "-",
                         new_sum.get(mrow, ""), prod_sum.get(mrow, ""),
                         "PASS" if ok else "FAIL"))
        R.p("Removed model: largest `remove_IP` ends per gene. Target: the kept model its molecules were moved to. "
            "`own` / `re-assigned in` / `post-filter` are flightcollapse-level molecule counts (end_decisions and "
            "the 3endfilt matrix). `merge verdict` and `matrix row` follow the target into the hybrid catalogue; "
            "a target dropped as redundant_with_gencode is represented by the GENCODE transcript. Row UMIs are "
            "whole pooled-matrix totals after re-assignment of reads to the joint catalogue.")
        R.p()
        R.p(table(rows, ["gene", "removed model", "molecules", "fate", "target", "target own",
                         "re-assigned in (all)", "target post-filter", "stage-kept", "merge verdict", "matrix row",
                         "row UMIs (this build)", f"row UMIs ({cfg['REF_NAME']})", "check"]))
        R.p()
        R.check("removed models absent from the catalogue and their molecules on the targets", all_ok,
                f"{len(rows)} removed ends across {picks.gene_name.nunique()} genes")

    # 9 ---------------------------------------------------------------------------------------------------------
    def s_commands():
        cmd_log = f"{out_root}/logs/commands.txt"
        if os.path.exists(cmd_log):
            R.p("From `logs/commands.txt` (driver) — the merge and per-sample builder commands as expanded by the "
                "wrapper are below it.")
            R.p()
            R.p("```")
            R.p(open(cmd_log).read().rstrip())
            R.p("```")
        plus = []
        for lp in sorted(glob.glob(f"{out_root}/logs/*.log")):
            for line in open(lp):
                if line.startswith("+ ") and line not in plus:
                    plus.append(line)
        sample_logs = sorted(glob.glob(f"{out_root}/logs/samples/*.log"))
        if plus:
            R.p()
            R.p("```")
            R.p("".join(plus).rstrip())
            R.p("```")
        R.p()
        R.p("Per-sample counter command (run_pooled_hybrid_by_sample.py, identical to production apart from the "
            "catalogue and cell lists): `isoform_matrix_builder_gencode.py <umi_tsv> <bam_dedup> <merged.gtf> "
            "-o samples/<S>/<S>_joint -t 1 --fuzzy 5 --fallback-tiers bestmatch --bestmatch-bin-size 10000 "
            "--umi-index <sample umi_index> --cell-universe sample_cells/<S>.cells.txt --primary-chroms "
            f"--isolate-contigs` (no --source-priority). Logs: {len(sample_logs)} files in `logs/samples/`.")

    R.section("1 · Native 3' handling was off", s_native)
    R.section("2 · 3'-end filter output used as input", s_filter_integrity)
    R.section("3 · Models at each step", s_counts)
    R.section("4 · Catalogue membership", s_membership)
    R.section("5 · Merge with GENCODE v49", s_merge)
    R.section("6 · Matrix", s_matrix)
    R.section("7 · Atlas-cell subset + qc20", s_atlas)
    R.section("8 · Spot check: large internal-priming removals", s_spot)
    R.section("9 · Commands run", s_commands)

    n = S.get("n", {})
    head = [
        "# Hybrid catalogue + matrices: 3'-end filter, native 3' off, stage filter, production merge",
        "",
        f"Written {time.strftime('%Y-%m-%d %H:%M')} by summarize_3endfilt_stagefilt_build.py.",
        "",
    ] + ([cfg["NOTE"], ""] if cfg["NOTE"] else []) + [
        f"Build root `{out_root}`; samples `{cfg['SAMPLES_TSV']}`; reference build ({cfg['REF_NAME']}) "
        f"`{cfg['PROD_ROOT']}`.",
        "",
        "Processing: flightcollapse 0.6.3 with native 3' handling off "
        "(`flightcollapse_063_dedup_no3p`), then the pooled 3'-end filter (`flightcollapse_063_dedup_no3p_3endfilt`, "
        "re-assigned molecules included), then the production stage filter on the post-filter counts "
        f"(`{os.path.basename(cfg['STAGE_DIR'])}`), then the production GENCODE v49 merge (redundant models dropped, "
        "no source priority) and the production by-sample matrix wrapper. Cell universe: "
        "`organoids_pooled.3endfilt_cells.txt`.",
        "",
    ]
    if n:
        head += [f"Models: {n['no3p']:,} → {n['keep']:,} (3' filter) → {n['stage']:,} (stage filter) → "
                 f"{n['merge_kept']:,} kept after merge.", ""]
    if "mtx" in S:
        head += [f"Pooled matrix: {S['mtx'][0]:,} isoforms × {S['mtx'][1]:,} cells, {S['mtx'][2]:,} nnz.", ""]
    if "audit" in S:
        a = S["audit"]
        head += [f"Atlas subset: {a['matched_cells']:,} / {a['atlas_cells']:,} cells matched; qc20 "
                 f"{a['qc20_shape'][0]:,} × {a['qc20_shape'][1]:,}.", ""]
    fails = [s for s in R.status if s[0] == "FAIL"]
    head += [f"Checks: {sum(s[0] == 'PASS' for s in R.status)} PASS, {len(fails)} FAIL, "
             f"{sum(s[0] == 'INFO' for s in R.status)} INFO."]
    head += [f"- FAIL: {s[1]}" + (f" ({s[2]})" if s[2] else "") for s in fails]

    out = cfg["OUTPUT"] or os.path.join(out_root, "SUMMARY.md")
    with open(out, "w") as fh:
        fh.write("\n".join(head + R.lines) + "\n")
    log(f"wrote {out}: {len(fails)} FAIL")
    for s in R.status:
        print(f"  {s[0]:4s}  {s[1]}" + (f"  [{s[2]}]" if s[2] else ""))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
