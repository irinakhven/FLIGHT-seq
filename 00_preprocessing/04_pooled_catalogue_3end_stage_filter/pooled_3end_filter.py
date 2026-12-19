#!/usr/bin/env python3
"""3'-end filter for the pooled no-3'-collapse flightcollapse 0.6.3 run.

Every model end of the no-collapse run is scored by evaluate_fc_terminal_ends.py (BD-aware molecule parser, pooled
preset): its own molecules' modal end, non-templated tail lengths, genomic A-tract / A-SNR at the end, PAS hexamer,
PolyA_DB v4.1 strong / PolyASite 2.0 within 10 bp. Decision per end:

  remove_IP          verdict internal_priming, oligo_only_no_tract or real_with_IP_mixture
                     (except a mixture with a database site AND a canonical PAS: kept, reason mixture+database+PAS)
                     (internal-priming evidence wins even when the end has a database site / PAS)
  keep               otherwise, if   PolyA_DB strong or PolyASite site within 10 bp
                               or    canonical PAS (AATAAA / ATTAAA, -40..-10) and >= 15% molecules with >= 35 A tail
  remove_unsupported everything else (ambiguous / supported / low-information ends without that support)
  not_evaluated      no parsed molecules (kept, configurable)

Molecules of removed ends are reassigned to a kept model of the same gene that the removed model is a truncation of
(exon structures from the run's GTF): the removed model's introns form a contiguous block of the kept model's
introns and its 3' end lies in the kept exon that follows (an internal misprime truncates a longer molecule); a
mono-exon end must sit inside the kept model without crossing one of its introns. Among compatible kept models whose
end lies 3'-ward the one with most molecules is chosen (else among the 5'-ward ones). No compatible kept model ->
molecules dropped.

Stages
  decide   -> end_decisions.tsv.gz (one row per no-collapse model: metrics, decision, target, distance)
  apply    -> filtered GTF, models table, isoforms/metadata, cells x models matrix with reassigned counts
  report   -> SUMMARY.md + decision tables (uses the default pooled run's evaluation for comparison)
  all

  python pooled_3end_filter.py all
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import argparse
import gzip
import os
import re
import shutil
import time

import numpy as np
import pandas as pd

# ---------------------------------------------------------------- CONFIG --------------------------------------
POOLED = f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/pooled"
CONFIG = dict(
    PREFIX="organoids_pooled",
    RUN_DIR=f"{POOLED}/flightcollapse_063_dedup_no3p",           # no-collapse run (run_no3p_pooled.sh)
    DEFAULT_DIR=f"{POOLED}/flightcollapse_063_dedup",             # production pooled run, for the report only
    EVAL_DIR=f"{POOLED}/evaluation_no3p",                         # evaluate_fc_terminal_ends.py --preset pooled
    ZONES=f"{_FLIGHTSEQ_DATA}/utr3_analysis/terminal_parser_20261021/classified/sites_classified.{{contig}}.tsv.gz",
    OUT_DIR=f"{POOLED}/flightcollapse_063_dedup_no3p_3endfilt",
    OUT_PREFIX="organoids_pooled.3endfilt",
    # decision rule
    IP_VERDICTS=("internal_priming", "oligo_only_no_tract", "real_with_IP_mixture"),
    MIXTURE_RESCUE=True,           # ...except mixtures with a database site AND a canonical PAS (kept)
    MIXTURE_RESCUE_VERDICTS=("real_with_IP_mixture",),
    KEEP_DB=True,                  # PolyA_DB strong or PolyASite within 10 bp (evaluator EXT_BP) keeps an end
    KEEP_PAS_RANKS=(0, 1),         # evaluator PAS_VARIANTS index: 0 AATAAA, 1 ATTAAA
    KEEP_PAS_MIN_FRAC_LONG=0.15,   # ... together with this share of >= 35 nt non-templated tails
    KEEP_NOT_EVALUATED=True,
    # reassignment
    MAX_REASSIGN_BP=None,          # None = any distance along the same intron chain
    REASSIGN_PICK="most_molecules",   # among compatible kept models on the chosen side: "most_molecules" | "nearest"
    EXON_TOL=10,                   # bp slack when testing that an end lies inside an exon / span crosses no intron
    ZONE_BP=20,
    MTX_CHUNK=20_000_000,
)
# ---------------------------------------------------------------------------------------------------------------

DECISIONS = ["keep", "remove_IP", "remove_unsupported", "not_evaluated_kept", "not_evaluated_removed"]


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


def run_file(d, prefix, suffix):
    for c in (os.path.join(d, prefix + suffix), os.path.join(d, prefix + suffix + ".gz")):
        if os.path.exists(c):
            return c
    raise FileNotFoundError(os.path.join(d, prefix + suffix))


def opener(p, mode="rt"):
    return gzip.open(p, mode) if p.endswith(".gz") else open(p, mode)


# ---------------------------------------------------------------- decide ---------------------------------------
def decide_rows(ev, cfg):
    db = ((ev.polyadb_strong == 1) | (ev.polyasite == 1)) if cfg["KEEP_DB"] else pd.Series(False, index=ev.index)
    canon = ev.pas_rank.isin(cfg["KEEP_PAS_RANKS"])
    pas = canon & (ev.frac_long >= cfg["KEEP_PAS_MIN_FRAC_LONG"])
    # a real + internal-priming mixture is kept when the site has a database entry AND a canonical PAS
    mix_rescue = (ev.verdict.isin(cfg["MIXTURE_RESCUE_VERDICTS"]) & db & canon) if cfg["MIXTURE_RESCUE"] \
        else pd.Series(False, index=ev.index)
    ip = ev.verdict.isin(cfg["IP_VERDICTS"]) & ~mix_rescue
    evaluated = ev.verdict.notna()
    ne = "not_evaluated_kept" if cfg["KEEP_NOT_EVALUATED"] else "not_evaluated_removed"
    dec = np.select([~evaluated, ip, mix_rescue | db | pas], [ne, "remove_IP", "keep"], "remove_unsupported")
    why = np.select([~evaluated, ip, mix_rescue, db & pas, db, pas],
                    ["no parsed molecules", "verdict:" + ev.verdict.astype(str), "mixture+database+PAS",
                     "database+PAS", "database", "PAS+long tail"], "no database site, no PAS+long tail")
    return dec, why


def load_structures(gtf_path, wanted):
    """GTF exon records -> {transcript_id: [(start0, end), ...]} (0-based half-open, sorted)."""
    rx = re.compile(r'transcript_id "([^"]+)"')
    ex = {}
    with opener(gtf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            t = line.split("\t", 9)
            if len(t) < 9 or t[2] != "exon":
                continue
            mm = rx.search(t[8])
            if mm is None or mm.group(1) not in wanted:
                continue
            ex.setdefault(mm.group(1), []).append((int(t[3]) - 1, int(t[4])))
    return {k: sorted(v) for k, v in ex.items()}


def introns_of(exons):
    return tuple((exons[i][1], exons[i + 1][0]) for i in range(len(exons) - 1))


def compatible(r_int, r_span, r_end, strand, k_int, k_span, tol):
    """Is removed model R a (5'- and/or 3'-) truncation of kept model K?  R's introns must be a contiguous block of
    K's introns and R's 3' end must lie in the K exon that follows R's 3'-most intron (or beyond K's terminal exon).
    A mono-exon R must overlap K's span without crossing any K intron."""
    if r_int:
        if not k_int:
            return False
        try:
            j = k_int.index(r_int[0])
        except ValueError:
            return False
        if k_int[j:j + len(r_int)] != r_int:
            return False
        if strand == "+":
            nxt = j + len(r_int)
            return nxt >= len(k_int) or r_end <= k_int[nxt][0] + tol
        return j == 0 or r_end >= k_int[j - 1][1] - tol
    if r_span[1] <= k_span[0] or r_span[0] >= k_span[1]:
        return False
    return not any(a < r_span[1] - tol and b > r_span[0] + tol for a, b in k_int)


def reassign(m, structures, cfg):
    """target model for every removed end: a compatible kept model (see compatible); nearest kept end 3'-ward of
    the removed end first (an internal misprime truncates a longer molecule), else the nearest 5'-ward one."""
    tgt = np.full(len(m), "", dtype=object)
    dist = np.full(len(m), np.nan)
    how = np.full(len(m), "", dtype=object)
    kept_mask = m.decision.isin(["keep", "not_evaluated_kept"]).values
    maxbp, tol = cfg["MAX_REASSIGN_BP"], cfg["EXON_TOL"]
    ids, strand = m.model_id.values, m.strand.values
    end, st, en = m.end_pos.values, m.start.values, m.end.values
    nmol = m.n_molecules.fillna(0).values
    ints = [introns_of(structures[i]) if i in structures else None for i in ids]
    gid = m.gene_id.fillna("").astype(str).values
    for key, idx in pd.DataFrame(dict(c=m.contig.values, s=strand, g=gid)).groupby(["c", "s", "g"]).indices.items():
        idx = np.asarray(idx)
        rem, kep = idx[~kept_mask[idx]], idx[kept_mask[idx]]
        if len(rem) == 0:
            continue
        kep = kep[[ints[k] is not None for k in kep]]
        for i in rem:
            if ints[i] is None:
                how[i] = "dropped:no_structure_in_gtf"
                continue
            sg = 1 if strand[i] == "+" else -1
            ok = [k for k in kep if compatible(ints[i], (st[i], en[i]), end[i], strand[i], ints[k], (st[k], en[k]), tol)]
            if not ok:
                how[i] = "dropped:no_compatible_kept_model"
                continue
            ok = np.asarray(ok)
            d = (end[ok] - end[i]) * sg              # > 0: kept end lies 3'-ward of the removed end
            down = d > 0
            pool, dd = (ok[down], d[down]) if down.any() else (ok, -d)
            if cfg["REASSIGN_PICK"] == "nearest":
                best = np.lexsort((-nmol[pool], dd))[0]
            else:                                     # most molecules, then nearest
                best = np.lexsort((dd, -nmol[pool]))[0]
            j = pool[best]
            dj = (end[j] - end[i]) * sg
            if maxbp is not None and abs(dj) > maxbp:
                how[i] = "dropped:beyond_max_distance"
                continue
            tgt[i], dist[i] = ids[j], dj
            how[i] = ("compatible_downstream" if dj > 0 else "compatible_upstream") + \
                     ("_same_chain" if ints[j] == ints[i] else "_truncation")
    return tgt, dist, how


def attach_zone_region(df, cfg):
    reg = np.full(len(df), "no_zone", dtype=object)
    for (c, s), idx in df.groupby(["contig", "strand"]).indices.items():
        p = cfg["ZONES"].format(contig=c)
        if not os.path.exists(p):
            continue
        z = pd.read_csv(p, sep="\t", usecols=["strand", "mode_pos", "region"])
        z = z[z.strand == s].sort_values("mode_pos")
        if not len(z):
            continue
        zp = z.mode_pos.values
        pos = df.end_pos.values[idx]
        j = np.clip(np.searchsorted(zp, pos), 1, max(1, len(zp) - 1))
        cand = np.stack([np.clip(j - 1, 0, len(zp) - 1), np.clip(j, 0, len(zp) - 1)], 1)
        d = np.abs(zp[cand] - pos[:, None])
        best = cand[np.arange(len(pos)), d.argmin(1)]
        ok = d.min(1) <= cfg["ZONE_BP"]
        r = z.region.values[best].astype(object)
        r[~ok] = "no_zone"
        reg[idx] = r
    reg = pd.Series(reg).replace({"cds": "cds_or_internal_exon", "exon_internal": "cds_or_internal_exon"})
    return reg.fillna("no_zone").values


def stage_decide(cfg):
    os.makedirs(cfg["OUT_DIR"], exist_ok=True)
    m = pd.read_csv(run_file(cfg["RUN_DIR"], cfg["PREFIX"], ".models.tsv"), sep="\t", low_memory=False,
                    usecols=["model_id", "contig", "strand", "start", "end", "n_exons", "category", "gene_id",
                             "gene_name", "n_molecules", "n_cells"])
    want = {"model_id", "n_mol", "mode_end", "frac_bc", "frac_long", "frac_oligo", "nt_med",
                              "up_tract", "dn_tract", "asnr10_pm20", "pas_rank", "polyadb_strong", "polyasite",
                              "pooled_zone_class", "verdict", "polyasite_types", "polyasite_pas_hexamer", "dn20_pctA"}
    ev = pd.read_csv(os.path.join(cfg["EVAL_DIR"], "models_eval_no3p.tsv.gz"), sep="\t", low_memory=False,
                     usecols=lambda c: c in want)
    m = m.merge(ev, on="model_id", how="left")
    m["end_pos"] = np.where(m.mode_end.notna(), m.mode_end, np.where(m.strand == "+", m.end, m.start)).astype(np.int64)
    m["decision"], m["reason"] = decide_rows(m, cfg)
    removed = set(m.model_id[~m.decision.isin(["keep", "not_evaluated_kept"])])
    log(f"[decide] reading exon structures from the GTF")
    structures = load_structures(run_file(cfg["RUN_DIR"], cfg["PREFIX"], ".gtf"), set(m.model_id))
    log(f"[decide] {len(structures):,} structures; {len(removed):,} removed ends to place")
    m["target_model"], m["reassign_dist"], m["reassign"] = reassign(m, structures, cfg)
    m.loc[m.decision.isin(["keep", "not_evaluated_kept"]), "reassign"] = "kept"
    m["position_class"] = attach_zone_region(m, cfg)
    out = os.path.join(cfg["OUT_DIR"], "end_decisions.tsv.gz")
    m.to_csv(out, sep="\t", index=False)
    t = m.groupby("decision").agg(models=("model_id", "size"), molecules=("n_molecules", "sum"))
    t["%molecules"] = (t.molecules / t.molecules.sum() * 100).round(2)
    log(f"[decide] {len(m):,} models -> {out}\n{t}")
    r = m[~m.decision.isin(["keep", "not_evaluated_kept"])]
    log("[decide] removed ends: molecule fate\n" +
        str(r.groupby(r.reassign.str.split(":").str[0]).n_molecules.sum()))


# ---------------------------------------------------------------- apply ----------------------------------------
def read_mtx_header(path):
    n = 0
    with opener(path) as fh:
        line = fh.readline()
        n += 1
        while line.startswith("%"):
            line = fh.readline()
            n += 1
        r, c, nnz = map(int, line.split())
    return n, r, c, nnz


def stage_apply(cfg):
    od, pre = cfg["OUT_DIR"], os.path.join(cfg["OUT_DIR"], cfg["OUT_PREFIX"])
    m = pd.read_csv(os.path.join(od, "end_decisions.tsv.gz"), sep="\t", low_memory=False)
    kept = m.decision.isin(["keep", "not_evaluated_kept"])
    keep_ids = m.model_id[kept].tolist()
    kset = set(keep_ids)
    target = dict(zip(m.model_id, np.where(kept, m.model_id, m.target_model.fillna(""))))

    # isoform order of the run's matrix -> new index (1-based; 0 = dropped)
    iso = [l.rstrip("\n") for l in open(os.path.join(cfg["RUN_DIR"], f"{cfg['PREFIX']}_isoforms.txt"))]
    new_iso = [i for i in iso if i in kset]
    new_index = {k: j + 1 for j, k in enumerate(new_iso)}
    remap = np.zeros(len(iso) + 1, dtype=np.int64)
    for j, k in enumerate(iso):
        t = target.get(k, k if cfg["KEEP_NOT_EVALUATED"] else "")
        remap[j + 1] = new_index.get(t, 0)
    log(f"[apply] isoforms {len(iso):,} -> {len(new_iso):,}; "
        f"{int((remap[1:] == 0).sum()):,} dropped, {int(sum(1 for k in iso if target.get(k) not in ('', k))):,} reassigned")
    with open(pre + "_isoforms.txt", "w") as fh:
        fh.write("\n".join(new_iso) + "\n")
    meta = pd.read_csv(os.path.join(cfg["RUN_DIR"], f"{cfg['PREFIX']}_isoform_metadata.txt"), sep="\t", low_memory=False)
    meta.set_index("isoform").loc[new_iso].reset_index().to_csv(pre + "_isoform_metadata.txt", sep="\t", index=False)
    shutil.copyfile(os.path.join(cfg["RUN_DIR"], f"{cfg['PREFIX']}_cells.txt"), pre + "_cells.txt")
    mt = pd.read_csv(run_file(cfg["RUN_DIR"], cfg["PREFIX"], ".models.tsv"), sep="\t", low_memory=False)
    mt[mt.model_id.isin(kset)].to_csv(pre + ".models.tsv", sep="\t", index=False)

    # GTF: kept transcripts only
    rx = re.compile(r'transcript_id "([^"]+)"')
    n_in = n_out = 0
    with opener(run_file(cfg["RUN_DIR"], cfg["PREFIX"], ".gtf")) as fi, open(pre + ".gtf", "w") as fo:
        for line in fi:
            if line.startswith("#"):
                fo.write(line)
                continue
            n_in += 1
            mm = rx.search(line)
            if mm is None or mm.group(1) in kset:
                fo.write(line)
                n_out += 1
    log(f"[apply] GTF {n_in:,} -> {n_out:,} records")

    # matrix: cells x models (orientation taken from the header vs the isoform list)
    src = os.path.join(cfg["RUN_DIR"], f"{cfg['PREFIX']}_umi_corrected_isoform_matrix.mtx")
    skip, nr, nc, nnz = read_mtx_header(src)
    model_col = 1 if nc == len(iso) else 0
    if (nc if model_col else nr) != len(iso):
        raise SystemExit(f"matrix {nr}x{nc} does not match {len(iso)} isoforms")
    log(f"[apply] matrix {nr:,} x {nc:,}, {nnz:,} entries; models on {'columns' if model_col else 'rows'}")
    cell_col = 1 - model_col
    keys, vals = [], []
    n_new = len(new_iso)
    for ch in pd.read_csv(src, sep=" ", header=None, skiprows=skip, dtype=np.int64, chunksize=cfg["MTX_CHUNK"],
                          names=["a", "b", "v"]):
        a = ch.values
        mi = remap[a[:, model_col]]
        ok = mi > 0
        keys.append(a[ok, cell_col] * (n_new + 1) + mi[ok])
        vals.append(a[ok, 2])
        log(f"[apply]   read {len(a):,}")
    keys, vals = np.concatenate(keys), np.concatenate(vals)
    uk, inv = np.unique(keys, return_inverse=True)
    sv = np.bincount(inv, weights=vals).astype(np.int64)
    del keys, vals, inv
    cell, mod = uk // (n_new + 1), uk % (n_new + 1)
    out = pre + "_umi_corrected_isoform_matrix.mtx"
    dims = (nr, n_new) if model_col else (n_new, nc)
    with open(out, "w") as fh:
        fh.write("%%MatrixMarket matrix coordinate integer general\n")
        fh.write(f"{dims[0]} {dims[1]} {len(uk)}\n")
        step = cfg["MTX_CHUNK"]
        for s in range(0, len(uk), step):
            a, b = (cell[s:s + step], mod[s:s + step]) if model_col else (mod[s:s + step], cell[s:s + step])
            pd.DataFrame({"a": a, "b": b, "v": sv[s:s + step]}).to_csv(fh, sep=" ", header=False, index=False)
    log(f"[apply] matrix -> {out}: {len(uk):,} entries, {int(sv.sum()):,} UMIs")


# ---------------------------------------------------------------- report ---------------------------------------
def md(df, index=True):
    df = df.copy()
    for c in df.columns:
        if pd.api.types.is_float_dtype(df[c]) and (df[c].dropna() % 1 == 0).all():
            df[c] = df[c].astype("Int64")
    try:
        return df.to_markdown(index=index)
    except ImportError:
        return "```\n" + df.to_string(index=index) + "\n```"


def stage_report(cfg):
    od = cfg["OUT_DIR"]
    m = pd.read_csv(os.path.join(od, "end_decisions.tsv.gz"), sep="\t", low_memory=False)
    tot = m.n_molecules.sum()
    L = [f"# Pooled 3'-end filter ({cfg['PREFIX']}, no 3' collapse)\n",
         "Rule: remove ends whose molecules show internal priming (verdict " + ", ".join(cfg["IP_VERDICTS"]) +
         "; wins over database support, except mixtures with a database site and a canonical PAS, which are kept). Keep an end with a PolyA_DB strong / PolyASite site within 10 bp, or a "
         f"canonical PAS with >= {cfg['KEEP_PAS_MIN_FRAC_LONG']:.0%} long tails. Remove the rest. Molecules of removed "
         "ends go to a kept model the removed model is a truncation of (same introns as a contiguous block, end in the "
         "following exon): the one with most molecules 3'-ward of the removed end, else 5'-ward.\n"]
    t = m.groupby("decision").agg(models=("model_id", "size"), molecules=("n_molecules", "sum"))
    t["% models"] = (t.models / t.models.sum() * 100).round(2)
    t["% molecules"] = (t.molecules / tot * 100).round(2)
    L += ["## Decisions\n", md(t) + "\n"]
    t = m.groupby(["decision", "reason"]).agg(models=("model_id", "size"), molecules=("n_molecules", "sum"))
    t["% molecules"] = (t.molecules / tot * 100).round(2)
    L += ["## Reasons\n", md(t) + "\n"]
    fate = m.reassign.fillna("").str.split(":").str[0]
    t = m.assign(fate=fate).groupby(["decision", "fate"]).n_molecules.sum().unstack(fill_value=0)
    L += ["## Molecule fate\n", md(t) + "\n"]
    dr = m[m.reassign.fillna("").str.startswith("dropped")]
    L += ["## Why molecules were dropped\n", md(dr.groupby("reassign").agg(models=("model_id", "size"),
                                                                         molecules=("n_molecules", "sum"))) + "\n"]
    rd = m[m.reassign.fillna("").str.startswith("compatible")]
    if len(rd):
        q = rd.reassign_dist.abs().quantile([0.5, 0.9, 0.99]).round(0)
        L.append(f"Reassignment distance |bp| (molecule-weighted would be larger for big misprime peaks): "
                 f"median {q.iloc[0]:.0f}, p90 {q.iloc[1]:.0f}, p99 {q.iloc[2]:.0f}\n")
    tr = m[["up_tract", "dn_tract"]].max(axis=1)
    weak = m[(m.decision == "keep") & (m.polyadb_strong != 1) & (m.polyasite == 1) & (tr >= 8)
             & (m.verdict == "low_information")]
    L.append(f"Kept on PolyASite alone, < 5 molecules and on a genomic A-tract >= 8 nt (no verdict possible, kept by "
             f"rule): {len(weak):,} ends, {int(weak.n_molecules.sum()):,} molecules\n")
    t = pd.crosstab(m.category, m.decision, values=m.n_molecules, aggfunc="sum").fillna(0).astype(int)
    L += ["## Molecules by FC category x decision\n", md(t) + "\n"]
    t = pd.crosstab(m.position_class, m.decision, values=m.n_molecules, aggfunc="sum").fillna(0).astype(int)
    L += ["## Molecules by end position x decision\n", md(t) + "\n"]
    dpath = os.path.join(cfg["EVAL_DIR"], "models_eval_default.tsv.gz")
    if os.path.exists(dpath):
        d = pd.read_csv(dpath, sep="\t", low_memory=False, usecols=["model_id", "n_mol", "verdict"])
        g = d.groupby("verdict").n_mol.sum()
        L += ["## Pooled default 0.6.3 run, same verdicts (for comparison)\n",
              md((g / g.sum() * 100).round(2).rename("% molecules").to_frame()) + "\n"]
        n3 = m.groupby("verdict").n_molecules.sum()
        L += ["## No-collapse run verdicts\n", md((n3 / n3.sum() * 100).round(2).rename("% molecules").to_frame()) + "\n"]
    top = m[m.decision == "remove_IP"].sort_values("n_molecules", ascending=False).head(30)
    L += ["## Largest internal-priming ends removed\n",
          md(top[["model_id", "gene_name", "category", "n_molecules", "verdict", "frac_long", "up_tract",
                  "polyadb_strong", "polyasite", "reassign", "target_model", "reassign_dist"]], index=False) + "\n"]
    open(os.path.join(od, "SUMMARY.md"), "w").write("\n".join(L))
    log(f"[report] {od}/SUMMARY.md")


def add_run_args(ap):
    """Command-line overrides so the same filter runs on one sample of the postprocess pipeline."""
    ap.add_argument("--prefix", help="run prefix, e.g. BD117c (default: CONFIG PREFIX)")
    ap.add_argument("--run-dir", help="no-3'-collapse run directory")
    ap.add_argument("--default-dir", help="production run directory (report only)")
    ap.add_argument("--eval-dir", help="evaluate_fc_terminal_ends.py output directory")
    ap.add_argument("--out-dir")
    ap.add_argument("--out-prefix", help="default: <prefix>.3endfilt")


def apply_run_args(cfg, a):
    for k, v in (("PREFIX", a.prefix), ("RUN_DIR", a.run_dir), ("DEFAULT_DIR", a.default_dir),
                 ("EVAL_DIR", a.eval_dir), ("OUT_DIR", a.out_dir)):
        if v:
            cfg[k] = v
    cfg["OUT_PREFIX"] = a.out_prefix or (f"{a.prefix}.3endfilt" if a.prefix else cfg["OUT_PREFIX"])
    return cfg


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["decide", "apply", "report", "all"])
    add_run_args(ap)
    a = ap.parse_args()
    cfg = apply_run_args(dict(CONFIG), a)
    if a.stage in ("decide", "all"):
        stage_decide(cfg)
    if a.stage in ("apply", "all"):
        stage_apply(cfg)
    if a.stage in ("report", "all"):
        stage_report(cfg)


if __name__ == "__main__":
    main()
