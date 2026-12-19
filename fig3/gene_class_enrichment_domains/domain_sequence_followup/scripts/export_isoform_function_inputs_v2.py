#!/usr/bin/env python3
"""
export_isoform_function_inputs.py
=================================

One-off exporter, run on the IOB VM (scanpy env). Packs everything needed for the
domain-, sequence- and gene-class analysis of the atlas isoform markers into one
small folder (every file < 380 MB, larger ones are split into .partNN chunks).

What it writes to OUT_DIR
-------------------------
  isoform_exons.tsv.gz            exon coordinates of every QC-retained atlas isoform
                                  belonging to a TARGET gene (+ gene_name, gene_id, attrs)
  gencode_target_features.tsv.gz  GENCODE v49 exon/CDS/start/stop rows of TARGET genes
  target_loci.fa.gz               genomic sequence of each TARGET gene locus
                                  (union of catalogue + GENCODE models, +/- FLANK bp)
  pseudobulk_<tag>_celltype.tsv.gz     isoform x cell type: n_cells, sum, mean, frac>0
  pseudobulk_<tag>_sample_celltype.tsv.gz  same, per sample x cell type
  isoform_metadata_<tag>.tsv.gz   copy of the matrix isoform metadata (structural class)
  Pfam-A.hmm.gz(.partNN)          Pfam HMM library (copied / gzipped)
  hgnc_complete_set.txt           HGNC gene groups, locus types, EC
  uniprot_human_reviewed.tsv.gz   UniProt features (signal, TM, domains, motifs, keywords)
  proteinatlas.tsv.zip            HPA protein class + subcellular location
  extra/                          copies of the notebook / helper scripts listed below
  export_manifest.json            what was written, sizes, warnings

Edit CONFIG, then:  python export_isoform_function_inputs.py

v2 (latest atlas): labels read from the h5ad obs; std13 = in_std13 subset of the same h5ad;
reference downloads copied from the previous export; Pfam scanned separately.
Runtime: dominated by streaming the two GTFs (~3 + 2 GB) and loading the h5ad.
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import gzip
import json
import os
import re
import shutil
import sys
import time
import urllib.request
import zipfile
from collections import defaultdict

import numpy as np
import pandas as pd

# =============================================================================
# CONFIG
# =============================================================================
OLD_RUN = (f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline/"
           "hybrid_chain_std13_vs_all19_comparison/79563349dc")
ATLAS = f"{_FLIGHTSEQ_DATA}/all19_atlas/release"
LATEST = (f"{_FLIGHTSEQ_DATA}/"
          "isoform_specific_functional_analysis_latest_atlas")

CONFIG = {
    "OUT_DIR": f"{LATEST}/isoform_function_export",

    # gene universe: every gene in the prefiltered marker table
    "MARKER_TABLE": f"{ATLAS}/comparison_marker_tables/all19_cell_type_isoform_markers.tsv.gz",

    # labels: "obs" = read LABEL_OBS_COL / SAMPLE_OBS_COL from the h5ad;
    # "table" = join CELL_LABELS on LABEL_CELL_COL (previous atlas)
    "LABEL_SOURCE": "obs",
    "LABEL_OBS_COL": "cell_type",
    "SAMPLE_OBS_COL": "sample",
    "CELL_LABELS": None,
    "LABEL_CELL_COL": "cell_id",
    "LABEL_CELLTYPE_COL": "outlier_cell_type",
    "LABEL_SAMPLE_COL": "sample",

    # atlases to pseudobulk  {tag: (h5ad, boolean obs column to subset on or None)}
    "H5ADS": {
        "all19": (f"{ATLAS}/all19_final_atlas.h5ad", None),
        "std13": (f"{ATLAS}/all19_final_atlas.h5ad", "in_std13"),
    },
    "COUNTS_LAYER_CANDIDATES": ["counts", "raw_counts", "umi"],

    # catalogue GTF whose transcript_ids == h5ad var_names (unchanged in the new atlas)
    "JOINT_GTF": (f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063/"
                  "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial/catalogue/"
                  "organoids_pooled_3endfilt_stagefilt_joint_splice_chains.gtf"),
    "ISO_META": {
        "all19": (f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063/"
                  "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial/matrix/"
                  "organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint_isoform_metadata.txt"),
    },
    "GENCODE_GTF": f"{_FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf",
    "GENOME_FA": f"{_FLIGHTSEQ_DATA}/references/refdata-gex-GRCh38-2024-A/fasta/genome.fa",  # needs .fai
    "LOCUS_FLANK": 2000,

    # Pfam is scanned separately (run_pfam_scan.py); downloads reuse the previous export
    "PFAM_CANDIDATES": [os.environ.get("PFAM_HMM", f"{_FLIGHTSEQ_DATA}/references/pfam/Pfam-A.hmm.gz")],
    "COPY_FROM_PREVIOUS": {     # small reference files that do not depend on the atlas
        f"{OLD_RUN}/isoform_function_export/hgnc_complete_set.txt": "hgnc_complete_set.txt",
        f"{OLD_RUN}/isoform_function_export/uniprot_human_reviewed.tsv.gz": "uniprot_human_reviewed.tsv.gz",
        f"{OLD_RUN}/isoform_function_export/proteinatlas.tsv.zip": "proteinatlas.tsv.zip",
        f"{OLD_RUN}/isoform_function_export/pfam_hits.tsv.gz": "pfam_hits_previous.tsv.gz",
    },
    "DOWNLOADS": {},
    "DOWNLOAD_TIMEOUT_S": 600,
    "EXTRA_FILES": [],

    "MAX_FILE_BYTES": 380 * 1024 ** 2,
    "OVERWRITE": False,
}

# =============================================================================
TID_RE = re.compile(r'transcript_id "([^"]+)"')
GNAME_RE = re.compile(r'gene_name "([^"]+)"')
GID_RE = re.compile(r'gene_id "([^"]+)"')
TTYPE_RE = re.compile(r'transcript_type "([^"]+)"')
PID_RE = re.compile(r'protein_id "([^"]+)"')
TAG_RE = re.compile(r'tag "([^"]+)"')
WARN = []


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def warn(msg):
    WARN.append(msg)
    log("WARNING: " + msg)


def out(name):
    return os.path.join(CONFIG["OUT_DIR"], name)


def done(name):
    p = out(name)
    return (not CONFIG["OVERWRITE"]) and (os.path.exists(p) or os.path.exists(p + ".part00"))


def split_if_large(path):
    size = os.path.getsize(path)
    if size <= CONFIG["MAX_FILE_BYTES"]:
        return [path]
    parts = []
    with open(path, "rb") as fh:
        i = 0
        while True:
            chunk = fh.read(CONFIG["MAX_FILE_BYTES"])
            if not chunk:
                break
            p = f"{path}.part{i:02d}"
            with open(p, "wb") as o:
                o.write(chunk)
            parts.append(p)
            i += 1
    os.remove(path)
    log(f"split {os.path.basename(path)} into {len(parts)} parts")
    return parts


# ----------------------------------------------------------------------------- genes
def target_genes():
    m = pd.read_csv(CONFIG["MARKER_TABLE"], sep="\t", usecols=["gene"])
    genes = set(m["gene"].dropna().astype(str))
    log(f"target genes from marker table: {len(genes):,}")
    return genes


# ----------------------------------------------------------------------------- h5ad
def h5ad_varnames(path):
    import anndata as ad
    a = ad.read_h5ad(path, backed="r")
    names = list(map(str, a.var_names))
    a.file.close()
    return names


_ADATA = {}


def _load(h5ad):
    import anndata as ad
    if h5ad not in _ADATA:
        log(f"loading {h5ad}")
        _ADATA.clear()
        _ADATA[h5ad] = ad.read_h5ad(h5ad)
    return _ADATA[h5ad]


def pseudobulk(tag, h5ad, keep_tx, cand_tx, subset=None):
    import anndata as ad
    import scipy.sparse as sp

    f_ct = f"pseudobulk_{tag}_celltype.tsv.gz"
    f_sct = f"pseudobulk_{tag}_sample_celltype.tsv.gz"
    if done(f_ct) and done(f_sct):
        log(f"[{tag}] pseudobulk exists, skipping")
        return
    a = _load(h5ad)
    if subset:
        a = a[a.obs[subset].astype(bool).values]
    log(f"[{tag}] {a.n_obs:,} cells x {a.n_vars:,} isoforms; layers={list(a.layers.keys())}; "
        f"obs={list(a.obs.columns)[:30]}")
    if CONFIG["LABEL_SOURCE"] == "obs":
        ct = a.obs[CONFIG["LABEL_OBS_COL"]].astype(str)
        smp = a.obs[CONFIG["SAMPLE_OBS_COL"]].astype(str)
        frac = 1.0
        log(f"[{tag}] labels from obs['{CONFIG['LABEL_OBS_COL']}']: {ct.value_counts().to_dict()}")
    else:
        lab = pd.read_csv(CONFIG["CELL_LABELS"], sep="\t").set_index(CONFIG["LABEL_CELL_COL"])
        ct = lab[CONFIG["LABEL_CELLTYPE_COL"]].reindex(a.obs_names)
        smp = lab[CONFIG["LABEL_SAMPLE_COL"]].reindex(a.obs_names)
        frac = ct.notna().mean()
        log(f"[{tag}] label match: {frac:.1%}")
    if frac < 0.5:
        for c in ["outlier_cell_type", "cell_type", "celltype", "transferred_cell_type"]:
            if c in a.obs.columns:
                ct = a.obs[c].astype(str)
                warn(f"[{tag}] labels table matched {frac:.1%}; using obs['{c}']")
                break
        for c in ["sample", "sample_id", "batch"]:
            if c in a.obs.columns:
                smp = a.obs[c].astype(str)
                break
    ct = ct.fillna("NA").astype(str).values
    smp = smp.fillna("NA").astype(str).values

    cols = np.where(a.var_names.isin(list(keep_tx)))[0]
    var = a.var_names[cols]
    mats = {}
    layer = next((l for l in CONFIG["COUNTS_LAYER_CANDIDATES"] if l in a.layers), None)
    if layer:
        mats["counts"] = a.layers[layer][:, cols]
    mats["X"] = a.X[:, cols]
    for k in list(mats):
        m = mats[k]
        mats[k] = m.tocsr() if sp.issparse(m) else sp.csr_matrix(m)
    xm = mats["X"]
    sample_vals = xm.data[:1000] if xm.nnz else np.array([0])
    is_int = bool(np.allclose(sample_vals, np.round(sample_vals)))
    log(f"[{tag}] counts layer={layer}; X looks integer={is_int}")

    def group(keys, cand_only):
        uk, codes = np.unique(keys, return_inverse=True)
        G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))),
                          shape=(len(uk), len(codes)))
        ncell = np.asarray(G.sum(1)).ravel()
        if cand_only:
            sel = np.where(var.isin(list(cand_tx)))[0]
        else:
            sel = np.arange(len(var))
        res = {}
        for k, m in mats.items():
            mm = m[:, sel]
            S = (G @ mm).toarray()
            res[f"sum_{k}"] = S
            res[f"mean_{k}"] = S / ncell[:, None]
            if k == "X":
                B = mm.copy()
                B.data = (B.data > 0).astype(np.float32)
                res["frac_expr"] = (G @ B).toarray() / ncell[:, None]
        rows = []
        vsel = var[sel]
        for gi, g in enumerate(uk):
            d = {"group": np.repeat(g, len(sel)), "transcript_id": vsel,
                 "n_cells": np.repeat(int(ncell[gi]), len(sel))}
            for k, v in res.items():
                d[k] = v[gi]
            rows.append(pd.DataFrame(d))
        df = pd.concat(rows, ignore_index=True)
        num = [c for c in df.columns if c.startswith(("sum_", "mean_", "frac"))]
        df = df[(df[num[0]] > 0) | (df.get("frac_expr", 0) > 0)]
        return df

    d1 = group(ct, cand_only=False).rename(columns={"group": "cell_type"})
    d1.to_csv(out(f_ct), sep="\t", index=False, compression="gzip", float_format="%.6g")
    log(f"[{tag}] wrote {f_ct}: {len(d1):,} rows")
    keys = np.char.add(np.char.add(smp.astype(str), "|"), ct.astype(str))
    d2 = group(keys, cand_only=True)
    d2[["sample", "cell_type"]] = d2["group"].str.split("|", n=1, expand=True)
    d2 = d2.drop(columns="group")
    d2.to_csv(out(f_sct), sep="\t", index=False, compression="gzip", float_format="%.6g")
    log(f"[{tag}] wrote {f_sct}: {len(d2):,} rows")


# ----------------------------------------------------------------------------- GTFs
def export_joint_gtf(var_union, genes):
    fn = "isoform_exons.tsv.gz"
    if done(fn):
        log("joint GTF export exists, reading back")
        return pd.read_csv(out(fn), sep="\t")
    log(f"streaming joint GTF ({os.path.getsize(CONFIG['JOINT_GTF'])/1e9:.1f} GB)")
    rows, tx_gene = [], {}
    n = 0
    with open(CONFIG["JOINT_GTF"]) as fh:
        for line in fh:
            n += 1
            if n % 5_000_000 == 0:
                log(f"  {n/1e6:.0f}M lines")
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t", 8)
            if len(p) < 9 or p[2] != "exon":
                continue
            m = TID_RE.search(p[8])
            if not m or m.group(1) not in var_union:
                continue
            tid = m.group(1)
            gm = GNAME_RE.search(p[8])
            gname = gm.group(1) if gm else ""
            gid = GID_RE.search(p[8])
            rows.append((tid, gname, gid.group(1) if gid else "", p[0], int(p[3]), int(p[4]), p[6]))
    ex = pd.DataFrame(rows, columns=["transcript_id", "gene_name", "gene_id", "chrom", "start", "end", "strand"])
    log(f"  exons for {ex.transcript_id.nunique():,} QC-retained isoforms")
    # gene assignment: gene_name attribute, or SC_<GENE>_hash fallback
    fb = ex["transcript_id"].str.extract(r"^[A-Z]{2}_(.+)_[0-9a-f]{14}$")[0]
    ex["gene_key"] = ex["gene_name"].where(ex["gene_name"].isin(genes), fb)
    ex = ex[ex["gene_key"].isin(genes)]
    log(f"  kept {ex.transcript_id.nunique():,} isoforms of {ex.gene_key.nunique():,} target genes")
    ex.to_csv(out(fn), sep="\t", index=False, compression="gzip")
    return ex


def export_gencode(genes):
    fn = "gencode_target_features.tsv.gz"
    if done(fn):
        log("GENCODE export exists, reading back")
        return pd.read_csv(out(fn), sep="\t")
    log("streaming GENCODE v49 GTF")
    keep_feat = {"transcript", "exon", "CDS", "start_codon", "stop_codon", "Selenocysteine"}
    rows = []
    with open(CONFIG["GENCODE_GTF"]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t", 8)
            if p[2] not in keep_feat:
                continue
            gm = GNAME_RE.search(p[8])
            if not gm or gm.group(1) not in genes:
                continue
            a = p[8]
            tid = TID_RE.search(a)
            rows.append((p[0], p[2], int(p[3]), int(p[4]), p[6], p[7], gm.group(1),
                         GID_RE.search(a).group(1), tid.group(1) if tid else "",
                         (TTYPE_RE.search(a) or [None, ""])[1],
                         (PID_RE.search(a) or [None, ""])[1],
                         ";".join(TAG_RE.findall(a))))
    df = pd.DataFrame(rows, columns=["chrom", "feature", "start", "end", "strand", "frame",
                                     "gene_name", "gene_id", "transcript_id", "transcript_type",
                                     "protein_id", "tags"])
    df.to_csv(out(fn), sep="\t", index=False, compression="gzip")
    log(f"  {len(df):,} GENCODE rows for {df.gene_name.nunique():,} genes")
    return df


# ----------------------------------------------------------------------------- genome
class Fai:
    def __init__(self, fa):
        self.fa = fa
        self.idx = {}
        with open(fa + ".fai") as fh:
            for l in fh:
                c, ln, off, lb, lw = l.split("\t")[:5]
                self.idx[c] = (int(ln), int(off), int(lb), int(lw))
        self.fh = open(fa, "rb")

    def fetch(self, chrom, start0, end):
        ln, off, lb, lw = self.idx[chrom]
        start0, end = max(0, start0), min(ln, end)
        a = off + (start0 // lb) * lw + start0 % lb
        b = off + (end // lb) * lw + end % lb
        self.fh.seek(a)
        return self.fh.read(b - a).replace(b"\n", b"").replace(b"\r", b"").decode().upper(), start0, end


def export_loci(ex, gc):
    """Merged per-gene intervals: each transcript span +/- FLANK, overlapping spans merged.
    (Avoids genome-wide spans for umbrella names such as 'novelGene'.)"""
    fn = "target_loci.fa.gz"
    if done(fn):
        log("loci fasta exists, skipping")
        return
    fai = Fai(CONFIG["GENOME_FA"])
    fl = CONFIG["LOCUS_FLANK"]
    a = (ex.groupby(["gene_key", "chrom", "transcript_id"])
         .agg(start=("start", "min"), end=("end", "max"), strand=("strand", "first"))
         .reset_index().rename(columns={"gene_key": "g"}))
    gt = gc[gc.feature == "transcript"].rename(columns={"gene_name": "g"})
    spans = pd.concat([a[["g", "chrom", "start", "end", "strand"]],
                       gt[["g", "chrom", "start", "end", "strand"]]])
    spans = spans[spans.chrom.isin(fai.idx)]
    n_loc, tot = 0, 0
    tmp = out(fn) + ".tmp"
    with gzip.open(tmp, "wt", compresslevel=4) as o:
        for (g, chrom), sub in spans.groupby(["g", "chrom"]):
            iv = sorted(zip(sub.start - 1 - fl, sub.end + fl, sub.strand))
            merged = []
            for s0, e, st in iv:
                if merged and s0 <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s0, e, st])
            for s0, e, st in merged:
                seq, s0, e = fai.fetch(chrom, s0, e)
                tot += len(seq)
                n_loc += 1
                o.write(f">{g}|{chrom}|{s0}|{e}|{st}\n{seq}\n")
    os.replace(tmp, out(fn))
    log(f"  wrote {n_loc:,} merged loci, {tot/1e6:.0f} Mb")
    split_if_large(out(fn))


# ----------------------------------------------------------------------------- misc
def copy_pfam():
    if done("Pfam-A.hmm.gz"):
        log("Pfam exists, skipping")
        return
    src = next((p for p in CONFIG["PFAM_CANDIDATES"] if os.path.exists(p)), None)
    if src is None:
        log("Pfam: not copied (scan with run_pfam_scan.py)")
        return
    dst = out("Pfam-A.hmm.gz")
    log(f"Pfam: {src}")
    if src.endswith(".gz"):
        shutil.copyfile(src, dst)
    else:
        with open(src, "rb") as i, gzip.open(dst, "wb", compresslevel=6) as o:
            shutil.copyfileobj(i, o, 16 * 1024 ** 2)
    split_if_large(dst)


def downloads():
    for name, url in CONFIG["DOWNLOADS"].items():
        if done(name):
            continue
        log(f"download {name}")
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=CONFIG["DOWNLOAD_TIMEOUT_S"]) as r, \
                    open(out(name) + ".tmp", "wb") as o:
                shutil.copyfileobj(r, o, 4 * 1024 ** 2)
            os.replace(out(name) + ".tmp", out(name))
            split_if_large(out(name))
        except Exception as e:  # noqa
            warn(f"download failed {name}: {e}")


def copy_meta():
    for tag, p in CONFIG["ISO_META"].items():
        fn = f"isoform_metadata_{tag}.tsv.gz"
        if done(fn):
            continue
        if not os.path.exists(p):
            warn(f"missing iso meta {p}")
            continue
        with open(p, "rb") as i, gzip.open(out(fn), "wb") as o:
            shutil.copyfileobj(i, o)
        split_if_large(out(fn))
    os.makedirs(out("extra"), exist_ok=True)
    for p in CONFIG["EXTRA_FILES"]:
        if os.path.exists(p):
            shutil.copy2(p, out(os.path.join("extra", os.path.basename(p))))
        else:
            warn(f"extra file not found {p}")


def main():
    os.makedirs(CONFIG["OUT_DIR"], exist_ok=True)
    t0 = time.time()
    genes = target_genes()
    var_union, per_tag = set(), {}
    for tag, (h, _) in CONFIG["H5ADS"].items():
        if os.path.exists(h):
            per_tag[tag] = set(h5ad_varnames(h))
            var_union |= per_tag[tag]
            log(f"[{tag}] {len(per_tag[tag]):,} var names")
        else:
            warn(f"missing h5ad {h}")
    ex = export_joint_gtf(var_union, genes)
    keep_tx = set(ex["transcript_id"])
    m = pd.read_csv(CONFIG["MARKER_TABLE"], sep="\t")
    cand_genes = set(m.loc[m["is_marker"] & m["isoform_specific"], "gene"])
    cand_tx = set(ex.loc[ex["gene_key"].isin(cand_genes), "transcript_id"])
    log(f"isoform-specific candidate genes: {len(cand_genes)}; their isoforms: {len(cand_tx):,}")
    gc = export_gencode(genes)
    export_loci(ex, gc)
    copy_meta()
    copy_pfam()
    downloads()
    for src, dst in CONFIG.get("COPY_FROM_PREVIOUS", {}).items():
        if os.path.exists(src) and not done(dst):
            shutil.copyfile(src, out(dst))
        elif not os.path.exists(src):
            warn(f"previous file not found {src}")
    for tag, (h, subset) in CONFIG["H5ADS"].items():
        if tag in per_tag:
            try:
                pseudobulk(tag, h, keep_tx, cand_tx, subset)
            except Exception as e:  # noqa
                warn(f"[{tag}] pseudobulk failed: {e!r}")
    files = {}
    for root, _, fs in os.walk(CONFIG["OUT_DIR"]):
        for f in fs:
            p = os.path.join(root, f)
            files[os.path.relpath(p, CONFIG["OUT_DIR"])] = os.path.getsize(p)
    json.dump({"config": CONFIG, "files": files, "warnings": WARN,
               "minutes": round((time.time() - t0) / 60, 1)},
              open(out("export_manifest.json"), "w"), indent=1)
    log(f"done in {(time.time()-t0)/60:.1f} min; {len(WARN)} warnings")
    for w in WARN:
        print("  -", w)


if __name__ == "__main__":
    sys.exit(main())
