"""
fc_atlas_core.py
================
The multi-sample atlas with the POOLED flightcollapse models as the isoform layer.

Cells, refined cell types and the gene layer (with its embeddings) are taken from an
existing GENCODE atlas (default n12_b05eb43a), so the two analyses are directly comparable
cell for cell. The isoform layer is rebuilt:

  counts   the pooled run's UMI matrix (stage-filtered catalogue by default) for exactly
           those cells; pooled barcodes are "<sample>:<barcode>" (SAMPLE_ALIASES maps atlas
           sample names to pooled ones, e.g. BD45 -> BD45_FS_ctrl)
  var      fc_annotation: readable name, gene (reference or novel locus), flightcollapse and
           SQANTI3 category, novelty class + summary, MANE flag
  filter   as the GENCODE atlas: expressed in >= MIN_CELLS_PER_ISOFORM_SAMPLE cells of >= 1
           sample, and in >= MIN_CELLS_ISOFORM cells overall
  embed    atlas_core._embed with the base atlas's parameters (HVGs per sample, PCA, Harmony,
           UMAP, Leiden)

Alongside, in the format repro_extract.py writes, per sample (all catalogue models, not only
the filtered ones): isoform and gene pseudobulk, per cell type, QC flag, manifest -> input for
fc_events.py and fc_repro.py.

    python fc_atlas_core.py            # build (cached; FORCE=1 to rebuild)
"""
from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

HERE = Path(__file__).resolve().parent

# ============================== CONFIG ======================================
CONFIG = {
    "PIPELINE_DIR": f"{_FLIGHTSEQ_DATA}/oranoids_matrices/gencode_as_pipeline",
    "BASE_ATLAS": "n12_b05eb43a",            # GENCODE atlas whose cells / labels / gene layer are reused
    "POOLED_DIR": f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/pooled/flightcollapse_063_dedup",
    "PREFIX": "organoids_pooled",
    "CATALOGUE": "stagefilt",                # "stagefilt" | "all"
    "SAMPLE_ALIASES": {"BD45": "BD45_FS_ctrl"},   # atlas sample -> pooled barcode prefix
    "BARCODE_SEP": ":",
    "OUT_ROOT": str(HERE / "fc_atlas"),
    "ANNOTATION_DIR": None,                  # default fc_annotation_<CATALOGUE>/ next to this file
    "CELLTYPE_KEY": "cell_type",             # refined labels from the base atlas tables/cell_labels.tsv.gz
    "MIN_CELLS_PER_ISOFORM_SAMPLE": 20,      # = qc_pass in a sample (sclr QC: isoform in >= 20 cells)
    "MIN_CELLS_ISOFORM": 20,                 # overall, as atlas_core
    "EXCLUDE_CATEGORIES": [],                # e.g. ["INFERRED"] to keep hypothetical models out of the atlas
    "EMBED_FROM_BASE": True,                 # N_HVG_ISO, N_PCS, ... from the base atlas manifest
    "N_HVG_ISO": 5000, "N_PCS": 40, "N_NEIGHBORS": 20, "UMAP_MIN_DIST": 0.3, "LEIDEN_RES": 0.8,
    "INTEGRATION": "harmony", "SEED": 0,
    "CHUNK": 20_000_000,
}
# ============================================================================


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def resolve_cfg(**overrides):
    cfg = dict(CONFIG)
    unknown = set(overrides) - set(cfg)
    if unknown:
        raise KeyError(f"unknown fc atlas config keys: {sorted(unknown)}")
    cfg.update(overrides)
    if "ANNOTATION_DIR" not in overrides:          # one annotation per catalogue, never mixed
        cfg["ANNOTATION_DIR"] = str(HERE / f"fc_annotation_{cfg['CATALOGUE']}")
    base = Path(cfg["PIPELINE_DIR"]) / "atlas" / cfg["BASE_ATLAS"]
    man = base / "atlas_manifest.json"
    if cfg["EMBED_FROM_BASE"] and man.exists():
        bc = json.loads(man.read_text()).get("config", {})
        for k in ("N_HVG_ISO", "N_PCS", "N_NEIGHBORS", "UMAP_MIN_DIST", "LEIDEN_RES", "INTEGRATION", "SEED"):
            if k in bc and k not in overrides:
                cfg[k] = bc[k]
    return cfg


def matrix_files(cfg):
    d, p = Path(cfg["POOLED_DIR"]), cfg["PREFIX"]
    stem = f"{p}.stagefilt" if cfg["CATALOGUE"] == "stagefilt" else p
    return {"mtx": d / f"{stem}_umi_corrected_isoform_matrix.mtx", "cells": d / f"{stem}_cells.txt",
            "isoforms": d / f"{stem}_isoforms.txt"}


def tag(cfg):
    keys = ["BASE_ATLAS", "CATALOGUE", "MIN_CELLS_PER_ISOFORM_SAMPLE", "MIN_CELLS_ISOFORM", "EXCLUDE_CATEGORIES",
            "N_HVG_ISO", "N_PCS", "N_NEIGHBORS", "UMAP_MIN_DIST", "LEIDEN_RES", "INTEGRATION", "SEED", "CELLTYPE_KEY"]
    blob = json.dumps({k: cfg[k] for k in keys}, sort_keys=True, default=str)
    return f"fc_{cfg['BASE_ATLAS']}_{cfg['CATALOGUE']}_{hashlib.sha1(blob.encode()).hexdigest()[:6]}"


def atlas_paths(cfg):
    d = Path(cfg["OUT_ROOT"]) / tag(cfg)
    base = Path(cfg["PIPELINE_DIR"]) / "atlas" / cfg["BASE_ATLAS"]
    return {"dir": d, "iso": d / "atlas_iso.h5ad", "manifest": d / "atlas_manifest.json",
            "tables": d / "tables", "repro_data": d / "repro_data", "repro_results": d / "repro_results",
            "events": d / "events", "base_dir": base, "base_gene": base / "atlas_gene.h5ad",
            "base_labels": base / "tables" / "cell_labels.tsv.gz"}


# ------------------------------------------------------------------ loading
def load_gene(cfg):
    """Base atlas gene layer with the refined labels (cell_type, subcluster, ...)."""
    import anndata as ad
    P = atlas_paths(cfg)
    g = ad.read_h5ad(P["base_gene"])
    if P["base_labels"].exists():
        lab = pd.read_csv(P["base_labels"], sep="\t", index_col=0).reindex(g.obs_names)
        miss = int(lab.isna().all(axis=1).sum())
        if miss:
            log(f"WARNING: {miss} atlas cells lack refined labels; keeping their original cell_type")
        if "cell_type" in lab:
            g.obs["cell_type_original"] = g.obs["cell_type"].astype(str)
            g.obs["cell_type"] = lab["cell_type"].fillna(g.obs["cell_type"].astype(str)).astype(str).values
        for c in ("subcluster",):
            if c in lab:
                g.obs[c] = lab[c].astype(str).values
    else:
        log(f"WARNING: {P['base_labels']} missing: using the base atlas's unrefined cell types")
    return g


def pooled_cell_ids(obs_names, cfg):
    sep, al = cfg["BARCODE_SEP"], cfg["SAMPLE_ALIASES"]
    out = []
    for c in obs_names:
        s, b = str(c).split(":", 1)
        out.append(f"{al.get(s, s)}{sep}{b}")
    return out


def read_matrix_for_cells(files, wanted, chunk):
    """Rows of the pooled cells x models MatrixMarket for `wanted` pooled cell ids (in that order)."""
    cells = pd.read_csv(files["cells"], header=None, sep="\t", dtype=str)[0].to_numpy()
    isos = pd.read_csv(files["isoforms"], header=None, sep="\t", dtype=str)[0].to_numpy()
    pos = pd.Series(np.arange(len(cells)), index=cells)
    pos = pos[~pos.index.duplicated()]
    idx = pos.reindex(wanted)
    if idx.isna().any():
        miss = [w for w, i in zip(wanted, idx) if pd.isna(i)]
        raise RuntimeError(f"{len(miss)} atlas cells absent from the pooled matrix, e.g. {miss[:3]} "
                           "(check SAMPLE_ALIASES / BARCODE_SEP)")
    rowmap = np.full(len(cells), -1, dtype=np.int64)
    rowmap[idx.astype(np.int64).to_numpy()] = np.arange(len(wanted))
    with open(files["mtx"]) as fh:
        nh = 0
        for line in fh:
            nh += 1
            if not line.startswith("%"):
                dims = tuple(int(x) for x in line.split())
                break
    if dims[0] != len(cells) or dims[1] != len(isos):
        raise RuntimeError(f"matrix dims {dims[:2]} vs {len(cells)} cells / {len(isos)} isoforms: "
                           "expected cells x isoforms")
    R, Cc, V = [], [], []
    t0 = time.time()
    n = 0
    for df in pd.read_csv(files["mtx"], sep=" ", header=None, skiprows=nh, names=["r", "c", "v"],
                          dtype={"r": np.int64, "c": np.int32, "v": np.float32}, chunksize=chunk):
        r = rowmap[df["r"].to_numpy() - 1]
        k = r >= 0
        R.append(r[k]); Cc.append(df["c"].to_numpy()[k] - 1); V.append(df["v"].to_numpy()[k])
        n += len(df)
        log(f"   matrix: {n:,} entries read ({time.time() - t0:.0f}s)")
    X = sparse.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(Cc))),
                          shape=(len(wanted), len(isos)), dtype=np.float32)
    X.sum_duplicates()
    return X, isos


def _indicator(labels):
    cats = sorted(pd.unique(labels))
    k = {c: i for i, c in enumerate(cats)}
    M = sparse.csr_matrix((np.ones(len(labels)), ([k[c] for c in labels], np.arange(len(labels)))),
                          shape=(len(cats), len(labels)))
    return cats, M


def write_repro_inputs(X, iso_ids, gene_ad, cfg, P):
    """repro_extract-format pseudobulk per sample: isoforms (all catalogue models), genes."""
    obs = gene_ad.obs
    G = gene_ad.layers["counts"] if "counts" in gene_ad.layers else gene_ad.X
    G = sparse.csr_matrix(G)
    out_root = P["repro_data"]
    for s in pd.unique(obs["sample"].astype(str)):
        rows = np.flatnonzero(obs["sample"].astype(str).to_numpy() == s)
        labels = obs[cfg["CELLTYPE_KEY"]].astype(str).to_numpy()[rows]
        cats, M = _indicator(labels)
        Xs = X[rows]
        tot = np.asarray(Xs.sum(0)).ravel()
        ncell = np.asarray((Xs > 0).sum(0)).ravel()
        ct = np.asarray((M @ Xs).todense())
        nz = tot > 0
        qc = ncell >= cfg["MIN_CELLS_PER_ISOFORM_SAMPLE"]
        d = out_root / s
        d.mkdir(parents=True, exist_ok=True)
        iso = pd.DataFrame({"transcript_id": iso_ids, "total": tot.astype(np.int64), "n_cells": ncell.astype(np.int64),
                            "qc_pass": qc})
        for k, c in enumerate(cats):
            iso[f"ct|{c}"] = ct[k].astype(np.int64)
        iso.loc[nz].to_csv(d / f"{s}_iso_pseudobulk.tsv.gz", sep="\t", index=False)
        Gs = G[rows]
        gtot = np.asarray(Gs.sum(0)).ravel()
        gct = np.asarray((M @ Gs).todense())
        gene = pd.DataFrame({"gene": gene_ad.var_names.astype(str), "total": gtot.astype(np.int64),
                             "n_cells": np.asarray((Gs > 0).sum(0)).ravel().astype(np.int64)})
        for k, c in enumerate(cats):
            gene[f"ct|{c}"] = gct[k].astype(np.int64)
        gene.loc[gtot > 0].to_csv(d / f"{s}_gene_pseudobulk.tsv.gz", sep="\t", index=False)
        obs.iloc[rows][[c for c in (cfg["CELLTYPE_KEY"], "cell_type_original", "sample_leiden") if c in obs]] \
            .rename_axis("barcode").to_csv(d / f"{s}_cells.tsv.gz", sep="\t")
        man = {"sample": s, "n_cells": int(len(rows)), "celltype_key": cfg["CELLTYPE_KEY"],
               "cell_types": {k_: int(v) for k_, v in pd.Series(labels).value_counts().items()},
               "n_isoforms_nonzero": int(nz.sum()), "n_isoforms_qc": int(qc.sum()),
               "iso_umis": int(tot.sum()), "gene_umis": int(gtot.sum()), "source": "pooled flightcollapse"}
        (d / f"{s}_repro_manifest.json").write_text(json.dumps(man, indent=2))
        log(f"   repro input {s}: {len(rows):,} cells, {int(qc.sum()):,} QC'd models, {int(tot.sum()):,} UMIs")


def build(cfg, annotation=None):
    import anndata as ad
    sys.path.insert(0, cfg["PIPELINE_DIR"])
    import atlas_core as ac
    import fc_annotation as fa
    P = atlas_paths(cfg)
    P["dir"].mkdir(parents=True, exist_ok=True); P["tables"].mkdir(exist_ok=True)
    t0 = time.time()
    ann = annotation or fa.load({"OUT_DIR": cfg["ANNOTATION_DIR"]})
    A = ann["models"]
    log(f"base atlas {cfg['BASE_ATLAS']}: loading gene layer + refined labels")
    gene = load_gene(cfg)
    wanted = pooled_cell_ids(gene.obs_names, cfg)
    files = matrix_files(cfg)
    log(f"reading {files['mtx'].name} for {len(wanted):,} atlas cells")
    X, iso_ids = read_matrix_for_cells(files, wanted, cfg["CHUNK"])
    miss = set(iso_ids) - set(A.index)
    if miss:
        log(f"WARNING: {len(miss):,} matrix models not in the annotation (e.g. {sorted(miss)[:3]}); "
            "was fc_annotation built on the same catalogue?")
    log("writing repro inputs (pseudobulk per sample, all catalogue models)")
    write_repro_inputs(X, iso_ids, gene, cfg, P)
    # isoform layer
    ids = pd.Index(iso_ids)
    samples = gene.obs["sample"].astype(str).to_numpy()
    qc_any = np.zeros(len(ids), bool)
    for s in pd.unique(samples):
        nc = np.asarray((X[samples == s] > 0).sum(0)).ravel()
        qc_any |= nc >= cfg["MIN_CELLS_PER_ISOFORM_SAMPLE"]
    nc_all = np.asarray((X > 0).sum(0)).ravel()
    keep = qc_any & (nc_all >= cfg["MIN_CELLS_ISOFORM"]) & ids.isin(A.index)
    if cfg["EXCLUDE_CATEGORIES"]:
        keep &= ~ids.map(A["category"]).isin(cfg["EXCLUDE_CATEGORIES"]).to_numpy()
    Xi = X[:, np.flatnonzero(keep)]
    kept = ids[keep]
    log(f"isoform layer: {int(keep.sum()):,} of {len(ids):,} models pass the QC / cell filters")
    cols = ["transcript_name", "gene_name", "gene_id", "category", "structural_category", "subcategory",
            "novelty_class", "novelty_summary", "mane", "associated_transcript", "reference_transcript_type",
            "n_novel_junctions", "n_novel_sites", "novel_exonic_bp", "n_retained_introns", "n_skipped_exons",
            "chrom", "strand", "start", "end", "n_exons", "novel_locus"]
    var = A.reindex(kept)[[c for c in cols if c in A.columns]].copy()
    var.insert(1, "associated_gene", var.pop("gene_name"))
    var.insert(3, "transcript_type", var["category"])
    for c in var.columns:
        if var[c].dtype == object or var[c].dtype == bool:
            var[c] = var[c].astype(str) if var[c].dtype == object else var[c]
    var["mane"] = var["mane"].astype(bool)
    keep_obs = [c for c in ("barcode", "cell_type", "cell_type_original", "sample_leiden", "week", "week_true",
                            "group", "batch", "chemistry", "sample", "subcluster") if c in gene.obs]
    obs = gene.obs[keep_obs].copy()
    obs["leiden_gene_integrated"] = gene.obs.get("leiden_integrated", pd.Series("na", index=obs.index)).astype(str)
    iso = ad.AnnData(Xi.tocsr(), obs=obs, var=var)
    iso = ac._embed(iso, cfg["N_HVG_ISO"], {**cfg}, "fc isoform")
    iso.uns["atlas"] = {"samples": sorted(pd.unique(samples)), "tag": tag(cfg), "base_atlas": cfg["BASE_ATLAS"],
                        "catalogue": cfg["CATALOGUE"],
                        "config_json": json.dumps({k: v for k, v in cfg.items() if k.isupper()}, default=str)}
    import gencode_as_core as core
    core._sanitize_for_h5ad(iso)
    core.atomic_write_h5ad(iso, P["iso"])
    if P["base_labels"].exists():
        shutil.copy(P["base_labels"], P["tables"] / "cell_labels.tsv.gz")
    man = {"tag": tag(cfg), "base_atlas": cfg["BASE_ATLAS"], "samples": sorted(pd.unique(samples)),
           "n_cells": int(iso.n_obs), "n_models_catalogue": int(len(ids)), "n_isoforms": int(iso.n_vars),
           "category": iso.var["category"].value_counts().to_dict(),
           "novelty_class": iso.var["novelty_class"].value_counts().to_dict(),
           "minutes": round((time.time() - t0) / 60, 1),
           "config": {k: v for k, v in cfg.items() if k.isupper()}}
    P["manifest"].write_text(json.dumps(man, indent=2, default=str))
    log(f"fc atlas written to {P['dir']} in {man['minutes']} min")
    return gene, iso


def load_or_build(cfg, rebuild=False):
    """(gene_ad, iso_ad, samples, paths). gene_ad = base atlas gene layer + refined labels."""
    import anndata as ad
    P = atlas_paths(cfg)
    if P["iso"].exists() and not rebuild:
        log(f"loading fc atlas {P['dir'].name}")
        gene = load_gene(cfg)
        iso = ad.read_h5ad(P["iso"])
        if not iso.obs_names.equals(gene.obs_names):
            raise RuntimeError("fc atlas cells differ from the base atlas cells; rebuild (FORCE=1)")
        for c in ("cell_type", "subcluster"):          # refined labels are authoritative
            if c in gene.obs:
                iso.obs[c] = gene.obs[c].values
    else:
        gene, iso = build(cfg)
    samples = list(pd.unique(gene.obs["sample"].astype(str)))
    return gene, iso, samples, P


def load_hits(cfg):
    """fc reproducibility tables, with the novelty columns joined to the isoform tests."""
    import fc_annotation as fa
    d = atlas_paths(cfg)["repro_results"]
    iso = pd.read_csv(d / "timepoint_isoforms_all_tests.tsv.gz", sep="\t")
    ev = pd.read_csv(d / "timepoint_events_all_tests.tsv.gz", sep="\t") if (d / "timepoint_events_all_tests.tsv.gz").exists() \
        else pd.DataFrame(columns=["event_id", "event_type", "group", "hit", "gene_stable", "fdr", "delta"])
    cat = pd.read_csv(d / "event_catalogue_clean.tsv.gz", sep="\t").set_index("event_id") \
        if (d / "event_catalogue_clean.tsv.gz").exists() else pd.DataFrame()
    A = fa.load({"OUT_DIR": cfg["ANNOTATION_DIR"]})["models"]
    for c in ("category", "structural_category", "novelty_class", "novelty_summary"):
        iso[c] = iso["transcript_id"].map(A[c])
    return iso, ev, cat


if __name__ == "__main__":
    c = resolve_cfg()
    load_or_build(c, rebuild=os.environ.get("FORCE", "0") == "1")
