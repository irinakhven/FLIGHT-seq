"""
hybrid_atlas.py
===============
The multi-sample atlas with the HYBRID isoform matrix as the isoform layer: reads assigned to
a joint catalogue of GENCODE v49 transcripts + the pooled flightcollapse models that are not
redundant with them (hybrid_matrix_stagefilt/, filtered to the atlas cells).

Cells, refined cell types and the gene layer (with its embeddings) are those of the GENCODE
atlas (BASE_ATLAS), exactly as in fc_atlas_core, so GENCODE, flightcollapse and hybrid isoform
layers compare cell for cell. The isoform layer:

  counts   <MATRIX_DIR>/<PREFIX>[_qc20]_umi_corrected_isoform_matrix.mtx (isoforms x cells),
           columns matched to the atlas cells through the cell metadata (atlas_cell_id)
  var      the hybrid isoform metadata: source (gencode / flightcollapse), SQANTI-style
           structural_category / novelty_class / subcategory, GENCODE tags; for flightcollapse
           models also the readable name, category, novelty class and summary of fc_annotation
           (fc_* columns), and `hybrid_class` = "GENCODE" or the fc novelty class
  filter   as the other atlases: >= MIN_CELLS_PER_ISOFORM_SAMPLE cells in >= 1 sample and
           >= MIN_CELLS_ISOFORM cells overall (the _qc20 matrix already satisfies it)
  embed    atlas_core._embed with the base atlas's parameters (HVGs per sample, PCA, Harmony,
           UMAP, Leiden)

    python hybrid_atlas.py            # build (cached; FORCE=1 to rebuild)

Structure tracks: `track_annotation()` returns an fc_annotation-like object holding the
flightcollapse models (with their novelty marks) plus the GENCODE transcripts of any gene drawn,
read from the GENCODE GTF on demand, so `plot_gene_atlas()` draws both sources in one IGV-like
track (fc_atlas_plots.plot_fc_track): GENCODE rows get a grey "GENC" badge, flightcollapse rows
their usual novelty badge and marks.
"""
from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import hashlib
import json
import os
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
    "FC_DIR": str(HERE),
    "FC_ATLAS": {"BASE_ATLAS": "n12_b05eb43a", "CATALOGUE": "stagefilt"},   # gene layer, labels, fc annotation
    "MATRIX_DIR": f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/hybrid_matrix_stagefilt/matrix_atlas_cells",
    "PREFIX": "organoids_pooled_stagefilt_joint_atlas_cells",
    "MATRIX": "qc20",                         # "qc20" (116,683 models) | "all" (494,713; QC rule applied here)
    "OUT_ROOT": str(HERE / "hybrid_atlas"),
    "MIN_CELLS_PER_ISOFORM_SAMPLE": 20,
    "MIN_CELLS_ISOFORM": 20,
    "EXCLUDE_SOURCES": [],                    # e.g. ["flightcollapse"] = GENCODE models of the joint assignment only
    "EMBED_FROM_BASE": True,                  # N_HVG_ISO, N_PCS, ... from the base atlas manifest
    "N_HVG_ISO": 5000, "N_PCS": 40, "N_NEIGHBORS": 20, "UMAP_MIN_DIST": 0.3, "LEIDEN_RES": 0.8,
    "INTEGRATION": "harmony", "SEED": 0,
    "CHUNK": 20_000_000,
    "ATLAS_TAG": None,                        # fixed cache folder name (None = derived from the parameters; a portable
                                              # copy sets it so moved paths still find the precomputed atlas)
}
GENCODE_BADGE_COLOR = "#7f8c99"
# ============================================================================


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _paths_on_syspath(c):
    for p in (c["PIPELINE_DIR"], c["FC_DIR"]):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))


def resolve_cfg(**overrides):
    cfg = dict(CONFIG)
    unknown = set(overrides) - set(cfg)
    if unknown:
        raise KeyError(f"unknown hybrid atlas config keys: {sorted(unknown)}")
    cfg.update(overrides)
    man = Path(cfg["PIPELINE_DIR"]) / "atlas" / cfg["FC_ATLAS"]["BASE_ATLAS"] / "atlas_manifest.json"
    if cfg["EMBED_FROM_BASE"] and man.exists():
        bc = json.loads(man.read_text()).get("config", {})
        for k in ("N_HVG_ISO", "N_PCS", "N_NEIGHBORS", "UMAP_MIN_DIST", "LEIDEN_RES", "INTEGRATION", "SEED"):
            if k in bc and k not in overrides:
                cfg[k] = bc[k]
    return cfg


def tag(cfg):
    if cfg.get("ATLAS_TAG"):
        return str(cfg["ATLAS_TAG"])
    keys = ["MATRIX_DIR", "PREFIX", "MATRIX", "MIN_CELLS_PER_ISOFORM_SAMPLE", "MIN_CELLS_ISOFORM", "EXCLUDE_SOURCES",
            "N_HVG_ISO", "N_PCS", "N_NEIGHBORS", "UMAP_MIN_DIST", "LEIDEN_RES", "INTEGRATION", "SEED"]
    blob = json.dumps({**{k: cfg[k] for k in keys}, "base": cfg["FC_ATLAS"]}, sort_keys=True, default=str)
    return f"hybrid_{cfg['FC_ATLAS']['BASE_ATLAS']}_{cfg['MATRIX']}_{hashlib.sha1(blob.encode()).hexdigest()[:6]}"


def atlas_paths(cfg):
    d = Path(cfg["OUT_ROOT"]) / tag(cfg)
    stem = cfg["PREFIX"] + ("_qc20" if cfg["MATRIX"] == "qc20" else "")
    m = Path(cfg["MATRIX_DIR"])
    return {"dir": d, "iso": d / "atlas_iso.h5ad", "manifest": d / "atlas_manifest.json",
            "mtx": m / f"{stem}_umi_corrected_isoform_matrix.mtx", "isoforms": m / f"{stem}_isoforms.txt",
            "cells": m / f"{stem}_cells.txt", "cell_meta": m / f"{stem}_cell_metadata.tsv",
            "iso_meta": m / f"{stem}_isoform_metadata.txt"}


# ------------------------------------------------------------------ matrix
def read_matrix(P, cell_order, chunk):
    """cells x isoforms csr for `cell_order` (atlas obs_names). The MatrixMarket file is isoforms x cells;
    its columns are matched to atlas cells through the cell metadata (atlas_cell_id)."""
    isos = pd.read_csv(P["isoforms"], header=None, sep="\t", dtype=str)[0].to_numpy()
    cm = pd.read_csv(P["cell_meta"], sep="\t", dtype={"atlas_cell_id": str, "cell_id": str})
    cells = pd.read_csv(P["cells"], header=None, sep="\t", dtype=str)[0].to_numpy()
    if "atlas_cell_id" in cm and len(cm) == len(cells):
        key = cm.set_index("cell_id")["atlas_cell_id"].reindex(cells).fillna(pd.Series(cells, index=cells)).to_numpy()
    else:
        key = cells
    pos = pd.Series(np.arange(len(key)), index=key)
    idx = pos.reindex(cell_order)
    if idx.isna().any():
        raise RuntimeError(f"{int(idx.isna().sum())} atlas cells absent from {P['cells'].name}")
    colmap = np.full(len(key), -1, dtype=np.int64)
    colmap[idx.astype(np.int64).to_numpy()] = np.arange(len(cell_order))
    with open(P["mtx"]) as fh:
        nh = 0
        for line in fh:
            nh += 1
            if not line.startswith("%"):
                dims = tuple(int(x) for x in line.split())
                break
    if (dims[0], dims[1]) != (len(isos), len(cells)):
        raise RuntimeError(f"matrix dims {dims[:2]} vs {len(isos)} isoforms x {len(cells)} cells")
    R, C, V = [], [], []
    t0, n = time.time(), 0
    for df in pd.read_csv(P["mtx"], sep=" ", header=None, skiprows=nh, names=["i", "c", "v"],
                          dtype={"i": np.int32, "c": np.int64, "v": np.float32}, chunksize=chunk):
        r = colmap[df["c"].to_numpy() - 1]
        k = r >= 0
        R.append(r[k].astype(np.int32)); C.append(df["i"].to_numpy()[k] - 1); V.append(df["v"].to_numpy()[k])
        n += len(df)
        log(f"   matrix: {n:,} entries read ({time.time() - t0:.0f}s)")
    X = sparse.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))),
                          shape=(len(cell_order), len(isos)), dtype=np.float32)
    X.sum_duplicates()
    return X, isos


# ------------------------------------------------------------------ var
def build_var(ids, P, ann=None):
    m = pd.read_csv(P["iso_meta"], sep="\t", low_memory=False).drop_duplicates("transcript_id").set_index("transcript_id")
    v = m.reindex(ids)
    var = pd.DataFrame(index=pd.Index(ids, name=None))
    var["transcript_name"] = v["transcript_name"].fillna(pd.Series(ids, index=ids)).astype(str)
    var["associated_gene"] = v["associated_gene"].astype(str)
    var["gene_id"] = v["gene_id"].astype(str)
    var["source"] = v["source"].fillna("unknown").astype(str)
    for col in ("transcript_type", "gene_type", "structural_category", "novelty_class", "subcategory",
                "associated_transcript", "chrom", "strand", "length", "exons", "mane_select", "ensembl_canonical",
                "basic", "tsl", "level", "reads_fsm", "reads_mono", "reads_recovered"):
        if col in v:
            var[col] = v[col].values
    fc = var["source"] == "flightcollapse"
    var.loc[fc, "transcript_type"] = var.loc[fc, "structural_category"]
    if ann is not None:
        M = ann["models"]
        hit = fc & var.index.isin(M.index)
        mm = M.reindex(var.index[hit])
        var.loc[hit, "transcript_name"] = mm["transcript_name"].astype(str).values
        for src, dst in (("category", "fc_category"), ("novelty_class", "fc_novelty_class"),
                         ("novelty_summary", "novelty_summary")):
            if src in mm:
                var[dst] = ""
                var.loc[hit, dst] = mm[src].astype(str).values
        if (fc & ~var.index.isin(M.index)).any():
            log(f"note: {int((fc & ~var.index.isin(M.index)).sum()):,} flightcollapse models not in the fc annotation")
    var["mane"] = var.get("mane_select", 0).fillna(0).astype(int).astype(bool) if "mane_select" in var else False
    var["hybrid_class"] = np.where(var["source"] == "gencode", "GENCODE",
                                   var.get("fc_novelty_class", var["novelty_class"]).astype(str))
    var.loc[var["hybrid_class"].isin(["", "nan"]), "hybrid_class"] = var["novelty_class"].astype(str)
    for c in var.columns:
        if var[c].dtype == object:
            var[c] = var[c].astype(str)
    return var


# ------------------------------------------------------------------ build / load
def build(cfg):
    import anndata as ad
    _paths_on_syspath(cfg)
    import atlas_core as ac
    import fc_atlas_core as fca
    import fc_annotation as fa
    import gencode_as_core as core
    P = atlas_paths(cfg)
    P["dir"].mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    fcfg = fca.resolve_cfg(PIPELINE_DIR=cfg["PIPELINE_DIR"], **cfg["FC_ATLAS"])
    log(f"base atlas {cfg['FC_ATLAS']['BASE_ATLAS']}: gene layer + refined labels")
    gene = fca.load_gene(fcfg)
    try:
        ann = fa.load({"OUT_DIR": fcfg["ANNOTATION_DIR"]})
    except Exception as exc:          # names / novelty of fc models are optional
        log(f"fc annotation not loaded ({exc}); flightcollapse models keep their ids as names")
        ann = None
    log(f"reading {P['mtx'].name}")
    X, ids = read_matrix(P, list(gene.obs_names), cfg["CHUNK"])
    samples = gene.obs["sample"].astype(str).to_numpy()
    qc_any = np.zeros(len(ids), bool)
    for s in pd.unique(samples):
        qc_any |= np.asarray((X[samples == s] > 0).sum(0)).ravel() >= cfg["MIN_CELLS_PER_ISOFORM_SAMPLE"]
    keep = qc_any & (np.asarray((X > 0).sum(0)).ravel() >= cfg["MIN_CELLS_ISOFORM"])
    var = build_var(list(ids), P, ann)
    if cfg["EXCLUDE_SOURCES"]:
        keep &= ~var["source"].isin(cfg["EXCLUDE_SOURCES"]).to_numpy()
    X = X[:, np.flatnonzero(keep)]
    var = var.iloc[np.flatnonzero(keep)]
    log(f"isoform layer: {int(keep.sum()):,} of {len(ids):,} models pass the QC / cell filters "
        f"({(var['source'] == 'gencode').sum():,} GENCODE, {(var['source'] == 'flightcollapse').sum():,} flightcollapse)")
    keep_obs = [c for c in ("barcode", "cell_type", "cell_type_original", "sample_leiden", "week", "week_true",
                            "group", "batch", "chemistry", "sample", "subcluster") if c in gene.obs]
    obs = gene.obs[keep_obs].copy()
    obs["leiden_gene_integrated"] = gene.obs["leiden_integrated"].astype(str).values
    iso = ad.AnnData(X.tocsr(), obs=obs, var=var)
    iso = ac._embed(iso, cfg["N_HVG_ISO"], {**cfg}, "hybrid isoform")
    iso.uns["atlas"] = {"samples": sorted(pd.unique(samples)), "tag": tag(cfg), "base_atlas": cfg["FC_ATLAS"]["BASE_ATLAS"],
                        "matrix": str(P["mtx"]), "config_json": json.dumps({k: v for k, v in cfg.items() if k.isupper()},
                                                                         default=str)}
    core._sanitize_for_h5ad(iso)
    core.atomic_write_h5ad(iso, P["iso"])
    man = {"tag": tag(cfg), "base_atlas": cfg["FC_ATLAS"]["BASE_ATLAS"], "matrix": str(P["mtx"]),
           "n_cells": int(iso.n_obs), "n_models_matrix": int(len(ids)), "n_isoforms": int(iso.n_vars),
           "source": iso.var["source"].value_counts().to_dict(),
           "hybrid_class": iso.var["hybrid_class"].value_counts().to_dict(),
           "minutes": round((time.time() - t0) / 60, 1), "config": {k: v for k, v in cfg.items() if k.isupper()}}
    P["manifest"].write_text(json.dumps(man, indent=2, default=str))
    log(f"hybrid atlas written to {P['dir']} in {man['minutes']} min")
    return gene, iso


def load_or_build(cfg, rebuild=False):
    """(gene_ad, iso_ad, paths): the base gene layer with refined labels and the hybrid isoform layer."""
    import anndata as ad
    _paths_on_syspath(cfg)
    import fc_atlas_core as fca
    P = atlas_paths(cfg)
    if P["iso"].exists() and not rebuild:
        log(f"loading hybrid atlas {P['dir'].name}")
        gene = fca.load_gene(fca.resolve_cfg(PIPELINE_DIR=cfg["PIPELINE_DIR"], **cfg["FC_ATLAS"]))
        iso = ad.read_h5ad(P["iso"])
        if not iso.obs_names.equals(gene.obs_names):
            raise RuntimeError("hybrid atlas cells differ from the base atlas cells; rebuild (FORCE=1)")
        for c in ("cell_type", "cell_type_original", "subcluster"):
            if c in gene.obs:
                iso.obs[c] = gene.obs[c].values
    else:
        gene, iso = build(cfg)
    return gene, iso, P


# ------------------------------------------------------------------ where the reads go
def _counts(iso_ad):
    X = iso_ad.layers["counts"] if "counts" in iso_ad.layers else iso_ad.X
    return X.tocsr() if sparse.issparse(X) else sparse.csr_matrix(X)


def umi_share(iso_ad, by="sample", col="hybrid_class"):
    """Share of each group's UMIs (obs column `by`) on each class of model (var column `col`)."""
    X = _counts(iso_ad)
    cls = iso_ad.var[col].astype(str).to_numpy()
    cats, inv = np.unique(cls, return_inverse=True)
    G = sparse.csr_matrix((np.ones(len(cls)), (np.arange(len(cls)), inv)), shape=(len(cls), len(cats)))
    per_cell = np.asarray((X @ G).todense())
    df = pd.DataFrame(per_cell, columns=cats)
    df[by] = iso_ad.obs[by].astype(str).to_numpy()
    t = df.groupby(by).sum()
    return t.div(t.sum(1), axis=0)


def cell_source_fraction(iso_ad, source="flightcollapse"):
    """Per cell: share of its isoform UMIs on models of `source`."""
    X = _counts(iso_ad)
    m = (iso_ad.var["source"].astype(str) == source).to_numpy().astype(np.float32)
    tot = np.asarray(X.sum(1)).ravel()
    return np.asarray(X @ m).ravel() / np.maximum(tot, 1)


def gene_source_share(iso_ad, source="flightcollapse", min_umis=500):
    """Per gene: UMIs, number of models of each source, and the share of the gene's UMIs on `source` models."""
    X = _counts(iso_ad)
    tot = pd.Series(np.asarray(X.sum(0)).ravel(), index=iso_ad.var_names)
    v = iso_ad.var
    df = pd.DataFrame({"gene": v["associated_gene"].astype(str), "src": v["source"].astype(str), "umis": tot})
    g = df.groupby("gene").agg(umis=("umis", "sum"), n_models=("umis", "size"))
    s = df[df["src"] == source].groupby("gene").agg(src_umis=("umis", "sum"), src_models=("umis", "size"))
    g = g.join(s).fillna({"src_umis": 0, "src_models": 0})
    g[f"share_{source}"] = g["src_umis"] / g["umis"].clip(lower=1)
    return g[g["umis"] >= min_umis].sort_values(f"share_{source}", ascending=False)


# ------------------------------------------------------------------ structure tracks (GENCODE + fc in one track)
def track_annotation(ann_fc, gtf, gtf_label="GENCODE v49"):
    """fc_annotation-like object: the fc models (with novelty) + GENCODE transcripts added per gene on demand
    (add_gencode). The fc annotation is not modified."""
    import fc_atlas_plots as fp
    fp.NOVELTY_COLORS.setdefault("gencode", GENCODE_BADGE_COLOR)
    fp.NOVELTY_LABELS.setdefault("gencode", f"{gtf_label} transcript")
    h = {k: v for k, v in ann_fc.items() if k not in ("models", "novelty")}
    h["models"] = ann_fc["models"].copy()
    h["novelty"] = dict(ann_fc["novelty"])
    h["_gtf"] = str(gtf)
    h["_gtf_label"] = gtf_label
    h["_genes_added"] = set()
    return h


def add_gencode(hann, iso_ad, ids):
    """Add the GENCODE-source transcripts among `ids` (hybrid var_names) to the track annotation."""
    import gencode_as_plots as gp
    var = iso_ad.var
    todo = [t for t in ids if t in var.index and var.at[t, "source"] == "gencode" and t not in hann["models"].index]
    rows = []
    for gid in pd.unique(var.loc[todo, "gene_id"].astype(str)) if todo else []:
        if gid in hann["_genes_added"]:
            continue
        try:
            st = gp.load_gene_structures(hann["_gtf"], gid)
        except KeyError:
            st = {}
        hann["_genes_added"].add(gid)
        for tid, t in st.items():
            if tid not in var.index or tid in hann["models"].index:
                continue
            ex = sorted(t["exons"])
            rows.append({"transcript_id": tid, "exons": [(a - 1, b) for a, b in ex], "chrom": t["chrom"],
                         "strand": t["strand"], "associated_transcript": "", "category": "GENC",
                         "structural_category": hann["_gtf_label"].replace(" ", "_"),
                         "mane": "MANE_Select" in t.get("tags", set()), "transcript_name": t.get("transcript_name", tid),
                         "gene_id": gid, "gene_name": var.at[tid, "associated_gene"], "n_molecules": 0,
                         "novelty_class": "gencode", "novelty_summary": f"{hann['_gtf_label']} {t.get('transcript_type', '')}".strip()})
            hann["novelty"][tid] = {"junctions": [(e1 + 1, s2 - 1, "annotated") for (s1, e1), (s2, e2) in zip(ex[:-1], ex[1:])],
                                    "skipped_exons": [], "novel_segments": [], "novel_sites": [], "ends": {},
                                    "novelty_class": "gencode",
                                    "summary": f"{hann['_gtf_label']} · {str(t.get('transcript_type', '')).replace('_', ' ')}"}
    if rows:
        add = pd.DataFrame(rows).set_index("transcript_id")
        hann["models"] = pd.concat([hann["models"], add.reindex(columns=hann["models"].columns.union(add.columns))])
    return hann


def plot_gene_atlas(gene_ad, iso_ad, gene, hann, embedding=None, settings=None, title_extra="", include=(), notes=None):
    """atlas_plots.plot_gene_atlas for the hybrid layer: one track with the gene's GENCODE transcripts and
    flightcollapse models (novelty marks on the latter); isoform subtitles give source and class."""
    import atlas_plots as apl
    import fc_atlas_plots as fp
    ids = list(iso_ad.var_names[iso_ad.var["associated_gene"].astype(str) == gene])
    if not ids:
        raise KeyError(f"no hybrid isoforms annotated to {gene!r}")
    add_gencode(hann, iso_ad, ids)
    fp.use_fc_tracks(hann, settings)
    s = {**apl.SETTINGS, **fp.SETTINGS, **(settings or {}),
         "GTF_LABEL": f"hybrid catalogue · {hann['_gtf_label']} + flightcollapse (novelty vs {hann.get('reference_label', 'GENCODE v44')})"}
    v = iso_ad.var
    sub = {t: (f"GENCODE · {str(v.at[t, 'transcript_type']).replace('_', ' ')}" if v.at[t, "source"] == "gencode"
               else f"fc · {v.at[t, 'fc_category'] if 'fc_category' in v else ''} · "
                    f"{fp.NOVELTY_LABELS.get(v.at[t, 'hybrid_class'], v.at[t, 'hybrid_class'])}") for t in ids}
    notes = notes or {}
    sub = {t: s_ + (f"\n{notes[t]}" if t in notes else "") for t, s_ in sub.items()}
    return apl.plot_gene_atlas(gene_ad, iso_ad, gene, gtf=hann, embedding=embedding, settings=s,
                               title_extra=title_extra, include=include, notes=sub)


if __name__ == "__main__":
    c = resolve_cfg()
    load_or_build(c, rebuild=os.environ.get("FORCE", "0") == "1")
