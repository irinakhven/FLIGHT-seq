"""
atlas_core.py
=============
Common embedding of several long-read samples, built from the QC'd, matched cells
of the gencode_as pipeline, for plotting gene / isoform / PSI patterns of the
cross-sample reproducibility hits.

Two AnnData objects share the same cells (same order):
  gene   raw gene-matrix UMIs  -> gene-based embeddings
  iso    raw GENCODE isoform UMIs (isoforms passing QC in >= 1 included sample)
         -> isoform-based embeddings
Counts come from the RAW matrices over the matched cells, not from the per-sample
h5ad (which only keeps that sample's QC'd isoforms): an isoform that failed QC in
one sample still has its real counts there.

Each object carries two embeddings:
  X_umap_unintegrated   PCA on log-normalised HVGs (HVGs chosen per sample)
  X_umap_integrated     Harmony on that PCA, key = sample
plus Leiden clusters on the integrated graph, and per-cell metadata: sample,
week, group (early / intermediate / adult), batch, per-sample cell type.

The build is cached under ATLAS_DIR/<tag>/, where the tag encodes the sample set
and the main parameters, so changing the selection never reuses a stale object.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gencode_as_core as core  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=DeprecationWarning)

# ============================== CONFIG ======================================
CONFIG = {
    "ATLAS_DIR": str(HERE / "atlas"),
    "METADATA": str(HERE / "sample_metadata.csv"),
    "REPRO_DIR": str(HERE / "repro_results"),
    "INCLUDE_SAMPLES": None,               # None = every sample with a matched h5ad
    "EXCLUDE_SAMPLES": ["10x_FL", "10x_SC"],
    "GROUP_RULE": {20: "early", 38: "adult"},   # nominal week -> group; others intermediate
    "CELLTYPE_KEY": "cell_type_harmonized",
    # embedding parameters (part of the cache tag)
    "MIN_CELLS_ISOFORM": 20,               # isoform kept if expressed in >= this many cells overall
    "N_HVG_GENE": 3000,
    "N_HVG_ISO": 5000,
    "N_PCS": 40,
    "N_NEIGHBORS": 20,
    "UMAP_MIN_DIST": 0.3,
    "LEIDEN_RES": 0.8,
    "INTEGRATION": "harmony",              # "harmony" or None
    "SEED": 0,
}
# ============================================================================


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def resolve_cfg(**overrides):
    cfg = dict(CONFIG)
    unknown = set(overrides) - set(cfg)
    if unknown:
        raise KeyError(f"unknown atlas config keys: {sorted(unknown)}")
    cfg.update(overrides)
    return cfg


# ------------------------------------------------------------------ samples
def sample_metadata(cfg) -> pd.DataFrame:
    """sample, week, week_true, group, batch, chemistry for every discovered sample."""
    found = core.discover_samples(core.CONFIG)
    found = found[found["matched_done"] & ~found["duplicate_name"]]
    meta = pd.read_csv(cfg["METADATA"]) if Path(cfg["METADATA"]).exists() else pd.DataFrame()
    if len(meta):
        meta["sample"] = meta["sample_id"].astype(str).str.replace(r"^BD_", "BD", regex=True)
        meta = meta.drop_duplicates("sample").set_index("sample")
    rows = []
    for s in found["sample"]:
        m = meta.loc[s] if len(meta) and s in meta.index else None
        wk = None if m is None or pd.isna(m.get("age_week_nominal")) else int(m["age_week_nominal"])
        if wk is None and s.startswith("10x"):
            wk = 28
        rows.append({"sample": s, "week": wk,
                     "week_true": None if m is None or pd.isna(m.get("age_week_true")) else float(m["age_week_true"]),
                     "group": cfg["GROUP_RULE"].get(wk, "intermediate") if wk is not None else "unknown",
                     "batch": None if m is None else m.get("organoid_batch"),
                     "chemistry": "10x" if s.startswith("10x") else (None if m is None else m.get("condition_label"))})
    df = pd.DataFrame(rows).set_index("sample")
    return df.sort_values(["week_true", "week"], na_position="last", kind="stable")


def selected_samples(cfg) -> list:
    meta = sample_metadata(cfg)
    s = list(meta.index) if cfg["INCLUDE_SAMPLES"] is None else \
        [x for x in cfg["INCLUDE_SAMPLES"] if x in meta.index]
    missing = set(cfg["INCLUDE_SAMPLES"] or []) - set(meta.index)
    if missing:
        raise KeyError(f"no matched h5ad for: {sorted(missing)}")
    s = [x for x in s if x not in set(cfg["EXCLUDE_SAMPLES"] or [])]
    if len(s) < 2:
        raise ValueError("need at least two samples")
    return s


def cache_tag(samples, cfg) -> str:
    keys = ["MIN_CELLS_ISOFORM", "N_HVG_GENE", "N_HVG_ISO", "N_PCS", "N_NEIGHBORS",
            "UMAP_MIN_DIST", "LEIDEN_RES", "INTEGRATION", "SEED", "CELLTYPE_KEY"]
    blob = json.dumps({"samples": sorted(samples), **{k: cfg[k] for k in keys}}, sort_keys=True)
    return f"n{len(samples)}_{hashlib.sha1(blob.encode()).hexdigest()[:8]}"


def atlas_paths(samples, cfg):
    d = Path(cfg["ATLAS_DIR"]) / cache_tag(samples, cfg)
    return {"dir": d, "gene": d / "atlas_gene.h5ad", "iso": d / "atlas_iso.h5ad",
            "manifest": d / "atlas_manifest.json"}


# ------------------------------------------------------------------ loading
def _read_list(p):
    return pd.read_csv(p, header=None, sep="\t")[0].astype(str).to_numpy()


def _raw_for_cells(mtx, ids, bcs, cells):
    X = mmread(str(mtx)).T.tocsr().astype(np.float32)
    feats, barcodes = _read_list(ids), _read_list(bcs)
    pos = pd.Series(np.arange(len(barcodes)), index=barcodes)
    pos = pos[~pos.index.duplicated()]
    idx = pos.reindex(cells)
    if idx.isna().any():
        raise RuntimeError(f"{int(idx.isna().sum())} matched cells missing from {mtx}")
    return X[idx.astype(int).to_numpy()], feats


def load_sample(sample, cfg):
    import anndata as ad
    sp = core.resolve_sample(sample, core.CONFIG)
    a = ad.read_h5ad(sp.iso_h5ad, backed="r")
    obs = a.obs.copy()
    qc_iso = pd.Index(a.var_names.astype(str))
    a.file.close()
    cells = obs.index.astype(str).to_numpy()
    Xi, iso_ids = _raw_for_cells(sp.iso_matrix, sp.iso_ids, sp.iso_cells, cells)
    Xg, gene_ids = _raw_for_cells(sp.gene_matrix, sp.gene_ids, sp.gene_cells, cells)
    meta = pd.read_csv(sp.iso_meta, sep="\t", low_memory=False)
    ct = cfg["CELLTYPE_KEY"] if cfg["CELLTYPE_KEY"] in obs.columns else "cell_type_simplified"
    o = pd.DataFrame({"barcode": cells,
                      "cell_type": obs[ct].astype(str).to_numpy(),
                      "sample_leiden": obs["leiden"].astype(str).to_numpy() if "leiden" in obs else "na"},
                     index=[f"{sample}:{c}" for c in cells])
    return {"obs": o, "Xi": Xi, "iso_ids": iso_ids, "Xg": Xg, "gene_ids": gene_ids,
            "qc_iso": qc_iso, "meta": meta}


def _stack(blocks, feats_per_block, universe):
    """Row-stack sparse blocks whose columns are different feature lists onto `universe`."""
    col = {f: k for k, f in enumerate(universe)}
    out = []
    for X, feats in zip(blocks, feats_per_block):
        keep = np.array([f in col for f in feats])
        X = X[:, np.flatnonzero(keep)].tocoo()
        cols = np.array([col[f] for f in np.asarray(feats)[keep]])
        out.append(sparse.csr_matrix((X.data, (X.row, cols[X.col])), shape=(X.shape[0], len(universe)),
                                     dtype=np.float32))
    return sparse.vstack(out).tocsr()


# ------------------------------------------------------------------ embedding
def _embed(adata, n_hvg, cfg, label):
    import scanpy as sc
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_hvg, batch_key="sample", flavor="seurat")
    sub = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(sub, max_value=10)
    n_pcs = min(cfg["N_PCS"], sub.n_vars - 1, sub.n_obs - 1)
    sc.tl.pca(sub, n_comps=n_pcs, svd_solver="arpack", random_state=cfg["SEED"])
    adata.obsm["X_pca"] = sub.obsm["X_pca"]
    log(f"{label}: {int(adata.var['highly_variable'].sum()):,} HVGs, {n_pcs} PCs")

    sc.pp.neighbors(adata, n_neighbors=cfg["N_NEIGHBORS"], use_rep="X_pca", random_state=cfg["SEED"])
    sc.tl.umap(adata, min_dist=cfg["UMAP_MIN_DIST"], random_state=cfg["SEED"])
    adata.obsm["X_umap_unintegrated"] = adata.obsm.pop("X_umap")
    sc.tl.leiden(adata, resolution=cfg["LEIDEN_RES"], key_added="leiden_unintegrated",
                 random_state=cfg["SEED"])
    log(f"{label}: unintegrated UMAP done")

    if cfg["INTEGRATION"] == "harmony":
        try:
            import harmonypy
        except ImportError as exc:
            raise ImportError("INTEGRATION='harmony' needs harmonypy "
                              "(pip install harmonypy) or set INTEGRATION=None") from exc
        ho = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, "sample",
                                   random_state=cfg["SEED"], verbose=False)
        Z = np.asarray(ho.Z_corr)
        adata.obsm["X_pca_harmony"] = Z.T if Z.shape[0] != adata.n_obs else Z
        sc.pp.neighbors(adata, n_neighbors=cfg["N_NEIGHBORS"], use_rep="X_pca_harmony",
                        random_state=cfg["SEED"])
        sc.tl.umap(adata, min_dist=cfg["UMAP_MIN_DIST"], random_state=cfg["SEED"])
        adata.obsm["X_umap_integrated"] = adata.obsm.pop("X_umap")
        sc.tl.leiden(adata, resolution=cfg["LEIDEN_RES"], key_added="leiden_integrated",
                     random_state=cfg["SEED"])
        log(f"{label}: Harmony UMAP done")
    # keep the object light: log-normalised X, raw counts layer; drop the graphs
    for k in ("neighbors",):
        adata.uns.pop(k, None)
    for k in ("connectivities", "distances"):
        adata.obsp.pop(k, None) if hasattr(adata, "obsp") else None
    return adata


def build_atlas(samples, cfg):
    import anndata as ad
    paths = atlas_paths(samples, cfg)
    paths["dir"].mkdir(parents=True, exist_ok=True)
    smeta = sample_metadata(cfg).loc[samples]
    t0 = time.time()
    obs, Xi, Xg, iso_feats, gene_feats, qc_union, metas = [], [], [], [], [], set(), []
    for s in samples:
        log(f"loading {s}")
        d = load_sample(s, cfg)
        o = d["obs"]
        for c in ("week", "week_true", "group", "batch", "chemistry"):
            o[c] = smeta.at[s, c]
        o["sample"] = s
        obs.append(o); Xi.append(d["Xi"]); Xg.append(d["Xg"])
        iso_feats.append(d["iso_ids"]); gene_feats.append(d["gene_ids"])
        qc_union.update(d["qc_iso"]); metas.append(d["meta"])
    obs = pd.concat(obs)
    # isoforms: QC'd in >= 1 included sample; genes: union
    iso_universe = sorted(qc_union)
    gene_universe = sorted(set().union(*[set(g) for g in gene_feats]))
    Xi = _stack(Xi, iso_feats, iso_universe)
    Xg = _stack(Xg, gene_feats, gene_universe)
    ncell = np.asarray((Xi > 0).sum(0)).ravel()
    keep = ncell >= cfg["MIN_CELLS_ISOFORM"]
    Xi = Xi[:, np.flatnonzero(keep)]
    iso_universe = list(np.asarray(iso_universe)[keep])
    log(f"combined: {len(obs):,} cells, {len(gene_universe):,} genes, {len(iso_universe):,} isoforms")

    meta = (pd.concat(metas).drop_duplicates("transcript_id").set_index("transcript_id")
            .reindex(iso_universe))
    keep_cols = [c for c in ("transcript_name", "associated_gene", "gene_id", "transcript_type",
                             "mane_select", "ensembl_canonical", "basic") if c in meta.columns]
    var_i = meta[keep_cols].copy()
    for c in var_i.columns:
        if var_i[c].dtype == object:
            var_i[c] = var_i[c].astype(str)
    obs = obs.astype({c: str for c in ("sample", "group", "batch", "chemistry", "cell_type", "sample_leiden")})
    obs["week"] = pd.to_numeric(obs["week"], errors="coerce")
    obs["week_true"] = pd.to_numeric(obs["week_true"], errors="coerce")
    gene = ad.AnnData(Xg, obs=obs.copy(), var=pd.DataFrame(index=pd.Index(gene_universe, dtype=str)))
    iso = ad.AnnData(Xi, obs=obs.copy(), var=var_i)
    gene = _embed(gene, cfg["N_HVG_GENE"], cfg, "gene")
    iso = _embed(iso, cfg["N_HVG_ISO"], cfg, "isoform")
    for a in (gene, iso):
        a.uns["atlas"] = {"samples": list(samples), "tag": cache_tag(samples, cfg),
                          "config_json": json.dumps({k: v for k, v in cfg.items() if k.isupper()}, default=str)}
        core.atomic_write_h5ad(a, paths["gene"] if a is gene else paths["iso"])
    man = {"samples": samples, "n_cells": int(gene.n_obs), "n_genes": int(gene.n_vars),
           "n_isoforms": int(iso.n_vars), "minutes": round((time.time() - t0) / 60, 1),
           "config": {k: v for k, v in cfg.items() if k.isupper()}}
    paths["manifest"].write_text(json.dumps(man, indent=2, default=str))
    log(f"atlas written to {paths['dir']} in {man['minutes']} min")
    return gene, iso


def load_or_build(cfg, rebuild=False):
    import anndata as ad
    samples = selected_samples(cfg)
    paths = atlas_paths(samples, cfg)
    if paths["gene"].exists() and paths["iso"].exists() and not rebuild:
        log(f"loading cached atlas {paths['dir'].name} ({len(samples)} samples)")
        return ad.read_h5ad(paths["gene"]), ad.read_h5ad(paths["iso"]), samples
    gene, iso = build_atlas(samples, cfg)
    return gene, iso, samples


def list_cached(cfg):
    rows = []
    for m in sorted(Path(cfg["ATLAS_DIR"]).glob("*/atlas_manifest.json")):
        j = json.loads(m.read_text())
        rows.append({"tag": m.parent.name, "n_samples": len(j["samples"]), "samples": " ".join(j["samples"]),
                     "n_cells": j["n_cells"], "n_isoforms": j["n_isoforms"]})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ hits / events
def load_hits(cfg):
    """Reproducibility test tables (all tests; filter on 'hit' etc.)."""
    d = Path(cfg["REPRO_DIR"])
    iso = pd.read_csv(d / "timepoint_isoforms_all_tests.tsv.gz", sep="\t")
    ev = pd.read_csv(d / "timepoint_events_all_tests.tsv.gz", sep="\t")
    cat = pd.read_csv(d / "event_catalogue_clean.tsv.gz", sep="\t").set_index("event_id")
    return iso, ev, cat


if __name__ == "__main__":
    # build from the shell:  python atlas_core.py   (uses CONFIG above)
    load_or_build(CONFIG)
