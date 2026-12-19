"""
atlas_compare.py
================
GENCODE vs flightcollapse isoform atlases on the same cells (atlas n12_b05eb43a and its
flightcollapse twin fc_n12_b05eb43a_stagefilt_*): which isoform layer resolves more cell
heterogeneity, and which isoforms mark the clusters of each isoform layer.

Both isoform layers were embedded by atlas_core._embed with identical parameters (HVGs per
sample, PCA, Harmony on sample, k = 20, Leiden 0.8), and the gene layer is shared, so every
difference here comes from the isoform catalogue itself.

  load_atlases           gene layer (refined labels) + both isoform layers, same cell order
  build_graph / leiden   kNN graph on X_pca_harmony (as the atlas), Leiden at any resolution
  cluster_stats          one-vs-rest per cluster for every feature, vectorised on sparse
                         matrices: mean log-norm in / out, % expressing in / out, log2FC, and
                         per-sample consistency (share of samples where the cluster mean is
                         above the rest of the same sample's cells)
  resolution_sweep       per layer x resolution: clusters, DISTINCT clusters (consistent
                         markers vs the rest AND vs the nearest cluster, not one-sample),
                         clusters with isoform-specific markers, seed stability (ARI)
  split_analysis         gene-level clusters cut by isoform clustering, and whether the parts
                         differ by isoforms only or also at gene level
  knn_metrics            cell-type purity / sample mixing / gene-neighbourhood overlap of
                         each embedding
  marker_table           expression markers per isoform cluster (+ Wilcoxon, + gene-level
                         log2FC of the isoform's gene -> isoform_specific flag)
  heatmap_panel          atlas_heatmaps-style diagonal heatmap panel for the markers
  plot_*                 figures in the atlas_plots style

Usage = isoform UMIs / all UMIs of its gene; expression = log1p CP10k (the atlas .X).
"""
from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

# ============================== CONFIG ======================================
CONFIG = {
    "PIPELINE_DIR": f"{_FLIGHTSEQ_DATA}/oranoids_matrices/gencode_as_pipeline",
    "FC_DIR": f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063/fc_atlas_pipeline",
    "FC_ATLAS": {"BASE_ATLAS": "n12_b05eb43a", "CATALOGUE": "stagefilt"},
    "OUT_DIR": None,                     # None = <fc or hybrid atlas dir>/<OUT_SUBDIR>
    "OUT_SUBDIR": "comparison_vs_gencode",
    "ISO_LAYERS": ["GENCODE", "flightcollapse"],   # isoform layers to load: any of GENCODE, flightcollapse, hybrid
    "HYBRID": {},                        # overrides for hybrid_atlas.CONFIG (MATRIX, MATRIX_DIR, ...)
    "LAYERS": ["gene", "GENCODE", "flightcollapse"],   # legacy default of resolution_sweep (now: gene + loaded layers)
    "REP": "X_pca_harmony",              # representation the atlas graph was built on
    "N_NEIGHBORS": 20, "SEED": 0,
    "LEIDEN_KW": {},                     # passed to sc.tl.leiden; {} = as the atlas build. Faster:
                                         # {"flavor": "igraph", "n_iterations": 2, "directed": False}
    "RESOLUTIONS": [0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0],
    "STABILITY_SEEDS": [1, 2],           # extra Leiden seeds per resolution ([] = skip)
    "CELLTYPE_KEY": "cell_type",
    "EXCLUDE_CELLTYPES": ["Unknown"],
    # marker definition (one-vs-rest)
    "MK_MIN_CELLS_CLUSTER": 30,
    "MK_MIN_LOG2FC": 1.0,
    "MK_MIN_PCT_IN": 0.20,
    "MK_MIN_PCT_DIFF": 0.10,
    "MK_MIN_SAMPLE_CONSISTENCY": 0.75,
    "MK_MIN_SAMPLES": 3,                 # samples with >= MK_MIN_CELLS_SAMPLE cells in and out of the cluster
    "MK_MIN_CELLS_SAMPLE": 10,
    "MK_FDR": 0.05,                      # Wilcoxon (marker_table only)
    "GENE_STABLE_LOG2FC": 0.5,           # isoform marker is "isoform_specific" if its gene's log2FC < this
    # distinct cluster
    "DISTINCT_MIN_MARKERS": 5,           # consistent markers vs the rest ...
    "DISTINCT_MIN_PAIR_DE": 5,           # ... and features differing from the nearest cluster (either way)
    "MAX_SAMPLE_SHARE": 0.6,             # cluster with more cells from one sample = sample-driven
    # splits of gene-level clusters
    "SPLIT_MIN_FRACTION": 0.15,
    "SPLIT_MIN_CELLS": 50,
    # kNN metrics
    "KNN_K": 20,
}
LAYER_COLORS = {"gene": "#7f8c99", "GENCODE": "#2a78d6", "flightcollapse": "#eb6834", "hybrid": "#1baf7a"}
INK, MUTED = "#16202a", "#5a6670"
# ============================================================================


def C_(cfg=None):
    return {**CONFIG, **(cfg or {})}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _nat(x):
    s = str(x)
    return (0, int(s), "") if s.isdigit() else (1, 0, s)


def natsorted(xs):
    return sorted(pd.unique(np.asarray(xs).astype(str)), key=_nat)


def _clean(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    return ax


# ------------------------------------------------------------------ loading
def load_layers(cfg=None):
    """gene layer (refined labels, as the flightcollapse notebook loads it) and the isoform layers named in
    ISO_LAYERS, all in the same cell order: "GENCODE" (base atlas), "flightcollapse" (fc atlas), "hybrid"
    (hybrid_atlas.py; built and cached on first use). Returns (gene_ad, {name: iso_ad}, paths)."""
    import anndata as ad
    import sys
    c = C_(cfg)
    for p in (c["PIPELINE_DIR"], c["FC_DIR"]):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))
    import fc_atlas_core as fca
    acfg = fca.resolve_cfg(PIPELINE_DIR=str(c["PIPELINE_DIR"]), **c["FC_ATLAS"])
    P = dict(fca.atlas_paths(acfg))
    log(f"gene layer + refined labels: {P['base_dir'].name}")
    gene = fca.load_gene(acfg)
    layers = {}
    for name in c["ISO_LAYERS"]:
        if name == "GENCODE":
            log(f"GENCODE isoform layer: {P['base_dir'] / 'atlas_iso.h5ad'}")
            a = ad.read_h5ad(P["base_dir"] / "atlas_iso.h5ad")
        elif name == "flightcollapse":
            log(f"flightcollapse isoform layer: {P['iso']}")
            a = ad.read_h5ad(P["iso"])
        elif name == "hybrid":
            import hybrid_atlas as ha
            hcfg = ha.resolve_cfg(PIPELINE_DIR=str(c["PIPELINE_DIR"]), FC_DIR=str(c["FC_DIR"]), FC_ATLAS=c["FC_ATLAS"],
                                  **c["HYBRID"])
            _, a, HP = ha.load_or_build(hcfg)
            P["hybrid_dir"], P["hybrid_cfg"] = HP["dir"], hcfg
        else:
            raise ValueError(f"unknown isoform layer {name!r} (GENCODE, flightcollapse, hybrid)")
        if not a.obs_names.equals(gene.obs_names):
            raise RuntimeError(f"{name} isoform cells differ from the gene layer cells")
        for col in ("cell_type", "cell_type_original", "subcluster"):
            if col in gene.obs:
                a.obs[col] = gene.obs[col].values
        a.uns.setdefault("atlas", {})
        layers[name] = a
    root = P.get("hybrid_dir", P["dir"]) if "hybrid" in layers else P["dir"]
    out = Path(c["OUT_DIR"] or Path(root) / c["OUT_SUBDIR"])
    for sub in ("", "tables", "figures"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    P = {**P, "out": out, "acfg": acfg}
    return gene, layers, P


def load_atlases(cfg=None):
    """Backward-compatible: GENCODE + flightcollapse (or ISO_LAYERS if given)."""
    return load_layers(cfg)


def feature_summary(gene_ad, atlases):
    """What each isoform layer measures in the same cells."""
    rows = []
    gc = _csr(gene_ad.layers["counts"] if "counts" in gene_ad.layers else gene_ad.X)
    g_umi = np.asarray(gc.sum(1)).ravel()
    for n, a in atlases.items():
        X = _csr(a.layers["counts"] if "counts" in a.layers else a.X)
        umi = np.asarray(X.sum(1)).ravel()
        det = np.diff(X.indptr)
        gene = a.var["associated_gene"].astype(str)
        per_gene = gene.value_counts()
        hv = a.var["highly_variable"].astype(bool) if "highly_variable" in a.var else pd.Series(False, index=a.var_names)
        hv_genes = gene[hv].nunique()
        rows.append({"layer": n, "isoforms": a.n_vars, "genes": gene.nunique(),
                     "genes_with_>=2_isoforms": int((per_gene >= 2).sum()),
                     "isoforms_per_gene_median": float(per_gene.median()),
                     "HVG_isoforms": int(hv.sum()), "genes_behind_HVGs": int(hv_genes),
                     "HVGs_from_multi-isoform_genes": float(gene[hv].map(per_gene).ge(2).mean()),
                     "median_UMIs_per_cell": float(np.median(umi)),
                     "median_isoforms_per_cell": float(np.median(det)),
                     "median_share_of_gene_UMIs": float(np.median(umi / np.maximum(g_umi, 1)))})
    return pd.DataFrame(rows).set_index("layer").T


# ------------------------------------------------------------------ graph / clustering
def build_graph(adata, cfg=None, key="cmp"):
    """kNN graph on the integrated PCA (as atlas_core._embed), stored under neighbors_key=key."""
    import scanpy as sc
    c = C_(cfg)
    sc.pp.neighbors(adata, n_neighbors=c["N_NEIGHBORS"], use_rep=c["REP"], random_state=c["SEED"], key_added=key)
    return adata


def leiden(adata, resolution, seed=0, cfg=None, key="cmp", key_added=None):
    import scanpy as sc
    c = C_(cfg)
    key_added = key_added or f"cmp_r{resolution:g}_s{seed}"
    sc.tl.leiden(adata, resolution=resolution, random_state=seed, key_added=key_added, neighbors_key=key,
                 **c["LEIDEN_KW"])
    return adata.obs[key_added].astype(str).to_numpy()


def ari(a, b):
    from sklearn.metrics import adjusted_rand_score
    return adjusted_rand_score(np.asarray(a).astype(str), np.asarray(b).astype(str))


def ami(a, b):
    from sklearn.metrics import adjusted_mutual_info_score
    return adjusted_mutual_info_score(np.asarray(a).astype(str), np.asarray(b).astype(str))


# ------------------------------------------------------------------ one-vs-rest statistics
def _indicator(labels, cats=None):
    lab = np.asarray(labels).astype(str)
    cats = list(cats) if cats is not None else natsorted(lab)
    idx = pd.Index(cats).get_indexer(lab)
    ok = idx >= 0
    M = sparse.csr_matrix((np.ones(ok.sum(), np.float32), (idx[ok], np.flatnonzero(ok))),
                          shape=(len(cats), len(lab)))
    return cats, idx, M


def _csr(X):
    """csr float32 without copying when X already is one (the atlas matrices are large)."""
    if sparse.issparse(X):
        X = X if X.format == "csr" else X.tocsr()
        return X if X.dtype == np.float32 else X.astype(np.float32)
    return sparse.csr_matrix(np.asarray(X, np.float32))


def _binary(X):
    """Same sparsity pattern with 1s; shares indices / indptr with X."""
    return sparse.csr_matrix((np.ones(len(X.data), np.float32), X.indices, X.indptr), shape=X.shape)


def lognorm(adata):
    """The atlas .X (log1p CP10k of the layer)."""
    return _csr(adata.X)


def gene_lognorm_from_isoforms(iso_ad):
    """Gene-level log1p CP10k from the isoform counts (sum of each gene's isoforms, normalised by
    the cell's isoform UMIs, as atlas .X) -> (cells x genes csr, genes, isoform -> gene index)."""
    X = _csr(iso_ad.layers["counts"] if "counts" in iso_ad.layers else iso_ad.X)
    g = iso_ad.var["associated_gene"].astype(str).to_numpy()
    genes, inv = np.unique(g, return_inverse=True)
    Gm = sparse.csr_matrix((np.ones(len(g), np.float32), (np.arange(len(g)), inv)), shape=(len(g), len(genes)))
    G = (X @ Gm).tocsr()
    lib = np.asarray(X.sum(1)).ravel()
    G = sparse.diags((1e4 / np.maximum(lib, 1)).astype(np.float32)) @ G
    G = G.tocsr()
    G.data = np.log1p(G.data)
    return G, genes, inv


def cluster_stats(X, labels, samples, cfg=None, cats=None):
    """One-vs-rest statistics of every feature (columns of X, log-normalised) for every cluster.
    Returns a dict of (clusters x features) arrays plus per-cluster vectors:
      mean_in, mean_out, pct_in, pct_out, log2fc, consistency, n_samples, sums (for pairwise tests)."""
    c = C_(cfg)
    X = _csr(X)
    B = _binary(X)
    cats, idx, Mc = _indicator(labels, cats)
    n = np.asarray(Mc.sum(1)).ravel()
    N = int((idx >= 0).sum())
    S_in = np.asarray((Mc @ X).todense()); P_in = np.asarray((Mc @ B).todense())
    tot, totp = S_in.sum(0), P_in.sum(0)
    nn = np.maximum(n, 1)[:, None]; no = np.maximum(N - n, 1)[:, None]
    mean_in, mean_out = S_in / nn, (tot[None, :] - S_in) / no
    pct_in, pct_out = P_in / nn, (totp[None, :] - P_in) / no
    with np.errstate(divide="ignore", invalid="ignore"):
        lfc = np.log2((np.expm1(mean_in) + 1e-9) / (np.expm1(mean_out) + 1e-9))
    # sample x cluster units
    smp = np.asarray(samples).astype(str)
    s_cats = natsorted(smp)
    s_idx = pd.Index(s_cats).get_indexer(smp)
    ok = idx >= 0
    unit = s_idx[ok] * len(cats) + idx[ok]
    Mu = sparse.csr_matrix((np.ones(ok.sum(), np.float32), (unit, np.flatnonzero(ok))),
                           shape=(len(s_cats) * len(cats), len(smp)))
    U = np.asarray((Mu @ X).todense()).reshape(len(s_cats), len(cats), -1)       # samples x clusters x F
    nu = np.asarray(Mu.sum(1)).ravel().reshape(len(s_cats), len(cats))
    Ssum = U.sum(1)                                                              # samples x F
    ns = nu.sum(1)
    agree = np.zeros_like(mean_in, dtype=np.float32)
    nobs = np.zeros(len(cats))
    m = c["MK_MIN_CELLS_SAMPLE"]
    for s in range(len(s_cats)):
        for k in range(len(cats)):
            if nu[s, k] >= m and ns[s] - nu[s, k] >= m:
                a = U[s, k] / nu[s, k]
                b = (Ssum[s] - U[s, k]) / (ns[s] - nu[s, k])
                agree[k] += (a > b)
                nobs[k] += 1
    cons = agree / np.maximum(nobs, 1)[:, None]
    cons[nobs == 0] = np.nan
    return {"clusters": cats, "n_cells": n, "mean_in": mean_in, "mean_out": mean_out, "pct_in": pct_in,
            "pct_out": pct_out, "log2fc": lfc, "consistency": cons, "n_samples": nobs, "U": U, "nu": nu,
            "S_in": S_in, "P_in": P_in, "samples": s_cats}


def marker_mask(st, cfg=None):
    """clusters x features boolean: consistent one-vs-rest marker (up in the cluster)."""
    c = C_(cfg)
    m = ((st["log2fc"] >= c["MK_MIN_LOG2FC"]) & (st["pct_in"] >= c["MK_MIN_PCT_IN"])
         & (st["pct_in"] - st["pct_out"] >= c["MK_MIN_PCT_DIFF"])
         & (np.nan_to_num(st["consistency"]) >= c["MK_MIN_SAMPLE_CONSISTENCY"]))
    m &= (st["n_samples"] >= c["MK_MIN_SAMPLES"])[:, None]
    m &= (st["n_cells"] >= c["MK_MIN_CELLS_CLUSTER"])[:, None]
    return m


def pairwise_de(st, k, j, cfg=None):
    """Features differing between clusters k and j (either direction): |log2FC| >= MK_MIN_LOG2FC,
    the higher cluster expresses it in >= MK_MIN_PCT_IN of cells and >= MK_MIN_PCT_DIFF more than the
    other, and the direction holds in >= MK_MIN_SAMPLE_CONSISTENCY of samples with both clusters."""
    c = C_(cfg)
    n = st["n_cells"]
    mk, mj = st["S_in"][k] / max(n[k], 1), st["S_in"][j] / max(n[j], 1)
    pk, pj = st["P_in"][k] / max(n[k], 1), st["P_in"][j] / max(n[j], 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        lfc = np.log2((np.expm1(mk) + 1e-9) / (np.expm1(mj) + 1e-9))
    U, nu = st["U"], st["nu"]
    both = (nu[:, k] >= c["MK_MIN_CELLS_SAMPLE"]) & (nu[:, j] >= c["MK_MIN_CELLS_SAMPLE"])
    if both.sum() < c["MK_MIN_SAMPLES"]:
        # the two clusters rarely share a sample (e.g. stage-specific populations): pooled test only
        up = dn = np.ones(len(mk))
    else:
        a = U[both, k] / nu[both, k][:, None]
        b = U[both, j] / nu[both, j][:, None]
        up = (a > b).mean(0); dn = (a < b).mean(0)
    cu = (lfc >= c["MK_MIN_LOG2FC"]) & (pk >= c["MK_MIN_PCT_IN"]) & (pk - pj >= c["MK_MIN_PCT_DIFF"]) \
        & (up >= c["MK_MIN_SAMPLE_CONSISTENCY"])
    cd = (lfc <= -c["MK_MIN_LOG2FC"]) & (pj >= c["MK_MIN_PCT_IN"]) & (pj - pk >= c["MK_MIN_PCT_DIFF"]) \
        & (dn >= c["MK_MIN_SAMPLE_CONSISTENCY"])
    return cu | cd, int(both.sum())


def centroids(adata, labels, cats, cfg=None):
    c = C_(cfg)
    R = np.asarray(adata.obsm[c["REP"]])
    lab = np.asarray(labels).astype(str)
    return np.vstack([R[lab == k].mean(0) for k in cats])


def cluster_table(adata, labels, X, cfg=None, gene_X=None, iso_gene_inv=None, st=None):
    """Per cluster: size, majority cell type + purity, top sample share, consistent markers vs the
    rest, nearest cluster (centroid in the integrated PCA) and features differing from it, isoform-
    specific markers (gene log2FC < GENE_STABLE_LOG2FC; needs gene_X + iso_gene_inv), distinct flag."""
    c = C_(cfg)
    obs = adata.obs
    lab = np.asarray(labels).astype(str)
    st = st or cluster_stats(X, lab, obs["sample"], c)
    cats = st["clusters"]
    mm = marker_mask(st, c)
    n_iso_spec = np.full(len(cats), np.nan)
    if gene_X is not None and iso_gene_inv is not None:
        gst = cluster_stats(gene_X, lab, obs["sample"], c, cats=cats)
        glfc = gst["log2fc"][:, iso_gene_inv]
        n_iso_spec = (mm & (glfc < c["GENE_STABLE_LOG2FC"])).sum(1)
    cent = centroids(adata, lab, cats, c)
    D = ((cent[:, None, :] - cent[None, :, :]) ** 2).sum(-1)
    np.fill_diagonal(D, np.inf)
    D[:, st["n_cells"] < c["MK_MIN_CELLS_CLUSTER"]] = np.inf      # nearest = a usable cluster
    nearest = D.argmin(1) if len(cats) > 1 else np.zeros(len(cats), int)
    pair = []
    for k, j in enumerate(nearest):
        if len(cats) < 2 or not np.isfinite(D[k, j]):
            pair.append((0, 0, "none")); continue
        de, nb = pairwise_de(st, k, j, c)
        pair.append((int(de.sum()), nb, "per-sample" if nb >= c["MK_MIN_SAMPLES"] else "pooled"))
    ct = pd.crosstab(lab, obs[c["CELLTYPE_KEY"]].astype(str).to_numpy()).reindex(cats)
    sm = pd.crosstab(lab, obs["sample"].astype(str).to_numpy()).reindex(cats)
    grp = pd.crosstab(lab, obs["group"].astype(str).to_numpy(), normalize="index").reindex(cats)
    t = pd.DataFrame({
        "cluster": cats, "n_cells": st["n_cells"].astype(int),
        "majority_cell_type": ct.idxmax(1).to_numpy(), "cell_type_purity": (ct.max(1) / ct.sum(1)).to_numpy(),
        "top_sample": sm.idxmax(1).to_numpy(), "top_sample_share": (sm.max(1) / sm.sum(1)).to_numpy(),
        "n_samples_10cells": (sm >= 10).sum(1).to_numpy(),
        "n_markers": mm.sum(1), "n_isoform_specific_markers": n_iso_spec,
        "nearest_cluster": [cats[j] for j in nearest], "n_de_vs_nearest": [p[0] for p in pair],
        "n_samples_pair": [p[1] for p in pair], "pair_test": [p[2] for p in pair]})
    for g in grp.columns:
        t[f"share_{g}"] = grp[g].to_numpy()
    t["sample_driven"] = t["top_sample_share"] > c["MAX_SAMPLE_SHARE"]
    t["distinct"] = ((t["n_cells"] >= c["MK_MIN_CELLS_CLUSTER"]) & (t["n_markers"] >= c["DISTINCT_MIN_MARKERS"])
                     & (t["n_de_vs_nearest"] >= c["DISTINCT_MIN_PAIR_DE"]) & ~t["sample_driven"])
    if gene_X is not None and iso_gene_inv is not None:
        t["distinct_by_isoforms"] = t["distinct"] & (t["n_isoform_specific_markers"] >= c["DISTINCT_MIN_MARKERS"])
    return t, st


# ------------------------------------------------------------------ resolution sweep
def resolution_sweep(gene_ad, atlases, cfg=None, layers=None):
    """Per layer x resolution: Leiden (seed SEED), cluster table, stability over STABILITY_SEEDS.
    Returns (summary table, {layer: {res: labels}}, {layer: {res: cluster table}})."""
    c = C_(cfg)
    layers = layers or ["gene", *atlases]
    objs = {"gene": gene_ad, **atlases}
    rows, labels, tables = [], {}, {}
    ct = gene_ad.obs[c["CELLTYPE_KEY"]].astype(str).to_numpy()
    keep_ct = ~np.isin(ct, c["EXCLUDE_CELLTYPES"])
    gene_lab = {}
    for L in layers:
        a = objs[L]
        log(f"{L}: kNN graph on {c['REP']}")
        build_graph(a, c)
        X = lognorm(a)
        gX = ginv = None
        if L != "gene":
            gX, _, ginv = gene_lognorm_from_isoforms(a)
        labels[L], tables[L] = {}, {}
        for r in c["RESOLUTIONS"]:
            lab = leiden(a, r, c["SEED"], c)
            t, _ = cluster_table(a, lab, X, c, gX, ginv)
            stab = [ari(lab, leiden(a, r, s, c)) for s in c["STABILITY_SEEDS"]]
            labels[L][r], tables[L][r] = lab, t
            if L == "gene":
                gene_lab[r] = lab
            row = {"layer": L, "resolution": r, "n_clusters": len(t),
                   "n_clusters_min_cells": int((t["n_cells"] >= c["MK_MIN_CELLS_CLUSTER"]).sum()),
                   "n_distinct": int(t["distinct"].sum()),
                   "n_distinct_by_isoforms": int(t["distinct_by_isoforms"].sum()) if "distinct_by_isoforms" in t else np.nan,
                   "n_sample_driven": int(t["sample_driven"].sum()),
                   "median_markers": float(t["n_markers"].median()),
                   "stability_ari": float(np.mean(stab)) if stab else np.nan,
                   "ari_cell_type": ari(lab[keep_ct], ct[keep_ct]), "ami_cell_type": ami(lab[keep_ct], ct[keep_ct])}
            if L != "gene" and r in gene_lab:
                row["ari_gene_same_res"] = ari(lab, gene_lab[r])
            rows.append(row)
            log(f"   {L} res {r:g}: {row['n_clusters']} clusters, {row['n_distinct']} distinct"
                + (f", stability ARI {row['stability_ari']:.2f}" if stab else ""))
            for k in [k for k in a.obs.columns if k.startswith("cmp_r")]:
                del a.obs[k]
        _drop_graph(a)
    return pd.DataFrame(rows), labels, tables


def _drop_graph(a, key="cmp"):
    a.uns.pop(key, None)
    for k in (f"{key}_connectivities", f"{key}_distances"):
        if k in a.obsp:
            del a.obsp[k]


def plot_sweep(summary, cfg=None, layers=None):
    import matplotlib.pyplot as plt
    c = C_(cfg)
    layers = layers or list(dict.fromkeys(summary["layer"]))
    panels = [("n_clusters", "Leiden clusters"), ("n_distinct", "distinct clusters\n(consistent markers, ≠ nearest, not one-sample)"),
              ("n_distinct_by_isoforms", "distinct by isoform-specific markers\n(gene log2FC < %.1f)" % c["GENE_STABLE_LOG2FC"]),
              ("stability_ari", "seed stability (mean ARI)"), ("ari_cell_type", "ARI with cell types"),
              ("ari_gene_same_res", "ARI with gene clusters (same resolution)")]
    panels = [p for p in panels if p[0] in summary and summary[p[0]].notna().any()]
    fig, axes = plt.subplots(1, len(panels), figsize=(3.3 * len(panels), 3.2), constrained_layout=True)
    for ax, (col, lab) in zip(np.atleast_1d(axes), panels):
        for L in layers:
            d = summary[(summary["layer"] == L) & summary[col].notna()]
            if len(d):
                ax.plot(d["resolution"], d[col], "-o", ms=3.5, lw=1.4, color=LAYER_COLORS.get(L, INK), label=L)
        if col.startswith("n_"):
            d = summary[summary["layer"].isin(layers)]
            ax.plot(d["resolution"].unique(), d.groupby("resolution")["n_clusters"].max().values, ls=":", lw=0.8,
                    color="#c9ced3", zorder=0)
        ax.set_xlabel("Leiden resolution", fontsize=8.5); ax.set_title(lab, fontsize=8.5, loc="left", color=INK)
        ax.tick_params(labelsize=7.5); ax.grid(axis="y", color="#eceef0", lw=0.7); ax.set_axisbelow(True)
        _clean(ax)
    np.atleast_1d(axes)[0].legend(frameon=False, fontsize=7.5)
    fig.suptitle("Clustering resolution sweep · same cells, same graph parameters (k = %d on %s)"
                 % (c["N_NEIGHBORS"], c["REP"]), fontsize=11)
    return fig


# ------------------------------------------------------------------ agreement between layers
def agreement_matrix(label_sets: dict):
    """Pairwise ARI and AMI between named label vectors."""
    names = list(label_sets)
    A = pd.DataFrame(np.nan, index=names, columns=names)
    M = A.copy()
    for i, a in enumerate(names):
        for b in names[i:]:
            A.loc[a, b] = A.loc[b, a] = ari(label_sets[a], label_sets[b])
            M.loc[a, b] = M.loc[b, a] = ami(label_sets[a], label_sets[b])
    return A, M


def diagonal_crosstab(rows, cols, normalize="index"):
    """Crosstab with columns reordered so each row's best column follows the row order."""
    t = pd.crosstab(pd.Series(np.asarray(rows).astype(str), name="rows"),
                    pd.Series(np.asarray(cols).astype(str), name="cols"))
    t = t.loc[natsorted(t.index), natsorted(t.columns)]
    f = t.div(t.sum(1), axis=0) if normalize == "index" else t.div(t.sum(0), axis=1)
    best = f.idxmax(0)
    rpos = {r: i for i, r in enumerate(f.index)}
    order = sorted(f.columns, key=lambda col: (rpos[best[col]], -f.at[best[col], col]))
    return t[order], f[order]


def plot_crosstab(rows, cols, row_name, col_name, title="", annot_min=0.15, row_annot=None, palette=None):
    """Row-normalised share of each row cluster's cells in each column cluster (Reds, as the heatmaps)."""
    import matplotlib.pyplot as plt
    t, f = diagonal_crosstab(rows, cols)
    nr, nc = f.shape
    fig, ax = plt.subplots(figsize=(max(4.5, 0.26 * nc + 2.6), max(3.2, 0.24 * nr + 1.4)), constrained_layout=True)
    im = ax.imshow(f.to_numpy(), cmap="Reds", vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    for i in range(nr):
        for j in range(nc):
            v = f.iat[i, j]
            if v >= annot_min:
                ax.text(j, i, f"{v * 100:.0f}", ha="center", va="center", fontsize=5.8,
                        color="white" if v > 0.6 else INK)
    ylab = list(f.index) if row_annot is None else [f"{r} · {row_annot.get(r, '')}" for r in f.index]
    ax.set_yticks(range(nr)); ax.set_yticklabels(ylab, fontsize=6.5)
    ax.set_xticks(range(nc)); ax.set_xticklabels(f.columns, fontsize=6.5, rotation=90)
    ax.set_ylabel(row_name, fontsize=8); ax.set_xlabel(col_name, fontsize=8)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    if palette and row_annot:
        for lbl in ax.get_yticklabels():
            r = lbl.get_text().split(" · ")[0]
            lbl.set_color(palette.get(row_annot.get(r, ""), INK))
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
    cb.outline.set_visible(False); cb.ax.tick_params(labelsize=6.5, length=0)
    cb.set_label(f"share of the {row_name} cells", fontsize=7)
    ax.set_title(title, fontsize=9.5, loc="left")
    return fig, t


# ------------------------------------------------------------------ splits of gene-level clusters
def split_analysis(gene_ad, iso_ad, gene_labels, iso_labels, cfg=None, gene_X=None, iso_X=None):
    """For every gene-level cluster: the isoform clusters that take >= SPLIT_MIN_FRACTION and >=
    SPLIT_MIN_CELLS of its cells. When there are >= 2 such parts, the parts are compared to each
    other inside the gene cluster (one part vs the other parts, same marker rules): consistent
    isoform markers per part, and gene markers per part on the gene layer. A split is `supported`
    when >= 2 parts have >= DISTINCT_MIN_MARKERS isoform markers, `isoform_only` when, in addition,
    no part has >= DISTINCT_MIN_MARKERS gene markers."""
    c = C_(cfg)
    gl = np.asarray(gene_labels).astype(str); il = np.asarray(iso_labels).astype(str)
    iso_X = lognorm(iso_ad) if iso_X is None else iso_X
    gene_X = lognorm(gene_ad) if gene_X is None else gene_X
    ct = gene_ad.obs[c["CELLTYPE_KEY"]].astype(str).to_numpy()
    smp = gene_ad.obs["sample"].astype(str).to_numpy()
    rows = []
    for g in natsorted(gl):
        m = gl == g
        vc = pd.Series(il[m]).value_counts()
        parts = vc[(vc >= c["SPLIT_MIN_CELLS"]) & (vc / m.sum() >= c["SPLIT_MIN_FRACTION"])]
        row = {"gene_cluster": g, "n_cells": int(m.sum()),
               "majority_cell_type": pd.Series(ct[m]).value_counts().idxmax(),
               "n_parts": len(parts),
               "parts": ", ".join(f"{p} ({v / m.sum():.0%})" for p, v in parts.items())}
        if len(parts) >= 2:
            sel = m & np.isin(il, parts.index)
            rs = np.flatnonzero(sel)
            sti = cluster_stats(iso_X[rs], il[rs], smp[rs], c)
            stg = cluster_stats(gene_X[rs], il[rs], smp[rs], c, cats=sti["clusters"])
            ni = marker_mask(sti, c).sum(1); ng = marker_mask(stg, c).sum(1)
            row["iso_markers_per_part"] = ", ".join(f"{p}:{n}" for p, n in zip(sti["clusters"], ni))
            row["gene_markers_per_part"] = ", ".join(f"{p}:{n}" for p, n in zip(stg["clusters"], ng))
            row["supported"] = bool((ni >= c["DISTINCT_MIN_MARKERS"]).sum() >= 2)
            row["isoform_only"] = bool(row["supported"] and (ng < c["DISTINCT_MIN_MARKERS"]).all())
        else:
            row.update({"iso_markers_per_part": "", "gene_markers_per_part": "", "supported": False,
                        "isoform_only": False})
        rows.append(row)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ kNN metrics
def knn_metrics(adata, cfg=None, ref_neighbors=None):
    """On the integrated PCA, K nearest neighbours of every cell:
      celltype_purity   share of neighbours with the cell's own refined cell type (Unknown excluded)
      sample_entropy    entropy of the neighbours' samples / entropy of the global sample mix
      gene_knn_overlap  share of the neighbours that are also neighbours in `ref_neighbors`
    Returns (per-cell table, neighbour index array)."""
    from sklearn.neighbors import NearestNeighbors
    c = C_(cfg)
    R = np.asarray(adata.obsm[c["REP"]])
    k = c["KNN_K"]
    idx = NearestNeighbors(n_neighbors=k + 1).fit(R).kneighbors(R, return_distance=False)[:, 1:]
    ct = adata.obs[c["CELLTYPE_KEY"]].astype(str).to_numpy()
    sm = adata.obs["sample"].astype(str).to_numpy()
    s_codes, s_cats = pd.factorize(sm)
    purity = (ct[idx] == ct[:, None]).mean(1)
    cnt = np.zeros((len(sm), len(s_cats)))
    np.add.at(cnt, (np.repeat(np.arange(len(sm)), k), s_codes[idx].ravel()), 1)
    p = cnt / k
    with np.errstate(divide="ignore", invalid="ignore"):
        H = -(np.where(p > 0, p * np.log(p), 0)).sum(1)
    pg = np.bincount(s_codes) / len(sm)
    Hg = -(pg * np.log(pg)).sum()
    out = pd.DataFrame({"cell_type": ct, "sample": sm, "celltype_purity": purity, "sample_entropy": H / Hg},
                       index=adata.obs_names)
    if ref_neighbors is not None:
        out["gene_knn_overlap"] = [len(set(a) & set(b)) / k for a, b in zip(idx, ref_neighbors)]
    out.loc[np.isin(ct, c["EXCLUDE_CELLTYPES"]), "celltype_purity"] = np.nan
    return out, idx


# ------------------------------------------------------------------ markers
def strip_version(x):
    return re.sub(r"\.\d+$", "", str(x))


def marker_table(iso_ad, labels, cfg=None, wilcoxon=True, st=None, extra_var=None):
    """Expression markers of every cluster (one vs rest) on the isoform layer.
    Columns: cluster stats, sample consistency, gene_log2fc (the isoform's gene, sum of its
    isoforms, same cells), isoform_specific (gene_log2fc < GENE_STABLE_LOG2FC), Wilcoxon score and
    BH-adjusted p (scanpy, on isoforms that pass the effect filters in >= 1 cluster), is_marker.
    Rows: isoform x cluster with log2FC >= MK_MIN_LOG2FC and pct_in >= MK_MIN_PCT_IN (marker or not)."""
    c = C_(cfg)
    lab = np.asarray(labels).astype(str)
    X = lognorm(iso_ad)
    st = st or cluster_stats(X, lab, iso_ad.obs["sample"], c)
    gX, genes, ginv = gene_lognorm_from_isoforms(iso_ad)
    gst = cluster_stats(gX, lab, iso_ad.obs["sample"], c, cats=st["clusters"])
    mm = marker_mask(st, c)
    pre = (st["log2fc"] >= c["MK_MIN_LOG2FC"]) & (st["pct_in"] >= c["MK_MIN_PCT_IN"])
    kk, ff = np.nonzero(pre)
    var = iso_ad.var
    t = pd.DataFrame({
        "cluster": np.array(st["clusters"])[kk], "transcript_id": iso_ad.var_names[ff].astype(str),
        "transcript_name": var["transcript_name"].astype(str).to_numpy()[ff] if "transcript_name" in var else iso_ad.var_names[ff],
        "gene": var["associated_gene"].astype(str).to_numpy()[ff],
        "log2fc": st["log2fc"][kk, ff], "mean_in": st["mean_in"][kk, ff], "mean_out": st["mean_out"][kk, ff],
        "pct_in": st["pct_in"][kk, ff], "pct_out": st["pct_out"][kk, ff],
        "sample_consistency": st["consistency"][kk, ff], "n_samples": st["n_samples"][kk].astype(int),
        "gene_log2fc": gst["log2fc"][kk, ginv[ff]], "gene_pct_in": gst["pct_in"][kk, ginv[ff]],
        "is_marker": mm[kk, ff]})
    t["isoform_specific"] = t["gene_log2fc"] < c["GENE_STABLE_LOG2FC"]
    if wilcoxon:
        t = _add_wilcoxon(iso_ad, X, lab, t, np.unique(ff), c)
        t["is_marker"] &= t["pvals_adj"] < c["MK_FDR"]
    for col in (extra_var or []):
        if col in var:
            t[col] = var[col].astype(str).reindex(t["transcript_id"]).to_numpy()
    t["score"] = t["log2fc"] * (t["pct_in"] - t["pct_out"])
    t["_cpos"] = t["cluster"].map({k: i for i, k in enumerate(st["clusters"])})
    t = t.sort_values(["_cpos", "is_marker", "score"], ascending=[True, False, False]).drop(columns="_cpos")
    t["rank"] = t.groupby("cluster", sort=False).cumcount() + 1
    return t.reset_index(drop=True), st


def _add_wilcoxon(iso_ad, X, lab, t, feat_idx, c):
    import anndata as ad
    import scanpy as sc
    log(f"Wilcoxon (scanpy) on {len(feat_idx):,} isoforms passing the effect filters in >= 1 cluster")
    sub = ad.AnnData(X=X[:, feat_idx], obs=pd.DataFrame({"cl": pd.Categorical(lab, categories=natsorted(lab))},
                                                        index=iso_ad.obs_names),
                     var=pd.DataFrame(index=iso_ad.var_names[feat_idx].astype(str)))
    sub.uns["log1p"] = {"base": None}
    sc.tl.rank_genes_groups(sub, "cl", method="wilcoxon", use_raw=False, n_genes=sub.n_vars)
    w = []
    for g in sub.obs["cl"].cat.categories:
        d = sc.get.rank_genes_groups_df(sub, group=g)[["names", "scores", "pvals_adj"]]
        d["cluster"] = g
        w.append(d)
    w = pd.concat(w).rename(columns={"names": "transcript_id", "scores": "wilcoxon_score"})
    return t.merge(w, on=["cluster", "transcript_id"], how="left")


def top_markers(markers, n=5, only_markers=True, isoform_specific=None):
    m = markers[markers["is_marker"]] if only_markers else markers
    if isoform_specific is not None:
        m = m[m["isoform_specific"] == isoform_specific]
    return m.groupby("cluster", sort=False).head(n)


def summarize_clusters(ctab, markers, n_top=5):
    tm = top_markers(markers, n_top).groupby("cluster")["transcript_name"].agg(", ".join)
    ti = top_markers(markers, n_top, isoform_specific=True).groupby("cluster")["transcript_name"].agg(", ".join)
    out = ctab.set_index("cluster")
    out["top_markers"] = tm.reindex(out.index).fillna("")
    out["top_isoform_specific"] = ti.reindex(out.index).fillna("")
    return out


def cluster_order(ctab, ct_order):
    """Clusters grouped by majority cell type (ct_order first), then by size."""
    pos = {k: i for i, k in enumerate(ct_order)}
    t = ctab.copy()
    t["_p"] = t["majority_cell_type"].map(pos).fillna(len(pos))
    t = t.sort_values(["_p", "majority_cell_type", "n_cells"], ascending=[True, True, False])
    return list(t["cluster"]), dict(zip(t["cluster"], t["majority_cell_type"]))


def reference_key(var):
    """GENCODE transcript (version stripped) behind each model: GENCODE-source models -> themselves,
    de-novo models -> their associated_transcript; '' when there is none."""
    ids = pd.Series(var.index.astype(str), index=var.index)
    own = ids.where(ids.str.match(r"^ENST\d+(\.\d+)?$"), "")
    at = var["associated_transcript"].astype(str) if "associated_transcript" in var else pd.Series("", index=var.index)
    at = at.where(~at.isin(["", "nan", "None"]), "")
    if "source" in var:
        key = own.where(var["source"].astype(str) == "gencode", at)
    else:
        key = at.where(at != "", own)
    return key.map(lambda x: strip_version(x) if x else "")


def counterpart_markers(fc_markers, fc_ad, g_markers, fc_labels, g_labels):
    """For markers of a catalogue with de-novo models (flightcollapse or hybrid): the GENCODE transcript behind
    each model (reference_key), whether it is a marker in the GENCODE atlas at all, and whether it marks the
    GENCODE cluster that overlaps this cluster most."""
    fc = fc_markers.copy()
    fc["gencode_transcript"] = fc["transcript_id"].map(reference_key(fc_ad.var)).replace({"": np.nan})
    gm = g_markers[g_markers["is_marker"]].copy()
    gm["tid"] = gm["transcript_id"].map(strip_version)
    best = pd.crosstab(np.asarray(fc_labels).astype(str), np.asarray(g_labels).astype(str)).idxmax(1)
    fc["gencode_best_cluster"] = fc["cluster"].map(best)
    any_m = set(gm["tid"])
    pair = set(zip(gm["cluster"], gm["tid"]))
    fc["gencode_counterpart_is_marker"] = fc["gencode_transcript"].isin(any_m)
    fc["gencode_counterpart_marks_matched_cluster"] = [(b, t) in pair for b, t in
                                                       zip(fc["gencode_best_cluster"], fc["gencode_transcript"])]
    return fc


def retained_markers(g_markers, other_markers, other_ad, g_labels, other_labels):
    """For every GENCODE-atlas marker: is it still a marker in the other atlas, either as the same transcript
    (`same_id_marker`) or through any model built on it (`any_model_marker`, via reference_key), in the
    cluster of the other atlas that overlaps the GENCODE cluster most (`*_matched_cluster`)?"""
    g = g_markers[g_markers["is_marker"]].copy()
    g["tid"] = g["transcript_id"].map(strip_version)
    om = other_markers[other_markers["is_marker"]].copy()
    om["key"] = om["transcript_id"].map(reference_key(other_ad.var))
    om["tid"] = om["transcript_id"].map(strip_version)
    best = pd.crosstab(np.asarray(g_labels).astype(str), np.asarray(other_labels).astype(str)).idxmax(1)
    g["other_best_cluster"] = g["cluster"].map(best)
    same, same_c = set(om["tid"]), set(zip(om["cluster"], om["tid"]))
    anym, any_c = set(om["key"]) - {""}, set(zip(om["cluster"], om["key"]))
    g["same_id_marker"] = g["tid"].isin(same)
    g["same_id_marker_matched_cluster"] = [(b, t) in same_c for b, t in zip(g["other_best_cluster"], g["tid"])]
    g["any_model_marker"] = g["tid"].isin(anym | same)
    g["any_model_marker_matched_cluster"] = [((b, t) in any_c) or ((b, t) in same_c)
                                             for b, t in zip(g["other_best_cluster"], g["tid"])]
    g["in_other_atlas"] = g["transcript_id"].isin(other_ad.var_names)
    return g.drop(columns="tid")


# ------------------------------------------------------------------ heatmaps (atlas_heatmaps style)
def heatmap_panel(iso_ad, labels, markers, order, majority, palette, name, cfg_hm=None, metric="expression",
                  n_per_col=4, min_margin=0.15, pool_per_col=20, force=None, title=""):
    """Panel dict for atlas_heatmaps.draw: columns = isoform clusters grouped by majority cell type,
    rows = the cluster's markers placed on the diagonal (atlas_heatmaps.diagonal_order)."""
    import atlas_heatmaps as hm
    c = hm.C_(cfg_hm)
    lab = pd.Series(np.asarray(labels).astype(str), index=iso_ad.obs_names)
    pool = markers.groupby("cluster", sort=False).head(pool_per_col)
    ids = list(dict.fromkeys(pool["transcript_id"]))
    ids += [t for t in hm.resolve_isoforms(iso_ad, force or []) if t not in ids]
    if len(ids) < 2:
        print(f"{name}: fewer than 2 isoforms in the pool, no heatmap")
        return None
    V, _ = hm.group_scores(iso_ad, ids, lab, metric, 1, c["MIN_GENE_UMIS"], order=order)
    V = V.loc[:, [k for k in order if k in V.columns]]
    sel = hm.diagonal_order(V, iso_ad, n_per_col, min_margin, c["ONE_ISOFORM_PER_GENE"], force=force)
    if len(sel) < 2:
        print(f"{name}: fewer than 2 isoforms pass min_margin = {min_margin}, no heatmap")
        return None
    note = markers.drop_duplicates(["cluster", "transcript_id"]).set_index(["cluster", "transcript_id"])
    sel["note"] = [f"marker of {k}" if (k, t) in note.index else "" for k, t in zip(sel["column"], sel["transcript_id"])]
    cols = list(V.columns)
    return {"name": name, "values": V.loc[sel["transcript_id"]], "rows": sel, "metric": metric,
            "col_labels": [f"{k}" for k in cols], "col_annot": [majority[k] for k in cols],
            "annot_colors": palette or {}, "col_blocks": [majority[k] for k in cols],
            "legend_title": "majority cell type", "title": title or f"{name} ({len(sel)})"}


# ------------------------------------------------------------------ figures (atlas_plots style)
def plot_layers(gene_ad, atlases, gene_key, iso_keys, embedding="integrated", settings=None, title=""):
    """Columns: gene layer, then each isoform layer. Rows: refined cell type, clusters."""
    import matplotlib.pyplot as plt
    import atlas_plots as apl
    s = apl.S(settings)
    P = apl.palettes(gene_ad)
    objs = [("gene", gene_ad, gene_key)] + [(n, a, iso_keys[n]) for n, a in atlases.items()]
    fig, axes = plt.subplots(2, len(objs), figsize=(len(objs) * (s["PANEL_IN"] + 1.3), 2 * s["PANEL_IN"]),
                             constrained_layout=True)
    for j, (n, a, lab) in enumerate(objs):
        xy = apl.coords(a, embedding)
        apl.scatter_categories(axes[0, j], xy, a.obs["cell_type"], P["cell_type"], P["ct_order"],
                               f"{n} · cell type", s, legend=(j == len(objs) - 1))
        lab = np.asarray(lab).astype(str)
        pal, order = apl.cluster_palette(lab)
        apl.scatter_categories(axes[1, j], xy, lab, pal, order, f"{n} · {len(order)} clusters", s,
                               legend_cols=2 if len(order) > 12 else 1)
        axes[0, j].set_title(f"{n} · cell type", fontsize=10, color=LAYER_COLORS.get(n, INK))
        axes[1, j].set_title(f"{n} · {len(order)} clusters", fontsize=10, color=LAYER_COLORS.get(n, INK))
    fig.suptitle(title or f"Gene vs isoform embeddings · {embedding} · {gene_ad.n_obs:,} cells", fontsize=13)
    return fig


def plot_cluster_markers(iso_ad, labels, cluster, marker_rows, embedding="integrated", settings=None,
                         layer_name="", subtitle=None):
    """Panel 0: the cluster on the isoform embedding. Then its markers (one colour each), as row 2 of
    atlas_plots.plot_gene_atlas. `marker_rows`: rows of marker_table for this cluster."""
    import matplotlib.pyplot as plt
    import atlas_plots as apl
    import gencode_as_plots as gp
    s = apl.S(settings)
    xy = apl.coords(iso_ad, embedding)
    lab = np.asarray(labels).astype(str)
    rows = list(marker_rows.itertuples())
    n = 1 + len(rows)
    fig, axes = plt.subplots(1, n, figsize=(n * s["PANEL_IN"] * 0.95, s["PANEL_IN"] * 1.12), constrained_layout=True)
    axes = np.atleast_1d(axes)
    m = lab == str(cluster)
    apl.scatter_values(axes[0], xy, m.astype(float), color=INK, s=s, colorbar=False,
                       title=f"cluster {cluster}" + (f"\n{subtitle}" if subtitle else ""))
    for k, (ax, r) in enumerate(zip(axes[1:], rows)):
        v = apl.feature_values(iso_ad, r.transcript_id, s["EXPRESSION"])
        sub = f"log2FC {r.log2fc:.1f} · {r.pct_in:.0%} vs {r.pct_out:.0%}\ngene log2FC {r.gene_log2fc:.1f}"
        extra = getattr(r, "novelty_class", None)
        if extra and extra not in ("nan", "None"):
            sub += f" · {extra.replace('_', ' ')}"
        apl.scatter_values(ax, xy, v, color=gp.isoform_color(k), s=s, title=f"{r.transcript_name}\n{sub}")
        ax.title.set_fontsize(8.5)
    fig.suptitle(f"{layer_name} isoform cluster {cluster} · {int(m.sum()):,} cells · top markers", fontsize=12)
    return fig


def plot_share_bars(tab, colors, labels_map=None, title="", xlabel="share of isoforms"):
    """Stacked horizontal bars: rows of `tab` = sets, columns = classes (shares summing to 1)."""
    import matplotlib.pyplot as plt
    order = [k for k in colors if k in tab.columns] + [k for k in tab.columns if k not in colors]
    fig, ax = plt.subplots(figsize=(9, 0.55 * len(tab) + 1.0), constrained_layout=True)
    left = np.zeros(len(tab))
    for k in order:
        ax.barh(range(len(tab)), tab[k], left=left, color=colors.get(k, "#9aa3ab"), edgecolor="white", lw=0.6,
                label=(labels_map or {}).get(k, k))
        left += tab[k].to_numpy()
    ax.set_yticks(range(len(tab))); ax.set_yticklabels(tab.index, fontsize=8.5); ax.invert_yaxis()
    ax.set_xlim(0, 1); ax.set_xlabel(xlabel, fontsize=8.5)
    ax.legend(bbox_to_anchor=(1, 1), loc="upper left", frameon=False, fontsize=7)
    _clean(ax)
    ax.set_title(title, fontsize=10, loc="left")
    return fig


def plot_marker_novelty(markers, fc_ad, colors, labels_map=None, title="", col="novelty_class"):
    """Share of markers (all / isoform-specific) vs all atlas models by a var class column
    (flightcollapse: novelty_class; hybrid: hybrid_class = GENCODE or the fc novelty class)."""
    nc = fc_ad.var[col].astype(str)
    mk = markers[markers["is_marker"]].drop_duplicates("transcript_id")
    sets = {"all atlas models": nc.value_counts(normalize=True),
            "marker isoforms": mk["transcript_id"].map(nc).value_counts(normalize=True),
            "isoform-specific markers": mk[mk["isoform_specific"]]["transcript_id"].map(nc).value_counts(normalize=True)}
    tab = pd.DataFrame({k: v for k, v in sets.items() if len(v)}).fillna(0).T
    n = {"all atlas models": len(nc), "marker isoforms": len(mk),
         "isoform-specific markers": int(mk["isoform_specific"].sum())}
    tab.index = [f"{k} ({n[k]:,})" for k in tab.index]
    fig = plot_share_bars(tab, colors, labels_map, title or "Novelty of the flightcollapse marker isoforms")
    return fig, tab


def plot_split(gene_ad, iso_ad, gene_labels, iso_labels, gene_cluster, layer_name="", embedding="integrated",
               settings=None, note=""):
    """One gene-level cluster cut by isoform clustering: its cells coloured by isoform cluster on the
    gene embedding and on the isoform embedding (every other cell = background)."""
    import matplotlib.pyplot as plt
    import atlas_plots as apl
    import gencode_as_plots as gp
    s = apl.S(settings)
    gl = np.asarray(gene_labels).astype(str); il = np.asarray(iso_labels).astype(str)
    m = gl == str(gene_cluster)
    parts = pd.Series(il[m]).value_counts()
    pal = {p: gp.isoform_color(k) for k, p in enumerate(parts.index)}
    fig, axes = plt.subplots(1, 2, figsize=(2 * s["PANEL_IN"] + 2.2, s["PANEL_IN"] + 0.3), constrained_layout=True)
    for ax, a, what in ((axes[0], gene_ad, "gene"), (axes[1], iso_ad, f"{layer_name} isoform")):
        xy = apl.coords(a, embedding)
        ps = apl.point_size(len(xy), s)
        ax.scatter(xy[~m, 0], xy[~m, 1], s=ps * 0.8, c=s["BG_COLOR"], alpha=s["BG_ALPHA"], lw=0, rasterized=True)
        s_fg = {**s, "POINT_SCALE": s["POINT_SCALE"] * m.sum() / len(m)}     # same point size as the full map
        apl.scatter_categories(ax, xy[m], il[m], pal, list(parts.index), f"{what} embedding", s_fg,
                               legend=(a is iso_ad))
    fig.suptitle(f"gene cluster {gene_cluster} · {int(m.sum()):,} cells · split by {layer_name} isoform clusters"
                 + (f"\n{note}" if note else ""), fontsize=11)
    return fig


def plot_knn(metrics: dict, cfg=None):
    """Distributions of the per-cell kNN metrics per layer (median and IQR per cell type)."""
    import matplotlib.pyplot as plt
    cols = [("celltype_purity", "cell-type purity of kNN"), ("sample_entropy", "sample mixing of kNN (1 = global mix)"),
            ("gene_knn_overlap", "kNN shared with the gene embedding")]
    cols = [cc for cc in cols if any(cc[0] in m for m in metrics.values())]
    names = list(metrics)
    fig, axes = plt.subplots(1, len(cols), figsize=(4.0 * len(cols), 3.3), constrained_layout=True)
    for ax, (col, lab) in zip(np.atleast_1d(axes), cols):
        data = [metrics[n][col].dropna().to_numpy() if col in metrics[n] else np.array([]) for n in names]
        pos = [i for i, d in enumerate(data) if len(d)]
        bp = ax.boxplot([data[i] for i in pos], positions=pos, widths=0.55, showfliers=False, patch_artist=True,
                        medianprops={"color": INK, "lw": 1.2})
        for patch, i in zip(bp["boxes"], pos):
            patch.set_facecolor(LAYER_COLORS.get(names[i], "#c9ced3")); patch.set_alpha(0.75); patch.set_edgecolor("none")
        for i in pos:
            ax.text(i, 1.02, f"{np.mean(data[i]):.3f}", ha="center", va="bottom", fontsize=7.5, color=MUTED,
                    transform=ax.get_xaxis_transform())
        ax.set_xticks(range(len(names))); ax.set_xticklabels(names, fontsize=8)
        ax.set_title(lab, fontsize=9, loc="left", pad=14); ax.tick_params(labelsize=7.5)
        _clean(ax)
    fig.suptitle(f"kNN structure of each embedding (k = {C_(cfg)['KNN_K']}, {C_(cfg)['REP']}); numbers = means",
                 fontsize=11)
    return fig
