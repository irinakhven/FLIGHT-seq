#!/usr/bin/env python3
"""Stage `project`: place hold-out cells on the frozen all19 atlas without changing it.

1. Rebuild the atlas PCA model from atlas.layers['counts'] with the exact build sequence
   (normalize_total 1e4, log1p, Seurat HVG by sample, scale max 10, arpack PCA seed 0) and check that
   the projection path reproduces atlas.obsm['X_pca'] for the atlas cells.
2. Project a query library (hold-out QC cells, or one in-sample library left out = LOSO comparator)
   onto that PCA, run Harmony on reference + query with the atlas settings, and transfer labels with
   the atlas's own rule: k=31 neighbours, weights 1/(d + 1e-3). UMAP position = weighted mean of the
   neighbours' release UMAP coordinates. The frozen atlas file is never modified.
3. Mapping quality: vote share of the winning label, and the query cell's mean neighbour distance
   relative to the reference cells' own neighbour distance (1 = as close as atlas cells are to each
   other). LOSO libraries also give accuracy against their atlas labels.
Writes to projection/: query_cells.tsv.gz, summary.tsv, loso_confusion.tsv, composition.tsv,
atlas_cells.tsv.gz (UMAP + labels for plotting), pca_rebuild_check.json.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hv_config import CONFIG, PATHS  # noqa: E402

os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/flight_atlas_numba")
EMB = dict(target_sum=10_000, n_hvg=5_000, n_pcs=40, max_value=10)


def rebuild_pca(atlas, sc):
    """The atlas PCA model: HVG names, scaling mean/std, centre and loadings."""
    import anndata as ad
    from threadpoolctl import threadpool_limits
    a = ad.AnnData(X=atlas.layers["counts"].astype(np.float32).copy(), obs=atlas.obs[["sample"]].copy(),
                   var=pd.DataFrame(index=atlas.var_names))
    prev = sc.settings.n_jobs
    sc.settings.n_jobs = 1
    try:
        with threadpool_limits(limits=1):
            sc.pp.normalize_total(a, target_sum=EMB["target_sum"])
            sc.pp.log1p(a)
            n_hvg = min(EMB["n_hvg"], a.n_vars - 1)
            sc.pp.highly_variable_genes(a, n_top_genes=n_hvg, batch_key="sample", flavor="seurat")
            sub = a[:, a.var.highly_variable].copy()
            sc.pp.scale(sub, max_value=EMB["max_value"])
            n_pcs = min(EMB["n_pcs"], sub.n_vars - 1, sub.n_obs - 1)
            sc.tl.pca(sub, n_comps=n_pcs, svd_solver="arpack", random_state=CONFIG["SEED"])
    finally:
        sc.settings.n_jobs = prev
    X = np.asarray(sub.X)
    model = dict(hvg=sub.var_names.to_numpy(), mean=sub.var["mean"].to_numpy(dtype=np.float64),
                 std=sub.var["std"].to_numpy(dtype=np.float64), center=X.mean(axis=0).astype(np.float64),
                 pcs=np.asarray(sub.varm["PCs"], dtype=np.float64), x_pca_refit=np.asarray(sub.obsm["X_pca"]))
    return model


def transform(counts, var_names, model, chunk=10_000):
    """counts: cells x var_names (sparse) -> PCA coordinates in the atlas model (row chunks)."""
    counts = sparse.csr_matrix(counts)
    if counts.shape[0] > chunk:
        return np.vstack([transform(counts[i:i + chunk], var_names, model, chunk)
                          for i in range(0, counts.shape[0], chunk)])
    counts = counts.astype(np.float64)
    tot = np.asarray(counts.sum(axis=1)).ravel()
    tot[tot == 0] = 1
    norm = sparse.diags(EMB["target_sum"] / tot) @ counts
    norm.data = np.log1p(norm.data)
    col = pd.Index(var_names).get_indexer(model["hvg"])
    X = np.zeros((counts.shape[0], len(model["hvg"])))
    ok = col >= 0
    X[:, ok] = norm[:, col[ok]].toarray()
    std = np.where(model["std"] == 0, 1.0, model["std"])
    X = np.clip((X - model["mean"]) / std, -EMB["max_value"], EMB["max_value"])
    return (X - model["center"]) @ model["pcs"]


def align_signs(a, b):
    """Per-PC sign so that a matches b; returns signed a and the max abs difference."""
    s = np.sign(np.sum(a * b, axis=0))
    s[s == 0] = 1
    a2 = a * s
    return a2, float(np.max(np.abs(a2 - b))), s


def harmony_joint(ref_pca, ref_samples, q_pca, q_sample):
    import harmonypy
    meta = pd.DataFrame({"sample": np.concatenate([np.asarray(ref_samples, dtype=str),
                                                   np.repeat(q_sample, len(q_pca))])})
    res = harmonypy.run_harmony(np.vstack([ref_pca, q_pca]), meta, "sample", random_state=CONFIG["SEED"],
                                verbose=False)
    z = np.asarray(res.Z_corr)
    z = z if z.shape[0] == len(meta) else z.T
    return z[:len(ref_pca)], z[len(ref_pca):]


def knn_transfer(ref_z, q_z, labels, k):
    from sklearn.neighbors import NearestNeighbors
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        nn = NearestNeighbors(n_neighbors=k, n_jobs=1).fit(ref_z)
        dist, nbr = nn.kneighbors(q_z)
    w = 1.0 / (dist + 1e-3)
    out = {}
    for name, lab in labels.items():
        cats = pd.Index(pd.unique(lab))
        code = cats.get_indexer(lab)
        votes = np.zeros((len(q_z), len(cats)))
        np.add.at(votes, (np.repeat(np.arange(len(q_z)), k), code[nbr].ravel()), w.ravel())
        best = votes.argmax(axis=1)
        out[name] = cats[best].to_numpy()
        out[f"{name}_confidence"] = votes[np.arange(len(q_z)), best] / votes.sum(axis=1)
    return out, dist, nbr, w


def ref_self_distance(ref_z, k, n=5000, seed=0):
    from sklearn.neighbors import NearestNeighbors
    rng = np.random.default_rng(seed)
    pick = rng.choice(len(ref_z), size=min(n, len(ref_z)), replace=False)
    nn = NearestNeighbors(n_neighbors=k + 1).fit(ref_z)
    d, _ = nn.kneighbors(ref_z[pick])
    return float(np.median(d[:, 1:].mean(axis=1)))


def run_query(name, role, q_counts, q_ids, atlas, model, ref_mask, truth=None):
    k = CONFIG["KNN"]
    q_pca = transform(q_counts, atlas.var_names, model)
    ref_pca = np.asarray(atlas.obsm["X_pca"])[ref_mask]
    ref_z, q_z = harmony_joint(ref_pca, atlas.obs["sample"].to_numpy()[ref_mask], q_pca, name)
    labels = {"cell_type": atlas.obs["cell_type"].astype(str).to_numpy()[ref_mask],
              "isoform_cluster": atlas.obs["isoform_cluster"].astype(str).to_numpy()[ref_mask]}
    tr, dist, nbr, w = knn_transfer(ref_z, q_z, labels, k)
    umap = np.asarray(atlas.obsm[CONFIG["UMAP_KEY"]])[ref_mask]
    pos = (umap[nbr] * w[..., None]).sum(axis=1) / w.sum(axis=1)[:, None]
    base = ref_self_distance(ref_z, k)
    orig = np.asarray(atlas.obsm["X_pca_harmony"])[ref_mask]
    shift = float(np.median(np.linalg.norm(ref_z - orig, axis=1)))
    df = pd.DataFrame(dict(library=name, role=role, cell=q_ids, cell_type=tr["cell_type"],
                           cell_type_confidence=tr["cell_type_confidence"], isoform_cluster=tr["isoform_cluster"],
                           isoform_cluster_confidence=tr["isoform_cluster_confidence"],
                           knn_mean_dist=dist.mean(axis=1), dist_ratio=dist.mean(axis=1) / base,
                           umap_1=pos[:, 0], umap_2=pos[:, 1]))
    if truth is not None:
        df["true_cell_type"] = truth["cell_type"]
        df["true_isoform_cluster"] = truth["isoform_cluster"]
    summ = dict(library=name, role=role, cells=len(df), median_confidence=df.cell_type_confidence.median(),
                frac_conf_ge_0_8=(df.cell_type_confidence >= 0.8).mean(), median_dist_ratio=df.dist_ratio.median(),
                ref_baseline_knn_dist=base, ref_median_shift_vs_frozen=shift, ref_shift_over_baseline=shift / base)
    if truth is not None:
        summ["cell_type_accuracy"] = (df.cell_type == df.true_cell_type).mean()
        summ["isoform_cluster_accuracy"] = (df.isoform_cluster == df.true_isoform_cluster).mean()
    return df, summ


def main():
    import anndata as ad
    import scanpy as sc
    os.makedirs(PATHS["project"], exist_ok=True)
    print(f"[project] reading {CONFIG['ATLAS_H5AD']}", flush=True)
    atlas = ad.read_h5ad(CONFIG["ATLAS_H5AD"])
    for need in ("counts",):
        if need not in atlas.layers:
            raise SystemExit(f"atlas has no layers['{need}']")
    for need in ("X_pca", "X_pca_harmony", CONFIG["UMAP_KEY"]):
        if need not in atlas.obsm:
            raise SystemExit(f"atlas has no obsm['{need}'] (have {list(atlas.obsm)})")
    atlas.layers["counts"] = sparse.csr_matrix(atlas.layers["counts"])
    pd.DataFrame(dict(cell=atlas.obs_names, sample=atlas.obs["sample"].astype(str),
                      cell_type=atlas.obs["cell_type"].astype(str),
                      isoform_cluster=atlas.obs["isoform_cluster"].astype(str),
                      umap_1=atlas.obsm[CONFIG["UMAP_KEY"]][:, 0], umap_2=atlas.obsm[CONFIG["UMAP_KEY"]][:, 1])
                 ).to_csv(f"{PATHS['project']}/atlas_cells.tsv.gz", sep="\t", index=False)

    print("[project] rebuilding the atlas PCA model", flush=True)
    model = rebuild_pca(atlas, sc)
    replay = transform(atlas.layers["counts"], atlas.var_names, model)
    frozen = np.asarray(atlas.obsm["X_pca"])[:, :replay.shape[1]]
    replay_s, diff_frozen, signs = align_signs(replay, frozen)
    _, diff_refit, _ = align_signs(replay, model["x_pca_refit"])
    model["pcs"] = model["pcs"] * signs                      # orient loadings like the frozen X_pca
    scale = float(np.median(np.abs(frozen)))
    check = dict(n_hvg=int(len(model["hvg"])), n_pcs=int(replay.shape[1]),
                 max_abs_diff_vs_frozen_X_pca=diff_frozen, median_abs_frozen=scale,
                 max_abs_diff_vs_refit=diff_refit,
                 per_pc_corr_min=float(min(np.corrcoef(replay_s[:, i], frozen[:, i])[0, 1]
                                           for i in range(replay.shape[1]))))
    json.dump(check, open(f"{PATHS['project']}/pca_rebuild_check.json", "w"), indent=1)
    print(json.dumps(check, indent=1), flush=True)
    if check["per_pc_corr_min"] < 0.999:
        raise SystemExit("rebuilt PCA does not reproduce the frozen atlas X_pca; check package versions "
                         "against release/all19_final_atlas.json before projecting")

    cells, summ = [], []
    samples = atlas.obs["sample"].astype(str).to_numpy()
    for s in CONFIG["HOLDOUTS"]:
        q = sparse.load_npz(f"{PATHS['libs']}/holdout_{s}_qc_counts.npz")
        chains = np.load(f"{PATHS['libs']}/holdout_{s}_chains.npy", allow_pickle=True)
        bcs = np.load(f"{PATHS['libs']}/holdout_{s}_barcodes.npy", allow_pickle=True)
        to_atlas = pd.Index(atlas.var_names).get_indexer(pd.Index(chains))   # hold-out chain -> atlas column
        qc = q.tocoo()
        keep = to_atlas[qc.col] >= 0
        full = sparse.csr_matrix((qc.data[keep], (qc.row[keep], to_atlas[qc.col[keep]])),
                                 shape=(q.shape[0], atlas.n_vars), dtype=np.float32)
        n_present = int((to_atlas >= 0).sum())
        print(f"[project] {s}: {q.shape[0]:,} QC cells; {n_present:,}/{atlas.n_vars:,} atlas chains expressed; "
              f"{full.sum() / max(q.sum(), 1):.1%} of QC UMIs on atlas chains", flush=True)
        df, sm = run_query(s, "holdout", full, [f"{s}:{b}" for b in bcs], atlas, model,
                           np.ones(atlas.n_obs, dtype=bool))
        sm["atlas_chains_expressed"] = n_present
        sm["umi_share_on_atlas_chains"] = float(full.sum() / max(q.sum(), 1))
        cells.append(df), summ.append(sm)
    for s in CONFIG["LOSO_SAMPLES"]:
        qm = samples == s
        print(f"[project] LOSO {s}: {qm.sum():,} atlas cells as query", flush=True)
        truth = {"cell_type": atlas.obs["cell_type"].astype(str).to_numpy()[qm],
                 "isoform_cluster": atlas.obs["isoform_cluster"].astype(str).to_numpy()[qm]}
        df, sm = run_query(s, "loso", atlas.layers["counts"][qm], atlas.obs_names[qm].to_numpy(), atlas, model,
                           ~qm, truth=truth)
        cells.append(df), summ.append(sm)
    q = pd.concat(cells, ignore_index=True)
    q.to_csv(f"{PATHS['project']}/query_cells.tsv.gz", sep="\t", index=False, float_format="%.5g")
    S = pd.DataFrame(summ)
    S.to_csv(f"{PATHS['project']}/summary.tsv", sep="\t", index=False, float_format="%.4f")
    lo = q[q.role == "loso"]
    pd.crosstab(lo.true_cell_type, lo.cell_type).to_csv(f"{PATHS['project']}/loso_confusion.tsv", sep="\t")
    comp_in = pd.crosstab(atlas.obs["sample"].astype(str), atlas.obs["cell_type"].astype(str), normalize="index")
    comp_ho = pd.crosstab(q[q.role == "holdout"].library, q[q.role == "holdout"].cell_type, normalize="index")
    comp = pd.concat([comp_in.assign(source="atlas_label"), comp_ho.assign(source="transferred")]).fillna(0)
    comp.index.name = "library"
    comp.to_csv(f"{PATHS['project']}/composition.tsv", sep="\t", float_format="%.4f")
    print(S.to_string(index=False))
    print(f"[project] done -> {PATHS['project']}")


if __name__ == "__main__":
    main()
