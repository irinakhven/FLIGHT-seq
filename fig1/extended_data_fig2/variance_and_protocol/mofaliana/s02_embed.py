"""
Step 2 - one joint PCA, its Harmony correction, and embedding-aware labels.

Streams the per-sample caches three times, so the 210k-cell joint matrix is
never held in memory:

  pass 1  per-gene mean/variance of normalised counts (Seurat-flavour HVGs) and
          of log-normalised values (scaling)
  pass 2  covariance of the scaled HVG matrix  ->  PCA loadings V (genes x PCs)
  pass 3  PC scores Z = scale(x) @ V

Then Harmony on Z (key = sample, as in bd_retorg), and for each version a
k-nearest-neighbour majority vote that smooths the per-cell marker labels on
that version's graph:

  nonint   kNN on Z
  harmony  kNN on Z_harmony

Writes results/_embedding/:
  embedding.npz      Z, Zh, V, mu, sigma, hvg names, cell ids
  cells.csv.gz       one row per cell: sample, marker label, label_nonint,
                     label_harmony, PC1-10, PCh1-10
  genes.txt          global gene space (genes in >= MIN_CELLS_PER_GENE cells)
  label_summary.csv  label counts and agreement between versions
"""
import os
import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import io
import config as C


def _lognorm(X, tot=None):
    """normalize_total(target) + log1p; library size from ALL genes of the cell."""
    tot = np.asarray(X.sum(1)).ravel() if tot is None else np.asarray(tot, dtype=float).copy()
    tot[tot == 0] = 1
    Xn = sp.diags((C.NORM_TARGET_SUM / tot).astype(np.float32)) @ X
    Xl = Xn.copy()
    Xl.data = np.log1p(Xl.data)
    return Xn.tocsr(), Xl.tocsr()


def gene_space(samples):
    """Genes detected in >= MIN_CELLS_PER_GENE joint cells across all samples."""
    det = {}
    for s in samples:
        X, _, genes, _ = io.read_cache(s)
        d = np.asarray((X > 0).sum(0)).ravel()
        for g, n in zip(genes, d):
            det[g] = det.get(g, 0) + int(n)
    det = pd.Series(det)
    keep = det[det >= C.MIN_CELLS_PER_GENE].sort_index()
    return pd.Index(keep.index), det


def seurat_hvg(mean, var, n_top):
    """scanpy flavor='seurat' on pooled stats of normalised (non-log) counts."""
    mean = np.where(mean == 0, 1e-12, mean)
    disp = var / mean
    disp[disp == 0] = np.nan
    disp = np.log(disp)
    lmean = np.log1p(mean)
    df = pd.DataFrame({"means": lmean, "disp": disp})
    df["bin"] = pd.cut(df["means"], bins=20)
    g = df.groupby("bin", observed=True)["disp"]
    m, s = g.transform("mean"), g.transform("std")
    s = s.fillna(0)
    one = s == 0                                         # single-gene bins, as scanpy
    s[one] = m[one]
    m[one] = 0
    df["disp_norm"] = (df["disp"] - m) / s
    order = df["disp_norm"].fillna(-np.inf).sort_values(ascending=False)
    return np.sort(order.index[:n_top].values), df


def knn_vote(Z, labels, k, min_own=None):
    """Outlier correction of per-cell labels on a kNN graph.

    A cell keeps its own label unless fewer than `min_own` of its k nearest
    neighbours share it; then it takes the neighbourhood majority. This fixes
    isolated marker-score calls without dissolving rare types that form their
    own local structure (cones, progenitors).
    """
    from pynndescent import NNDescent
    min_own = C.LABEL_KNN_MIN_OWN if min_own is None else min_own
    idx, _ = NNDescent(Z, n_neighbors=k, random_state=C.SEED, n_jobs=C.N_JOBS,
                       low_memory=True).neighbor_graph
    lab = pd.Categorical(labels)
    codes = lab.codes
    n, n_lev = len(labels), len(lab.categories)
    counts = np.zeros((n, n_lev), dtype=np.int32)
    for j in range(k):
        np.add.at(counts, (np.arange(n), codes[idx[:, j]]), 1)
    own = counts[np.arange(n), codes] / k
    win = counts.argmax(1)
    keep = own >= min_own
    win[keep] = codes[keep]
    return np.asarray(lab.categories)[win]


def main():
    md = io.load_metadata()
    samples = [s for s in io.sample_list(md) if os.path.exists(io.cache_path(s))]
    edir = io.out_dir("_embedding")
    io.log(f"embedding {len(samples)} samples")

    genes, det = gene_space(samples)
    io.log(f"  gene space: {len(genes):,} genes (>= {C.MIN_CELLS_PER_GENE} cells)")
    G = len(genes)

    # ---------------- pass 1: moments
    n = 0
    s_n = np.zeros(G); ss_n = np.zeros(G)       # normalised counts
    s_l = np.zeros(G); ss_l = np.zeros(G)       # log-normalised
    cell_ids, cell_samples, cell_labels = [], [], []
    for s in samples:
        X, bc, lab, tot = io.read_cache_on(s, genes, with_totals=True)
        Xn, Xl = _lognorm(X, tot)
        n += X.shape[0]
        s_n += np.asarray(Xn.sum(0)).ravel(); ss_n += np.asarray(Xn.multiply(Xn).sum(0)).ravel()
        s_l += np.asarray(Xl.sum(0)).ravel(); ss_l += np.asarray(Xl.multiply(Xl).sum(0)).ravel()
        cell_ids += [f"{s}:{b}" for b in bc]
        cell_samples += [s] * len(bc)
        cell_labels += list(lab)
    mean_n = s_n / n
    var_n = (ss_n - n * mean_n ** 2) / (n - 1)
    hvg_idx, hvg_table = seurat_hvg(mean_n, var_n, C.N_HVG)
    mu = (s_l / n)[hvg_idx]
    sd = np.sqrt(np.maximum((ss_l[hvg_idx] - n * mu ** 2) / (n - 1), 1e-12))
    hvg = genes[hvg_idx]
    io.log(f"  pass 1: {n:,} cells, {len(hvg)} HVGs")

    def scaled(Xl):
        Y = (Xl[:, hvg_idx].toarray() - mu) / sd
        np.clip(Y, None, C.SCALE_MAX_VALUE, out=Y)
        return Y

    # ---------------- pass 2: covariance -> PCA
    cov = np.zeros((len(hvg), len(hvg)))
    ysum = np.zeros(len(hvg))
    for s in samples:
        X, _, _, tot = io.read_cache_on(s, genes, with_totals=True)
        Y = scaled(_lognorm(X, tot)[1])
        cov += Y.T @ Y
        ysum += Y.sum(0)
    # after clipping the columns are no longer exactly centred; centre the covariance
    ym = ysum / n
    cov = (cov - n * np.outer(ym, ym)) / (n - 1)
    evals, evecs = np.linalg.eigh(cov)
    order = np.argsort(evals)[::-1][: C.N_PCS]
    V = evecs[:, order]
    var_ratio = evals[order] / evals.sum()
    # deterministic sign: largest-|loading| gene positive
    V *= np.sign(V[np.abs(V).argmax(0), np.arange(V.shape[1])])
    io.log(f"  pass 2: PCA, top-{C.N_PCS} PCs explain {var_ratio.sum():.1%}")

    # ---------------- pass 3: scores
    Z = np.zeros((n, C.N_PCS), dtype=np.float32)
    i = 0
    for s in samples:
        X, _, _, tot = io.read_cache_on(s, genes, with_totals=True)
        Y = scaled(_lognorm(X, tot)[1]) - ym
        Z[i: i + Y.shape[0]] = Y @ V
        i += Y.shape[0]

    # ---------------- Harmony
    import harmonypy
    meta = pd.DataFrame({C.HARMONY_KEY: cell_samples})
    ho = harmonypy.run_harmony(Z.astype(np.float64), meta, C.HARMONY_KEY,
                               max_iter_harmony=C.HARMONY_MAX_ITER,
                               random_state=C.SEED, ncores=C.N_JOBS, verbose=False)
    Zh = np.asarray(ho.Z_corr)
    if Zh.shape != Z.shape:
        Zh = Zh.T
    Zh = Zh.astype(np.float32)
    io.log("  Harmony done")

    # ---------------- labels
    base = pd.Series(cell_labels).replace(C.LABEL_MERGE or {}).values
    labels = {}
    for ver, emb in (("nonint", Z), ("harmony", Zh)):
        if C.LABEL_MODE == "knn_vote":
            labels[ver] = knn_vote(emb[:, : C.N_PCS_GRAPH], base, C.LABEL_KNN_K)
        else:
            labels[ver] = base
        io.log(f"  labels {ver}: {np.mean(labels[ver] == base):.1%} agree with marker calls")

    cells = pd.DataFrame({"cell": cell_ids, "sample": cell_samples,
                          "marker_label": base,
                          "label_nonint": labels["nonint"],
                          "label_harmony": labels["harmony"]})
    for j in range(10):
        cells[f"PC{j+1}"] = Z[:, j]
        cells[f"PCh{j+1}"] = Zh[:, j]
    cells.to_csv(os.path.join(edir, "cells.csv.gz"), index=False)
    np.savez(os.path.join(edir, "embedding.npz"), Z=Z, Zh=Zh, V=V, mu=mu, sd=sd, ym=ym,
             hvg=np.asarray(hvg, dtype="U"), hvg_idx=hvg_idx, var_ratio=var_ratio,
             cells=np.asarray(cell_ids, dtype="U"))
    pd.Series(genes).to_csv(os.path.join(edir, "genes.txt"), index=False, header=False)
    hvg_table.index = genes
    hvg_table.loc[hvg].to_csv(os.path.join(edir, "hvg_table.csv"))

    summ = pd.crosstab(cells["label_nonint"], cells["label_harmony"])
    summ.to_csv(os.path.join(edir, "label_crosstab_nonint_vs_harmony.csv"))
    counts = pd.DataFrame({k: cells[c].value_counts() for k, c in
                           (("marker", "marker_label"), ("nonint", "label_nonint"),
                            ("harmony", "label_harmony"))}).fillna(0).astype(int)
    counts.to_csv(os.path.join(edir, "label_counts.csv"))
    io.write_json({"n_cells": int(n), "n_genes": int(G), "n_hvg": int(len(hvg)),
                   "pca_var_ratio_total": float(var_ratio.sum()),
                   "agree_nonint_marker": float(np.mean(labels["nonint"] == base)),
                   "agree_harmony_marker": float(np.mean(labels["harmony"] == base)),
                   "agree_nonint_harmony": float(np.mean(labels["nonint"] == labels["harmony"]))},
                  os.path.join(edir, "embedding_summary.json"))
    io.log("  wrote results/_embedding/")


if __name__ == "__main__":
    main()
