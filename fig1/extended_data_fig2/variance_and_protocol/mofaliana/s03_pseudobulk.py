"""
Step 3 - pseudobulk profiles per library x cell type, for each version.

For every (sample, cell type) group:
  counts     summed raw counts over the global gene space   (pb_counts_<v>.h5ad)
  expr       mean log-normalised expression on the joint HVGs (pb_<v>.h5ad, X)
             nonint : plain mean
             harmony: mean + sigma * mean(Z_harmony - Z) @ V^T, i.e. the Harmony
                      shift of the group's cells projected back to gene space
  n_cells

Also writes composition_<v>.csv (cells per sample x cell type).
"""
import os
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

from . import io
from .s02_embed import _lognorm
import config as C


def main():
    md = io.load_metadata()
    edir = io.out_dir("_embedding")
    emb = np.load(os.path.join(edir, "embedding.npz"))
    cells = pd.read_csv(os.path.join(edir, "cells.csv.gz"), usecols=[
        "cell", "sample", "label_nonint", "label_harmony"])
    genes = pd.Index(pd.read_csv(os.path.join(edir, "genes.txt"), header=None)[0].astype(str).values)
    hvg_idx, V, sd = emb["hvg_idx"], emb["V"], emb["sd"]
    D = emb["Zh"] - emb["Z"]                               # per-cell Harmony shift (PC space)
    row_of = pd.Series(np.arange(len(cells)), index=cells["cell"].values)
    hvg = emb["hvg"]

    rows = {v: [] for v in C.VERSIONS}
    expr = {v: [] for v in C.VERSIONS}
    unc = {v: [] for v in C.VERSIONS}
    cnts = {v: [] for v in C.VERSIONS}
    samples = sorted(cells["sample"].unique())
    io.log(f"pseudobulk over {len(samples)} samples")
    for s in samples:
        X, bc, _, tot = io.read_cache_on(s, genes, with_totals=True)
        _, Xl = _lognorm(X, tot)
        Xh = Xl[:, hvg_idx]
        r = row_of.reindex([f"{s}:{b}" for b in bc]).values
        sub = cells.iloc[r]
        for v in C.VERSIONS:
            lab = sub[f"label_{v}"].values
            for ct in pd.unique(lab):
                if ct in (C.DROP_LABELS or []):
                    continue
                m = np.where(lab == ct)[0]
                mean = np.asarray(Xh[m].mean(0)).ravel()
                e = mean
                if v == "harmony":
                    e = mean + sd * (D[r[m]].mean(0) @ V.T)
                rows[v].append((s, ct, len(m)))
                expr[v].append(e.astype(np.float32))
                unc[v].append(mean.astype(np.float32))
                cnts[v].append(sp.csr_matrix(X[m].sum(0)))

    for v in C.VERSIONS:
        obs = pd.DataFrame(rows[v], columns=["sample", "cell_type", "n_cells"])
        obs.index = obs["sample"] + "|" + obs["cell_type"]
        meta = md.reindex(obs["sample"]).reset_index(drop=True)
        meta.index = obs.index
        for c in meta.columns:
            if c not in obs:
                obs[c] = meta[c].values
        obs = obs.astype({c: str for c in obs.columns if obs[c].dtype == object})
        a = ad.AnnData(X=np.vstack(expr[v]), obs=obs, var=pd.DataFrame(index=hvg))
        a.layers["uncorrected"] = np.vstack(unc[v])
        a.uns["expression"] = ("mean log1p(CP10k) on joint HVGs" +
                               (" + Harmony shift projected to gene space" if v == "harmony" else ""))
        a.write_h5ad(os.path.join(io.version_dir(v), f"pb_{v}.h5ad"), compression="gzip")
        b = ad.AnnData(X=sp.vstack(cnts[v]).tocsr(), obs=obs[["sample", "cell_type", "n_cells"]],
                       var=pd.DataFrame(index=genes))
        b.write_h5ad(os.path.join(io.version_dir(v), f"pb_counts_{v}.h5ad"), compression="gzip")
        comp = obs.pivot_table(index="sample", columns="cell_type", values="n_cells",
                               aggfunc="sum", fill_value=0)
        comp.to_csv(os.path.join(io.version_dir(v), f"composition_{v}.csv"))
        io.log(f"  {v}: {len(obs)} profiles, {obs['cell_type'].nunique()} cell types")


if __name__ == "__main__":
    main()
