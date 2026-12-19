"""
UMI downsampling and saturation curves.

The multinomial downsampling is done sparsely: only the non-zero entries of a
cell are touched, so a 20k x 30k matrix never becomes dense. This is the same
statistic as the dense loop in the original scripts (a multinomial draw of
`target` UMIs from the cell's own count distribution) but orders of magnitude
cheaper in both time and memory.
"""
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, issparse

from . import config as C


def _as_csr(X):
    return X.tocsr() if issparse(X) else csr_matrix(np.asarray(X))


def downsample_to_target(X, target_counts, seed=None):
    """Downsample every cell to `target_counts` UMIs.

    Cells whose total is already <= target are copied through unchanged.

    Returns
    -------
    X_ds : csr_matrix, same shape as X
    mask : bool array, True where the cell had enough counts to be downsampled
    """
    seed = C.DOWNSAMPLE_SEED if seed is None else seed
    rng = np.random.default_rng(seed)
    Xc = _as_csr(X)
    if Xc.dtype.kind == "f":                      # counts stored as float
        Xc = Xc.copy()
        Xc.data = np.rint(Xc.data)

    indptr, indices, data = Xc.indptr, Xc.indices, Xc.data
    totals = np.asarray(Xc.sum(axis=1)).ravel()
    mask = totals > target_counts

    new_data = data.astype(np.int64, copy=True)
    for i in np.flatnonzero(mask):
        lo, hi = indptr[i], indptr[i + 1]
        row = data[lo:hi].astype(np.int64)
        total = int(row.sum())
        if total <= target_counts:
            continue
        # multinomial over the cell's own non-zero genes only
        new_data[lo:hi] = rng.multinomial(int(target_counts), row / total)

    out = csr_matrix((new_data, indices.copy(), indptr.copy()), shape=Xc.shape)
    out.eliminate_zeros()
    return out, mask


def apply_depth(adata, level, seed=None, layer_out=None):
    """Return a copy of `adata` downsampled to `level` ('raw' = untouched).

    The eligibility mask and its percentage are written into .obs / .uns.
    """
    out = adata.copy()
    if level == "raw":
        out.obs["ds_eligible"] = True
        out.uns["depth_level"] = "raw"
        out.uns["pct_cells_above_target"] = 100.0
        return out

    X_ds, mask = downsample_to_target(out.X, int(level), seed=seed)
    if layer_out:
        out.layers[layer_out] = X_ds
    else:
        out.X = X_ds
    out.obs["ds_eligible"] = mask
    out.uns["depth_level"] = int(level)
    out.uns["pct_cells_above_target"] = float(mask.sum() / max(len(mask), 1) * 100)
    return out


def compute_downsampled_metrics(X, target_counts, seed=None):
    """genes/cell and counts/cell after downsampling to a common depth."""
    X_ds, mask = downsample_to_target(X, target_counts, seed=seed)
    genes = np.asarray((X_ds > 0).sum(axis=1)).ravel()
    counts = np.asarray(X_ds.sum(axis=1)).ravel()
    return {
        "ds_target": int(target_counts),
        "ds_median_genes": float(np.median(genes)) if len(genes) else np.nan,
        "ds_median_counts": float(np.median(counts)) if len(counts) else np.nan,
        "ds_mean_genes": float(np.mean(genes)) if len(genes) else np.nan,
        "n_cells_above_target": int(mask.sum()),
        "pct_cells_above_target": float(mask.sum() / max(len(mask), 1) * 100),
    }


def compute_saturation_curve(X, sample_name, targets=None, min_cells=None, seed=None):
    """Median genes/cell across a ladder of depths.

    At each target only cells with raw counts >= target contribute, which is
    what makes the curve comparable between samples of different depth.
    """
    targets = targets or C.SATURATION_TARGETS
    min_cells = C.SATURATION_MIN_CELLS if min_cells is None else min_cells

    rows = []
    for target in targets:
        X_ds, mask = downsample_to_target(X, target, seed=seed)
        n_elig = int(mask.sum())
        pct = float(n_elig / max(mask.shape[0], 1) * 100)
        if n_elig < min_cells:
            rows.append(dict(sample=sample_name, target=target, median_genes=np.nan,
                             mean_genes=np.nan, n_cells_eligible=n_elig,
                             pct_cells_eligible=pct))
            continue
        sub = X_ds[mask]
        genes = np.asarray((sub > 0).sum(axis=1)).ravel()
        rows.append(dict(sample=sample_name, target=target,
                         median_genes=float(np.median(genes)),
                         mean_genes=float(np.mean(genes)),
                         n_cells_eligible=n_elig, pct_cells_eligible=pct))
    return pd.DataFrame(rows)
