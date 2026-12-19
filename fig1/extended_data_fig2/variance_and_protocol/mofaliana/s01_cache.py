"""
Step 1 - cache raw counts of the joint-object cells, one compact file per sample.

The bd_retorg joint object (up to 2,000 post-QC cells per library, 210k cells
over 113 libraries) defines which cells enter every downstream step, so the
cell set is identical to the one behind the embedding explorer and Fig. 1c.

    python -m mofaliana.s01_cache            # all samples
    python -m mofaliana.s01_cache BD_46 BD_70
"""
import os
import sys
import numpy as np
import pandas as pd

from . import io
import config as C


def downsample(X, target, seed):
    """Multinomial downsampling of each cell above `target` UMIs to exactly `target`."""
    X = X.tocsr().astype(np.int64)
    rng = np.random.default_rng(seed)
    tot = np.asarray(X.sum(1)).ravel()
    for i in np.where(tot > target)[0]:
        a, b = X.indptr[i], X.indptr[i + 1]
        v = X.data[a:b]
        X.data[a:b] = rng.multinomial(target, v / v.sum())
    X.eliminate_zeros()
    return X.astype(np.int32)


def cache_sample(sample, cells):
    out = io.cache_path(sample)
    if os.path.exists(out) and not C.OVERWRITE:
        return "cached"
    src = io.find_source(sample)
    X, bc, genes = io.load_counts(src)
    sub = cells[cells["sample"] == sample]
    pos = pd.Index(bc).get_indexer(sub["barcode"].values)
    if (pos < 0).any():
        raise ValueError(f"{sample}: {(pos < 0).sum()} joint cells not in {src}")
    X = X[pos]
    if C.DOWNSAMPLE_TO:
        X = downsample(X, int(C.DOWNSAMPLE_TO), C.DOWNSAMPLE_SEED)
    nz = np.asarray((X > 0).sum(0)).ravel() > 0        # drop all-zero genes
    io.save_cache(sample, X[:, nz], sub["barcode"].values, genes[nz],
                  sub[C.LABEL_SOURCE_COL].astype(str).values)
    return f"{X.shape[0]} cells x {nz.sum()} genes  <- {os.path.basename(src)}"


def main(samples=None):
    md = io.load_metadata()
    samples = samples or io.sample_list(md)
    cells = io.load_joint_cells()
    io.log(f"caching {len(samples)} samples, {len(cells):,} joint cells")
    failed = []
    for i, s in enumerate(samples, 1):
        try:
            io.log(f"  [{i}/{len(samples)}] {s}: {cache_sample(s, cells)}")
        except Exception as exc:                       # keep going, report at the end
            failed.append((s, repr(exc)))
            io.log(f"  [{i}/{len(samples)}] {s}: FAILED {exc!r}")
    if failed:
        pd.DataFrame(failed, columns=["sample", "error"]).to_csv(
            os.path.join(io.out_dir(), "cache_failures.csv"), index=False)
        io.log(f"{len(failed)} failures -> results/cache_failures.csv")


if __name__ == "__main__":
    main(sys.argv[1:] or None)
