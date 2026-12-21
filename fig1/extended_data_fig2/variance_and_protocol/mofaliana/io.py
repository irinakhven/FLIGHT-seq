"""Paths, sample discovery, count loading, metadata."""
import os
import io as _io
import re
import glob
import gzip
import json
import time
import zipfile

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmread

from . import _ROOT  # noqa: F401  (puts the project root on sys.path)
import config as C


def log(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


# ------------------------------------------------------------------ output tree

def out_dir(*parts):
    p = os.path.join(C.OUT_ROOT, *[str(x) for x in parts])
    os.makedirs(p, exist_ok=True)
    return p


def version_dir(version, *parts):
    return out_dir(version, *parts)


def cache_path(sample):
    os.makedirs(C.CACHE_DIR, exist_ok=True)
    return os.path.join(C.CACHE_DIR, f"{sample}.npz")


# ------------------------------------------------------------------ metadata

def released_samples():
    return C.RELEASE_SAMPLES.difference(C.EXCLUDE_SAMPLES)


def load_metadata():
    """One row per sample: every factor + QC column from samples_summary.csv."""
    md = pd.read_csv(C.SAMPLES_SUMMARY)
    md = md[md.get("status", "ok").astype(str).eq("ok")] if "status" in md else md
    md = md.drop_duplicates("sample").set_index("sample")
    md = md.loc[md.index.isin(released_samples())].copy()
    for s, fix in (C.FACTOR_OVERRIDES or {}).items():
        for k, v in fix.items():
            if s in md.index:
                md.loc[s, k] = v
    std = set()
    if C.STD_SAMPLES_FILE and os.path.exists(C.STD_SAMPLES_FILE):
        std = {l.strip() for l in open(C.STD_SAMPLES_FILE)
               if l.strip() and not l.startswith("#")}
    md["is_std"] = md.index.isin(std)
    return md


def sample_list(md=None):
    md = load_metadata() if md is None else md
    keep = released_samples()
    s = [x for x in md.index if x in keep]
    if C.ONLY_SAMPLES:
        s = [x for x in s if x in set(C.ONLY_SAMPLES)]
    return sorted(s)


def load_joint_cells(cols=None):
    """Cells of the bd_retorg joint object with their marker-based labels."""
    use = ["cell", "sample", C.LABEL_SOURCE_COL]
    if cols:
        use += [c for c in cols if c not in use]
    df = pd.read_csv(C.JOINT_EMBEDDING, usecols=lambda c: c in use, low_memory=False)
    df = df.loc[df["sample"].isin(released_samples())].copy()
    df["barcode"] = df["cell"].str.split(":", n=1).str[1]
    return df


# ------------------------------------------------------------------ count sources

def _manifest():
    if not C.SAMPLE_MANIFEST:
        return {}
    m = pd.read_csv(C.SAMPLE_MANIFEST, sep="\t", header=None, names=["sample", "path"])
    return dict(zip(m["sample"], m["path"]))


def find_source(sample):
    """Path of a sample's filtered count matrix (MEX zip preferred, mtx fallback)."""
    m = _manifest()
    if sample in m:
        return m[sample]
    d = os.path.join(C.SAMPLES_DIR, sample)
    z = [p for p in glob.glob(os.path.join(d, "*_RSEC_MolsPerCell_MEX.zip"))
         if "Unfiltered" not in os.path.basename(p)]
    if z:
        return sorted(z)[0]
    mtx = glob.glob(os.path.join(d, "*_matrix.mtx"))
    if mtx:
        return sorted(mtx)[0]
    raise FileNotFoundError(f"no count matrix for {sample} in {d}")


def _make_unique(names):
    seen, out = {}, []
    for n in names:
        if n in seen:
            seen[n] += 1
            out.append(f"{n}-{seen[n]}")
        else:
            seen[n] = 0
            out.append(n)
    return np.array(out, dtype=object)


def load_counts(path):
    """(cells x genes csr int32, barcodes, gene symbols) from a MEX zip or mtx."""
    if path.endswith(".zip"):
        with zipfile.ZipFile(path) as zf:
            names = {os.path.basename(n): n for n in zf.namelist()}

            def _read(key):
                n = [v for k, v in names.items() if k.startswith(key)][0]
                raw = zf.read(n)
                return gzip.decompress(raw) if n.endswith(".gz") else raw

            X = mmread(_io.BytesIO(_read("matrix.mtx")))
            bc = pd.read_csv(_io.BytesIO(_read("barcodes")), header=None)[0].astype(str).values
            ft = pd.read_csv(_io.BytesIO(_read("features")), header=None, sep="\t")
            genes = ft[1].astype(str).values if ft.shape[1] > 1 else ft[0].astype(str).values
    else:
        stem = path[: -len("_matrix.mtx")]
        X = mmread(path)
        bc = pd.read_csv(stem + "_cells.txt", header=None)[0].astype(str).values
        genes = pd.read_csv(stem + "_genes.txt", header=None)[0].astype(str).values
    X = sp.csr_matrix(X.T, dtype=np.int32)          # genes x cells -> cells x genes
    return X, bc, _make_unique(genes)


# ------------------------------------------------------------------ cache

def save_cache(sample, X, barcodes, genes, labels):
    np.savez_compressed(cache_path(sample), data=X.data, indices=X.indices,
                        indptr=X.indptr, shape=np.array(X.shape),
                        barcodes=np.asarray(barcodes, dtype="U"),
                        genes=np.asarray(genes, dtype="U"),
                        labels=np.asarray(labels, dtype="U"))


def read_cache(sample):
    z = np.load(cache_path(sample), allow_pickle=False)
    X = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
    return X, z["barcodes"], z["genes"], z["labels"]


def read_cache_on(sample, gene_index, with_totals=False):
    """Cached counts re-indexed onto a global gene list (missing genes = 0).

    with_totals=True also returns each cell's library size over ALL its genes,
    so normalisation does not depend on the global gene filter.
    """
    X, bc, genes, labels = read_cache(sample)
    tot = np.asarray(X.sum(1)).ravel()
    pos = gene_index.get_indexer(genes)
    keep = pos >= 0
    Xc = X.tocsc()[:, np.where(keep)[0]]
    cols = pos[keep]
    coo = Xc.tocoo()
    out = sp.csr_matrix((coo.data, (coo.row, cols[coo.col])),
                        shape=(X.shape[0], len(gene_index)), dtype=np.float32)
    if with_totals:
        return out, bc, labels, tot
    return out, bc, labels


def write_json(obj, path):
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, default=str)
