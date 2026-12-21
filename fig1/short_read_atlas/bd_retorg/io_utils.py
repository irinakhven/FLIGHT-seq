"""Sample discovery and loading (BD Rhapsody mtx/txt/csv exports)."""
import os
import re
import glob
import numpy as np
import pandas as pd
from scipy.io import mmread

from . import config as C


# ------------------------------------------------------------------ discovery

def canonical_bd_id(name: str) -> str:
    """Normalise any folder or file stem to 'BD_<id>[suffix]'.

    1334_BD-150_OrgW   -> BD_150
    Lib_1172_BD14      -> BD_14
    BD_174aLibrary_1386-> BD_174a
    BD-46-ribo-dpl     -> BD_46_ribodpl
    """
    s = str(name)
    s = re.sub(r"^Lib_?\d+_", "", s)
    s = re.sub(r"^\d{3,5}_", "", s)
    s = re.sub(r"_?[Ll]ibrary_?\d+$", "", s)
    s = re.sub(r"_?[Oo]rg[Ww]?\d*$", "", s)
    s = re.sub(r"_Lib\d+$", "", s)
    s = re.sub(r"_(SR|LR)$", "", s)
    m = re.match(r".*?BD[-_ ]?(\d+[a-z]?)(.*)$", s)
    if not m:
        return s
    rest = re.sub(r"[^A-Za-z0-9]+", "_", m.group(2)).strip("_")
    rest = rest.replace("ribo_dpl", "ribodpl").replace("ribodepleted", "ribodpl")
    return f"BD_{m.group(1)}" + (f"_{rest}" if rest else "")


def find_samples(input_dir=None, folder_glob=None, exclude=None):
    """Locate every sample folder holding a complete mtx/genes/cells/metadata set."""
    input_dir = input_dir or C.INPUT_DIR
    folder_glob = folder_glob or C.FOLDER_GLOB
    exclude = set(exclude if exclude is not None else C.EXCLUDE_SAMPLES)

    samples, skipped = {}, []
    for mtx in sorted(glob.glob(os.path.join(input_dir, folder_glob, "*_matrix.mtx"))):
        sample_dir = os.path.dirname(mtx)
        stem = os.path.basename(mtx)[: -len("_matrix.mtx")]
        need = {
            "genes":    os.path.join(sample_dir, f"{stem}_genes.txt"),
            "cells":    os.path.join(sample_dir, f"{stem}_cells.txt"),
            "metadata": os.path.join(sample_dir, f"{stem}_metadata.csv"),
        }
        sid = canonical_bd_id(os.path.basename(sample_dir))
        if sid not in C.RELEASE_SAMPLES or sid in exclude:
            continue
        missing = [k for k, p in need.items() if not os.path.exists(p)]
        if missing:
            skipped.append((sid, sample_dir, missing))
            continue
        if sid in samples:                      # keep the first, flag the clash
            skipped.append((sid, sample_dir, ["duplicate id"]))
            continue
        samples[sid] = dict(sample_id=sid, stem=stem, dir=sample_dir,
                            source_folder=os.path.basename(sample_dir),
                            matrix=mtx, **need,
                            metrics_summary=os.path.join(
                                sample_dir, f"{stem}_Metrics_Summary.csv"))
    return samples, skipped


# -------------------------------------------------------------------- loading

def load_sample(info, verbose=True):
    """Read one sample into an AnnData (cells x genes, raw integer counts)."""
    import scanpy as sc

    if verbose:
        print(f"  loading {info['sample_id']} from {info['source_folder']}")

    matrix = mmread(info["matrix"])                     # genes x cells
    adata = sc.AnnData(X=matrix.T.tocsr())              # -> cells x genes

    genes = pd.read_csv(info["genes"], header=None)[0].values.astype(str)
    cells = pd.read_csv(info["cells"], header=None)[0].values.astype(str)
    adata.var_names = genes
    adata.obs_names = cells.astype(str)
    adata.var_names_make_unique()

    try:
        meta = pd.read_csv(info["metadata"], index_col=0)
        meta.index = meta.index.astype(str)
        if adata.obs_names.intersection(meta.index).size:
            # reindex keeps each column's own dtype; building an object Series
            # and filling it turns numeric columns into mixed float/NaN objects,
            # which h5py cannot write.
            meta = meta.reindex(adata.obs_names)
            for col in meta.columns:
                adata.obs[f"bd_{col}"] = meta[col].values
    except Exception as exc:                            # metadata is optional
        print(f"    ! could not attach metadata ({exc})")

    adata.obs["sample"] = info["sample_id"]
    adata.obs["source_folder"] = info["source_folder"]
    if verbose:
        print(f"    {adata.n_obs:,} cells x {adata.n_vars:,} genes")
    return adata


def sanitize_obs(adata, verbose=False):
    """Make every .obs / .var column h5ad-writable.

    anndata writes an `object` column as a string array, and h5py refuses when
    the objects are not strings — a numeric column carrying NaN, a mixed column
    from a metadata join, a column of Python floats. Each object column is
    therefore coerced to numeric when it fully can be, and to string otherwise
    (missing values become ""). Numeric and categorical columns are untouched.
    """
    for frame, name in ((adata.obs, "obs"), (adata.var, "var")):
        for col in list(frame.columns):
            s = frame[col]
            if s.dtype != object:
                continue
            num = pd.to_numeric(s, errors="coerce")
            if num.notna().sum() and num.isna().sum() == s.isna().sum():
                frame[col] = num.astype(float)          # genuinely numeric
                if verbose:
                    print(f"    obs/{name}.{col}: object -> float")
            else:
                frame[col] = s.astype(str).replace({"nan": "", "None": "", "<NA>": ""})
                if verbose:
                    print(f"    obs/{name}.{col}: object -> str")
    return adata


def write_h5ad(adata, path):
    """Sanitise then write, so one odd metadata column cannot lose the sample."""
    sanitize_obs(adata)
    adata.write(path)
    return path


def parse_metrics_summary(path):
    """Pull the flat key->value pairs out of a BD *_Metrics_Summary.csv."""
    if not path or not os.path.exists(path):
        return {}
    out, section = {}, None
    try:
        with open(path, "r", encoding="utf-8", errors="ignore") as fh:
            lines = [l.rstrip("\n") for l in fh]
        i = 0
        while i < len(lines) - 1:
            line = lines[i].strip()
            if line.startswith("#"):
                section = line.strip("#").strip().replace(" ", "_")
                i += 1
                continue
            keys = [k.strip() for k in lines[i].split(",")]
            vals = [v.strip() for v in lines[i + 1].split(",")]
            if len(keys) == len(vals) and any(keys):
                for k, v in zip(keys, vals):
                    if not k:
                        continue
                    name = f"rhap_{section}_{k}" if section else f"rhap_{k}"
                    name = re.sub(r"[^A-Za-z0-9_]+", "_", name).strip("_")
                    try:
                        out[name] = float(v.replace("%", ""))
                    except (ValueError, AttributeError):
                        out[name] = v
                i += 2
            else:
                i += 1
    except Exception as exc:
        print(f"    ! metrics summary unreadable ({exc})")
    return out


# --------------------------------------------------------------------- output

def depth_tag(level):
    return "raw" if level == "raw" else f"ds{int(level)}"


def depth_dir(level, root=None):
    return os.path.join(root or C.OUTPUT_ROOT, depth_tag(level))


def ensure_tree(level, root=None):
    """Create <root>/<depth>/{samples,comparison} and return the two paths."""
    base = depth_dir(level, root)
    samples = os.path.join(base, "samples")
    comparison = os.path.join(base, "comparison")
    for d in (samples, comparison):
        os.makedirs(d, exist_ok=True)
    return samples, comparison
