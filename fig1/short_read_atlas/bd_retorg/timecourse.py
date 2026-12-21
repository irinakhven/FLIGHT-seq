#!/usr/bin/env python3
"""
Developmental timecourse: pseudotime vs recorded week, and per-week signatures.

    python -m bd_retorg.timecourse --depth raw
    python -m bd_retorg.timecourse --depth raw --output-root "$FLIGHTSEQ_DATA/BD_SR_analysis_std"

Three questions, in order:

1. Does the pseudotemporal ordering of the samples agree with the recorded
   week of development? Diffusion pseudotime (DPT) is computed globally and
   again independently inside each annotated cell type, then correlated with
   the week label at cell level and at sample level.

2. For every annotated cell type, is there a signature specific to each
   recorded timepoint? One-vs-rest per week, inside the cell type.

3. Is that signature an age effect or a processing-day effect? Week, batch and
   experiment date are perfectly confounded in this design (Cramer's V = 1.00),
   so a naive per-week signature cannot tell them apart. Where a week was
   collected in two or more organoid batches, a gene is only kept if it moves
   the same way in every one of those batches independently.

Reads   <OUTPUT_ROOT>/<depth>/comparison/joint/joint_processed.h5ad
Writes  <OUTPUT_ROOT>/<depth>/comparison/timecourse/
"""
import os
import gc
import sys
import time
import argparse
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

from . import config as C

warnings.filterwarnings("ignore")

# ================================ CONFIG ==================================

# How the trajectory is anchored. "youngest_week" roots on the earliest recorded
# week, which fixes the direction of travel but makes agreement with week order
# partly circular — the correlation excluding the root week is reported next to
# it for that reason. "progenitor" roots on the highest retinal-progenitor score
# and is independent of the labels.
ROOT_MODE = "youngest_week"
PROGENITOR_MARKERS = ["PAX6", "SOX2", "VSX2", "RAX", "SIX3", "LHX2", "HES5", "NOTCH1"]

# Corrections to the sheet. The shared ones now live in config.FACTOR_OVERRIDES
# and config.DERIVED_SAMPLES, and are read from there at load time, so the
# timecourse and the explorer cannot disagree about a sample's week. Add a
# durable correction THERE, not here.
#
# What is left here is the timecourse-only layer: a week you want to try in one
# run without changing anything else. It is applied after the config values and
# wins over them, and --set-week / --set-obs feed straight into it.
WEEK_OVERRIDES = {}
OBS_OVERRIDES = {}

# Samples to leave out. Mostly for asking "does the answer depend on these?" —
# run once with them and once without, e.g. the grey/low-quality LU-31 set.
EXCLUDE_SAMPLES = list(C.EXCLUDE_SAMPLES)

# The samples the sheet marks grey (discarded / low quality), for --exclude-discarded.
# They are one organoid batch on one day and a titration of RT conditions, not
# biological replicates, so a week that rests on them alone rests on one batch.
DISCARDED_SAMPLES = ["BD_81", "BD_82", "BD_84", "BD_85", "BD_87", "BD_88"]

WEEK_KEY = "age_week_nominal"
TYPE_KEY = "predicted_cell_type"
BATCH_KEY = "organoid_batch"
SAMPLE_KEY = "sample"

MISSING_LABELS = {"", "nan", "none", "na", "n/a", "<na>", "unknown"}

N_DCS = 15                     # diffusion components for DPT
MIN_CELLS_PER_TYPE = 500       # a cell type below this gets no own trajectory
MIN_WEEKS_PER_TYPE = 3         # ...nor does one spanning fewer weeks than this
MIN_CELLS_PER_WEEK = 25        # a week contributes to a type only above this
MAX_CELLS_PER_TYPE = 25000     # cells used for one cell type's trajectory
ONLY_TYPES = None              # set by --types to rerun a single cell type
ONLY_SAMPLES = None            # set by --samples / --sample-file
SUBSAMPLE_STRATIFY = "sample"  # keep every sample's share when capping

# Re-embedding. The joint PCA was built to separate cell types, so inside one
# cell type its axes are mostly other types' variation. HVG and PCA are redone
# on the cells of the unit alone before the graph, the trajectory and PAGA.
# Note the gene universe is whatever the joint object carries (the joint HVGs),
# so a gene variable only within this cell type and dropped globally cannot
# come back here — that would need the joint rebuilt over all genes.
REEMBED = True
REEMBED_HVG = 2000

# Harmony on the unit's own PCA. Off by default, and the reason is worth stating:
# week and organoid batch are largely confounded in this design, so correcting on
# batch removes part of the age signal along with the batch effect. A trajectory
# that SURVIVES this is not a batch artefact; one that disappears may have been
# either. Run both and compare — neither version is the right answer on its own.
REEMBED_HARMONY = False
HARMONY_KEY = "organoid_batch"     # "sample" is the stricter, blunter choice
HARMONY_MAX_ITER = 20
REEMBED_PCS = 30
REEMBED_NEIGHBORS = 15
REEMBED_UMAP = True

# Cell types analysed together as one lineage, in addition to being analysed
# on their own. A precursor and the cells it becomes only form a trajectory if
# they are in the same embedding.
RUN_GROUPS = True
LINEAGE_GROUPS = {
    "Photoreceptor_lineage": ["Photoreceptor_precursors", "Rod_photoreceptors",
                              "Cone_photoreceptors"],
    "Progenitor_glia": ["Retinal_progenitors", "Cycling_cells", "Muller_glia"],
    "Interneurons": ["Amacrine_cells", "Horizontal_cells", "Bipolar_cells",
                     "Retinal_ganglion_cells"],
}

# PAGA on the re-embedding: which groups connect to which, by week and by
# within-unit cluster.
RUN_PAGA = True
SKIP_GLOBAL = False            # the all-cells trajectory: slowest, least useful
PAGA_LEIDEN_RES = 0.6
PAGA_THRESHOLD = 0.05          # edges below this are not drawn

# Supervised check, independent of any rooting: does any PC track the week?
PC_SCAN_N = 20

# early -> intermediate -> mature. Weeks are read from the data; these two
# numbers only say where the boundaries fall.
STAGE_EARLY_MAX = 20.0         # week <= this is "early"
STAGE_MATURE_MIN = 38.0        # week >= this is "mature"

# signatures
SIG_METHOD = "wilcoxon"
SIG_TOP_N = 40                 # genes kept per (cell type, week) before filtering
SIG_MIN_LFC = 0.25             # log2 fold change floor
SIG_MAX_PADJ = 0.05
CROSS_BATCH_REQUIRED = True    # keep only genes replicated across batches
CROSS_BATCH_MIN = 2            # ...in at least this many batches of that week
CROSS_BATCH_MIN_LFC = 0.10     # per-batch log2 FC floor, same sign in all

HEATMAP_TOP_N = 6              # genes per week shown in the heatmap
FIGURE_DPI = 150
RANDOM_SEED = 0

# ==========================================================================


def _print(msg):
    print(msg, flush=True)


def _f(x, nd=3):
    return "  n/a" if x is None or not np.isfinite(x) else f"{x:.{nd}f}"


def _pct(x):
    return "n/a" if x is None or not np.isfinite(x) else f"{x*100:.0f}%"


def _header(text):
    _print(f"\n{'='*74}\n{text}\n{'='*74}")


# ------------------------------------------------------------------ loading

def _config_corrections(adata):
    """Week and obs corrections that config already states.

    Two sources, in this order:
      * DERIVED_SAMPLES — a library with no sheet row of its own takes the
        week and batch of the sample it was made from, if its own are blank.
      * FACTOR_OVERRIDES — explicit per-sample values; these win.

    Reading them here rather than keeping a second copy is the point: a week
    corrected for the explorer is then automatically the week the timecourse
    uses, and the two can no longer drift apart.
    """
    weeks, obs = {}, {}
    have = adata.obs[SAMPLE_KEY].astype(str)
    present = {_norm_id(x) for x in pd.unique(have.to_numpy())}

    def value_for(sample, col):
        m = have.to_numpy() == sample
        if not m.any() or col not in adata.obs:
            return None
        vals = pd.Series(adata.obs.loc[m, col].to_numpy()).dropna()
        vals = vals[~vals.astype(str).str.strip().str.lower().isin(MISSING_LABELS)]
        return vals.iloc[0] if len(vals) else None

    for child, spec in (getattr(C, "DERIVED_SAMPLES", {}) or {}).items():
        parent = spec.get("from")
        if parent is None or _norm_id(child) not in present:
            continue
        pname = next((x for x in pd.unique(have.to_numpy())
                      if _norm_id(x) == _norm_id(parent)), None)
        if pname is None:
            continue
        if value_for(child, WEEK_KEY) is None:
            pw = value_for(pname, WEEK_KEY)
            if pw is not None and np.isfinite(float(pw)):
                weeks[child] = float(pw)
        if value_for(child, BATCH_KEY) is None:
            pb = value_for(pname, BATCH_KEY)
            if pb is not None:
                obs.setdefault(BATCH_KEY, {})[child] = pb
        for col, val in spec.items():
            if col == "from":
                continue
            if col == WEEK_KEY:
                weeks[child] = float(val)
            elif col in adata.obs:
                obs.setdefault(col, {})[child] = val

    for sample, spec in (getattr(C, "FACTOR_OVERRIDES", {}) or {}).items():
        for col, val in spec.items():
            if col == WEEK_KEY:
                weeks[sample] = float(val)
            elif col in adata.obs:
                obs.setdefault(col, {})[sample] = val
    return weeks, obs


def load_joint(path):
    import scanpy as sc

    _print(f"  reading {path}")
    adata = sc.read_h5ad(path)
    _print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    missing = [k for k in (WEEK_KEY, TYPE_KEY, SAMPLE_KEY) if k not in adata.obs]
    if missing:
        raise SystemExit(f"joint object is missing {missing} in .obs — rerun the "
                         f"joint analysis with the current bd_retorg")

    adata.obs[WEEK_KEY] = pd.to_numeric(adata.obs[WEEK_KEY], errors="coerce")

    # the shared corrections first, then this module's own on top
    cfg_weeks, cfg_obs = _config_corrections(adata)
    weeks = {**cfg_weeks, **(WEEK_OVERRIDES or {})}
    obs_over = {c: dict(v) for c, v in cfg_obs.items()}
    for col, mapping in (OBS_OVERRIDES or {}).items():
        obs_over.setdefault(col, {}).update(mapping)

    if weeks:
        have = adata.obs[SAMPLE_KEY].astype(str).to_numpy()
        lut = {_norm_id(x): x for x in pd.unique(have)}
        absent = []
        for sample, week in weeks.items():
            name = lut.get(_norm_id(sample))
            if name is None:
                absent.append(sample)
                continue
            m = have == name
            was = adata.obs.loc[m, WEEK_KEY].iloc[0]
            adata.obs.loc[m, WEEK_KEY] = float(week)
            _print(f"  week override: {name} {'w%g' % was if np.isfinite(was) else 'no week'}"
                   f" -> w{float(week):g}  ({int(m.sum()):,} cells)")
        if absent:
            _print(f"  ! week overrides for samples not in this object: "
                   f"{', '.join(absent)}")

    for col, mapping in obs_over.items():
        if col not in adata.obs:
            _print(f"  ! obs override for '{col}': no such column")
            continue
        have = adata.obs[SAMPLE_KEY].astype(str).to_numpy()
        lut = {_norm_id(x): x for x in pd.unique(have)}
        adata.obs[col] = adata.obs[col].astype(object)
        for sample, value in mapping.items():
            name = lut.get(_norm_id(sample))
            if name is None:
                _print(f"  ! obs override for {sample}: not in this object")
                continue
            m = have == name
            adata.obs.loc[m, col] = value
            _print(f"  obs override: {name}.{col} -> {value}  ({int(m.sum()):,} cells)")

    keep = adata.obs[WEEK_KEY].notna() & adata.obs[TYPE_KEY].notna()
    if (~keep).any():
        lost = adata.obs.loc[~keep, SAMPLE_KEY].astype(str)
        gone = sorted(set(lost) - set(adata.obs.loc[keep, SAMPLE_KEY].astype(str)))
        _print(f"  dropping {int((~keep).sum()):,} cells with no week or no cell type")
        if gone:
            _print(f"  ! these samples have no recorded week and drop out entirely: "
                   f"{', '.join(gone)}")
        adata = adata[keep.to_numpy()].copy()
        adata.uns["_graph_stale"] = True
    return adata


def _norm_id(x):
    """BD14, BD_14 and bd-14 are the same sample."""
    return "".join(ch for ch in str(x).upper() if ch.isalnum())


def drop_samples(adata, unwanted):
    """Remove the named samples, reporting what was actually there to remove.

    The point of this is the paired run: the same analysis with and without a
    set of samples says whether they are carrying the result. Excluding is not
    the same as never adding them — the joint embedding these cells sit in was
    still fitted with them present.
    """
    have = adata.obs[SAMPLE_KEY].astype(str).to_numpy()
    lut = {}
    for s in pd.unique(have):
        lut.setdefault(_norm_id(s), []).append(s)
    drop, missing = [], []
    for w in unwanted:
        hits = lut.get(_norm_id(w))
        if hits:
            drop.extend(hits)
        else:
            missing.append(w)
    if missing:
        _print(f"  ! asked to exclude samples that are not here: {', '.join(missing)}")
    if not drop:
        return adata
    m = ~np.isin(have, drop)
    if not m.any():
        raise SystemExit("excluding those samples leaves nothing to analyse")
    _print(f"  excluding {len(set(drop))} samples, {int((~m).sum()):,} cells: "
           f"{', '.join(sorted(set(drop)))}")
    sub = adata[m].copy()
    sub.uns["_graph_stale"] = True
    return sub


def filter_samples(adata, wanted):
    """Keep only the requested samples, reporting anything that is not there."""
    have = adata.obs[SAMPLE_KEY].astype(str).to_numpy()
    lut = {}
    for s in pd.unique(have):
        lut.setdefault(_norm_id(s), []).append(s)
    keep, missing = [], []
    for w in wanted:
        hits = lut.get(_norm_id(w))
        if hits:
            keep.extend(hits)
        else:
            missing.append(w)
    if missing:
        _print(f"  ! not found in the joint object: {', '.join(missing)}")
    if not keep:
        raise SystemExit("none of the requested samples are in the joint object")
    m = np.isin(have, keep)
    _print(f"  keeping {len(set(keep))} samples, {int(m.sum()):,} cells")
    sub = adata[m].copy()
    sub.uns["_graph_stale"] = True     # the joint graph was built on all samples
    return sub


# ---------------------------------------------------------------- rooting

def pick_root(adata, mode=None, week_key=WEEK_KEY):
    """Index of the root cell, and a one-line description of how it was chosen."""
    mode = mode or ROOT_MODE
    if mode == "progenitor":
        import scanpy as sc
        present = [g for g in PROGENITOR_MARKERS if g in adata.var_names]
        if len(present) >= 2:
            sc.tl.score_genes(adata, present, score_name="_prog", use_raw=False)
            i = int(np.argmax(adata.obs["_prog"].to_numpy()))
            del adata.obs["_prog"]
            return i, f"highest progenitor score ({', '.join(present[:4])}…)"
        _print("    ! progenitor markers absent, falling back to the youngest week")

    weeks = adata.obs[week_key].to_numpy(float)
    w0 = np.nanmin(weeks)
    idx = np.flatnonzero(weeks == w0)
    # the most central cell of that week, so the root is not an outlier
    if "X_pca" in adata.obsm and len(idx) > 1:
        P = np.asarray(adata.obsm["X_pca"])[idx]
        i = idx[int(np.argmin(((P - P.mean(0)) ** 2).sum(1)))]
    else:
        i = int(idx[0])
    return int(i), f"most central cell of week {w0:g} (n={len(idx):,})"


# -------------------------------------------------------------- pseudotime

def _cap_cells(mask, obs, cap, key=None, seed=RANDOM_SEED):
    """Subsample a boolean mask to ``cap`` cells, keeping group proportions.

    Stratifying on the sample keeps every sample — and so every week — in
    proportion, which a plain random draw would only do on average.
    """
    key = key or SUBSAMPLE_STRATIFY
    idx = np.flatnonzero(mask)
    if len(idx) <= cap:
        return mask
    rng = np.random.default_rng(seed)
    if key in obs:
        groups = obs[key].astype(str).to_numpy()[idx]
        keep = []
        share = cap / len(idx)
        for g in pd.unique(groups):
            gi = idx[groups == g]
            k = max(1, int(round(len(gi) * share)))
            keep.append(rng.choice(gi, size=min(k, len(gi)), replace=False))
        sel = np.concatenate(keep)
        if len(sel) > cap:                    # rounding can overshoot
            sel = rng.choice(sel, size=cap, replace=False)
    else:
        sel = rng.choice(idx, size=cap, replace=False)
    out = np.zeros_like(mask, dtype=bool)
    out[np.sort(sel)] = True
    return out


def stage_of(week):
    """early / intermediate / mature for one week value."""
    if week is None or not np.isfinite(week):
        return "unknown"
    if week <= STAGE_EARLY_MAX:
        return "early"
    if week >= STAGE_MATURE_MIN:
        return "mature"
    return "intermediate"


STAGE_ORDER = ["early", "intermediate", "mature"]


def reembed(sub, label, n_hvg=None, n_pcs=None):
    """HVG selection and PCA on the cells of this unit alone.

    The parent graph and embeddings are dropped first: keeping them would let
    the joint PCA — chosen to separate cell types — stand in for variation
    inside one cell type, which is what we are trying to measure.
    """
    import scanpy as sc

    n_hvg = n_hvg or REEMBED_HVG
    n_pcs = n_pcs or REEMBED_PCS

    for k in ("uncorrected", "neighbors", "harmony", "paga", "diffmap_evals"):
        sub.uns.pop(k, None)
    for k in list(sub.obsp.keys()):
        del sub.obsp[k]
    for k in ("X_umap_uncorrected", "X_umap_harmony", "X_diffmap", "X_pca_harmony"):
        sub.obsm.pop(k, None)

    t = time.time()
    k = int(min(n_hvg, max(50, sub.n_vars - 1)))
    try:
        sc.pp.highly_variable_genes(sub, n_top_genes=k, flavor="seurat")
        hv = sub.var["highly_variable"].to_numpy(bool)
    except Exception as exc:
        _print(f"    HVG selection failed ({exc}); using all {sub.n_vars} genes")
        hv = np.ones(sub.n_vars, dtype=bool)
    if hv.sum() < 20:
        hv = np.ones(sub.n_vars, dtype=bool)

    v = sub[:, hv].copy()
    sc.pp.scale(v, max_value=10)
    npc = int(min(n_pcs, min(v.shape) - 1))
    sc.tl.pca(v, n_comps=npc, svd_solver="randomized", random_state=RANDOM_SEED)
    sub.obsm["X_pca"] = np.asarray(v.obsm["X_pca"], dtype=np.float32)
    sub.uns["pca"] = dict(v.uns.get("pca", {}))
    vr = np.asarray(sub.uns["pca"].get("variance_ratio", []), dtype=float)
    del v
    gc.collect()
    _print(f"    re-embedded on {int(hv.sum()):,} HVGs -> {npc} PCs "
           f"({vr[:5].sum()*100:.0f}% of variance in PC1-5, {time.time()-t:.0f}s)")

    if REEMBED_HARMONY:
        sub = harmonise(sub, label)
    return sub


def harmonise(sub, label, key=None, max_iter=None):
    """Harmony on this unit's PCA, keeping the uncorrected version alongside.

    harmonypy is called directly: the scanpy wrapper's orientation of Z_corr
    differs between versions and can silently store a transposed array, so the
    shape is asserted here instead.
    """
    key = key or HARMONY_KEY
    max_iter = max_iter or HARMONY_MAX_ITER
    if key not in sub.obs:
        _print(f"    ! no '{key}' column; Harmony skipped")
        return sub
    levels = sub.obs[key].astype(str).nunique()
    if levels < 2:
        _print(f"    ! only one '{key}' level in this unit; Harmony skipped")
        return sub
    try:
        import harmonypy
        t = time.time()
        ho = harmonypy.run_harmony(sub.obsm["X_pca"], sub.obs, [key],
                                   max_iter_harmony=max_iter)
        Z = np.asarray(ho.Z_corr)
        if Z.shape[0] != sub.n_obs:
            Z = Z.T
        if Z.shape[0] != sub.n_obs:
            raise ValueError(f"unexpected Harmony output shape {Z.shape} "
                             f"for {sub.n_obs} cells")
        sub.obsm["X_pca_uncorrected"] = np.asarray(sub.obsm["X_pca"])
        sub.obsm["X_pca"] = np.ascontiguousarray(Z, dtype=np.float32)
        sub.uns["harmony_key"] = key
        _print(f"    Harmony on '{key}' ({levels} levels), {time.time()-t:.0f}s "
               f"— everything downstream uses the corrected PCs")
    except Exception as exc:
        _print(f"    ! Harmony failed, staying uncorrected ({exc})")
    return sub


DENSE_DIFFMAP_MAX_CELLS = 8000    # above this a dense eigh is too slow/large


def _dense_diffmap(adata, n_comps, neighbors_key=None):
    """scanpy's diffusion map with a dense eigh instead of ARPACK.

    ARPACK does not converge on small, poorly connected subsets — which is
    exactly the situation for a rare cell type. The transition matrix is the
    same one scanpy builds (Coifman density normalisation, symmetrised); only
    the eigensolver differs, so the result is interchangeable with
    ``sc.tl.diffmap`` and ``sc.tl.dpt`` reads it unchanged.
    """
    import scipy.linalg
    from scipy.sparse import issparse

    ck = "connectivities"
    if neighbors_key is not None:
        ck = adata.uns[neighbors_key].get("connectivities_key", ck)
    conn = adata.obsp[ck]
    if adata.n_obs > DENSE_DIFFMAP_MAX_CELLS:
        raise RuntimeError(f"dense diffmap declined for {adata.n_obs} cells")

    W = conn.toarray() if issparse(conn) else np.asarray(conn)
    W = np.asarray(W, dtype=np.float64)
    dens = W.sum(axis=0)
    dens[dens == 0] = 1.0
    W = W / dens[:, None] / dens[None, :]          # Coifman density normalisation
    z = np.sqrt(W.sum(axis=0))
    z[z == 0] = 1.0
    T = W / z[:, None] / z[None, :]
    T = (T + T.T) / 2.0                            # kill numerical asymmetry
    evals, evecs = scipy.linalg.eigh(T)
    evals, evecs = evals[::-1], evecs[:, ::-1]     # decreasing, as scanpy sorts
    k = int(min(n_comps, evecs.shape[1]))
    adata.obsm["X_diffmap"] = np.ascontiguousarray(evecs[:, :k], dtype=np.float32)
    adata.uns["diffmap_evals"] = evals[:k].astype(np.float32)


def run_dpt(adata, label="global", n_dcs=N_DCS, root_mode=None, rebuild_graph=False):
    """Diffusion map + DPT. Returns (values, note).

    ``rebuild_graph`` recomputes the kNN graph on the cells actually present.
    Subsetting an AnnData carries the parent graph across as an induced
    subgraph: every cell keeps only those of its 15 global neighbours that
    happen to be the same cell type, so a subset graph is sparse, fragmented,
    and not the trajectory of that cell type at all. It also makes ARPACK crawl.
    """
    import scanpy as sc

    if adata.n_obs < 50:
        return np.full(adata.n_obs, np.nan), "too few cells"

    # a subset carries the parent's uns, including a root index that points at a
    # cell the subset does not contain
    adata.uns.pop("iroot", None)

    key = None if rebuild_graph else ("uncorrected" if "uncorrected" in adata.uns else None)

    # The stored graph belongs to the object it was built on. Once ANY cell has
    # been dropped — a sample filter, cells with no week — what is left is an
    # induced subgraph: each cell keeps only those of its neighbours that also
    # survived, so the graph is fragmented and ARPACK can spend hours failing to
    # converge on it. Rebuild whenever the cells are not the ones it was built
    # for, and check connectivity even when they are.
    if key is not None and adata.uns.get("_graph_stale", False):
        _print("    stored graph does not match these cells; rebuilding")
        key = None
    if key is not None:
        try:
            from scipy.sparse import csgraph
            ck = adata.uns[key].get("connectivities_key", "connectivities")
            ncomp = csgraph.connected_components(adata.obsp[ck], directed=False,
                                                 return_labels=False)
            if ncomp > max(10, 0.002 * adata.n_obs):
                _print(f"    stored graph has {ncomp:,} disconnected components; "
                       f"rebuilding")
                key = None
        except Exception:
            key = None

    if rebuild_graph or key is None:
        t = time.time()
        sc.pp.neighbors(adata, n_neighbors=min(15, adata.n_obs - 1),
                        n_pcs=min(30, adata.obsm["X_pca"].shape[1]))
        _print(f"    graph rebuilt on {adata.n_obs:,} cells ({time.time()-t:.0f}s)")
        key = None
    try:
        t = time.time()
        want = min(n_dcs, adata.n_obs - 2)
        done = False
        for n_try in (want, max(6, want // 2)):
            try:
                sc.tl.diffmap(adata, n_comps=n_try, neighbors_key=key)
                done = True
                break
            except Exception:                 # ARPACK often fails to converge
                _print(f"    diffmap n_comps={n_try} did not converge, retrying smaller")
        if not done:
            _print("    falling back to a dense eigendecomposition")
            _dense_diffmap(adata, want, neighbors_key=key)
        root, how = pick_root(adata, root_mode)
        adata.uns["iroot"] = root
        sc.tl.dpt(adata, n_dcs=min(n_dcs, adata.obsm["X_diffmap"].shape[1]),
                  neighbors_key=key)
        pt = adata.obs["dpt_pseudotime"].to_numpy(float)
        if not np.isfinite(pt).any():
            return np.full(adata.n_obs, np.nan), "DPT returned no finite values"
        # rank-normalise to [0,1] so types are comparable on one axis
        finite = np.isfinite(pt)
        r = np.full(len(pt), np.nan)
        order = np.argsort(np.argsort(pt[finite]))
        r[finite] = order / max(finite.sum() - 1, 1)
        _print(f"    {label}: root = {how}  ({time.time()-t:.0f}s for diffmap+DPT)")
        return r, how
    except Exception as exc:
        _print(f"    ! DPT failed for {label}: {exc}")
        return np.full(adata.n_obs, np.nan), f"failed: {exc}"


# ------------------------------------------------------------- correlations

def _spearman(a, b, min_n=10):
    """Spearman on the finite pairs. ``min_n`` is lower for sample-level tests,
    where a whole subset can legitimately have fewer than ten samples."""
    from scipy.stats import spearmanr
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < min_n or len(np.unique(b[ok])) < 2:
        return np.nan, np.nan
    r, p = spearmanr(a[ok], b[ok])
    return float(r), float(p)


def _eta_squared(codes, values):
    """Fraction of a PC's variance explained by a categorical factor."""
    ok = np.isfinite(values)
    v, c = values[ok], np.asarray(codes)[ok]
    if len(v) < 10:
        return np.nan
    grand = v.mean()
    ss_tot = ((v - grand) ** 2).sum()
    if ss_tot <= 0:
        return np.nan
    ss_between = 0.0
    for g in pd.unique(c):
        gv = v[c == g]
        if len(gv):
            ss_between += len(gv) * (gv.mean() - grand) ** 2
    return float(ss_between / ss_tot)


PC_SCAN_KEYS = ("best_pc", "best_pc_rho_cell", "best_pc_rho_sample",
                "best_pc_eta2_week", "best_pc_variance_ratio",
                "pc1_rho_cell", "week_variance_explained", "n_pcs_scanned")


def pc_week_scan(sub, weeks, samples, out_dir=None, label=None, n_pcs=None):
    """Does any PC of this unit's own embedding track the recorded week?

    This asks the question DPT asks, without DPT: no root, no direction
    imposed, no graph. If the answer here is no, there was never an ordering
    for a trajectory method to find, and a weak pseudotime correlation is a
    fact about the data rather than about the method.
    """
    n_pcs = n_pcs or PC_SCAN_N
    out = {k: np.nan for k in PC_SCAN_KEYS}
    if "X_pca" not in sub.obsm:
        return out, pd.DataFrame()

    P = np.asarray(sub.obsm["X_pca"])
    n = int(min(n_pcs, P.shape[1]))
    vr = np.asarray(sub.uns.get("pca", {}).get("variance_ratio", []), dtype=float)
    codes = pd.Categorical(np.round(weeks, 3)).codes

    rows = []
    for i in range(n):
        pc = P[:, i].astype(float)
        r, p = _spearman(pc, weeks)
        d = (pd.DataFrame({"s": samples, "pc": pc, "w": weeks})
             .groupby("s", observed=True).mean())
        rs, ps = _spearman(d["pc"].to_numpy(), d["w"].to_numpy(), min_n=5)
        rows.append({"pc": i + 1,
                     "variance_ratio": float(vr[i]) if i < len(vr) else np.nan,
                     "rho_cell": r, "p_cell": p,
                     "rho_sample": rs, "p_sample": ps,
                     "eta2_week": _eta_squared(codes, pc)})
    df = pd.DataFrame(rows)
    if out_dir and label:
        d = os.path.join(out_dir, "units")
        os.makedirs(d, exist_ok=True)
        df.to_csv(os.path.join(d, f"{label}_pc_week_scan.csv"), index=False)

    valid = df.dropna(subset=["rho_cell"])
    if not valid.empty:
        b = valid.loc[valid["rho_cell"].abs().idxmax()]
        out["best_pc"] = int(b["pc"])
        out["best_pc_rho_cell"] = float(b["rho_cell"])
        out["best_pc_rho_sample"] = float(b["rho_sample"])
        out["best_pc_eta2_week"] = float(b["eta2_week"])
        out["best_pc_variance_ratio"] = float(b["variance_ratio"])
    out["pc1_rho_cell"] = float(df.loc[0, "rho_cell"]) if len(df) else np.nan
    # share of this unit's total variance that week accounts for, summed over
    # the scanned PCs and weighted by how much variance each PC carries
    w = df["eta2_week"].to_numpy(float) * df["variance_ratio"].to_numpy(float)
    out["week_variance_explained"] = float(np.nansum(w))
    out["n_pcs_scanned"] = n
    return out, df


PAGA_KEYS = ("paga_week_monotonic", "paga_week_strongest_edge", "n_leiden")


def run_paga(sub, label, out_dir, weeks):
    """PAGA on this unit's own graph, grouped by week and by cluster.

    The week graph answers the question directly: are consecutive weeks the
    ones that connect? The cluster graph is the unsupervised version — the
    clusters are found without the labels, and each one's week composition
    then says whether structure inside the cell type is developmental.
    """
    import scanpy as sc

    out = {k: np.nan for k in PAGA_KEYS}
    d = os.path.join(out_dir, "paga")
    os.makedirs(d, exist_ok=True)

    sub.obs["_weekcat"] = pd.Categorical(
        [f"w{w:g}" if np.isfinite(w) else "NA" for w in weeks],
        categories=[f"w{w:g}" for w in sorted(pd.unique(weeks[np.isfinite(weeks)]))]
        + (["NA"] if not np.isfinite(weeks).all() else []))
    try:
        sc.tl.leiden(sub, resolution=PAGA_LEIDEN_RES, key_added="_leiden",
                     flavor="igraph", n_iterations=2, directed=False)
    except TypeError:                       # older scanpy without flavor=
        sc.tl.leiden(sub, resolution=PAGA_LEIDEN_RES, key_added="_leiden")
    out["n_leiden"] = int(sub.obs["_leiden"].nunique())

    conns = {}
    for key, name in (("_weekcat", "week"), ("_leiden", "leiden")):
        sc.tl.paga(sub, groups=key)
        C = sub.uns["paga"]["connectivities"]
        C = C.toarray() if hasattr(C, "toarray") else np.asarray(C)
        cats = list(sub.obs[key].cat.categories)
        df = pd.DataFrame(C, index=cats, columns=cats)
        df.to_csv(os.path.join(d, f"{label}_paga_{name}.csv"))
        conns[name] = df
        # a graph where every edge is drawn says nothing; keep the stronger half
        off = C_off = C[~np.eye(C.shape[0], dtype=bool)]
        thr = float(max(PAGA_THRESHOLD, np.quantile(off[off > 0], 0.5)
                        if (off > 0).any() else PAGA_THRESHOLD))
        if name == "week":
            # colour the nodes along the week ramp so direction reads at a glance
            sub.uns[f"{key}_colors"] = _week_cmap(len(cats))
        try:
            fig, ax = plt.subplots(figsize=(6.2, 5.6))
            sc.pl.paga(sub, threshold=thr, layout="fr", ax=ax,
                       show=False, frameon=False, fontsize=9,
                       node_size_scale=1.6, random_state=RANDOM_SEED)
            ax.set_title(f"{label} — PAGA by {name}", fontsize=11)
            fig.savefig(os.path.join(d, f"{label}_paga_{name}.png"),
                        dpi=FIGURE_DPI, bbox_inches="tight")
            plt.close(fig)
        except Exception as exc:
            plt.close("all")
            _print(f"    PAGA plot ({name}) skipped: {exc}")

    # per-cluster week composition and mean pseudotime — "is this cluster early?"
    if "dpt_pseudotime" in sub.obs:
        comp = (pd.crosstab(sub.obs["_leiden"], sub.obs["_weekcat"], normalize="index")
                  .round(3))
        comp["mean_pseudotime"] = (sub.obs.groupby("_leiden", observed=True)
                                   ["dpt_pseudotime"].mean())
        comp["n_cells"] = sub.obs["_leiden"].value_counts()
        comp.to_csv(os.path.join(d, f"{label}_leiden_week_composition.csv"))

    # is the strongest partner of each week an adjacent week?
    W = conns.get("week")
    if W is not None and W.shape[0] >= 3:
        cats = [c for c in W.index if c != "NA"]
        wk = [float(c[1:]) for c in cats]
        order = np.argsort(wk)
        cats = [cats[i] for i in order]
        M = W.loc[cats, cats].to_numpy().copy()
        np.fill_diagonal(M, 0.0)
        adj = 0
        for i in range(len(cats)):
            if M[i].max() <= 0:
                continue
            j = int(np.argmax(M[i]))
            adj += int(abs(j - i) == 1)
        out["paga_week_monotonic"] = adj / len(cats)
        i, j = np.unravel_index(np.argmax(M), M.shape)
        out["paga_week_strongest_edge"] = f"{cats[i]}-{cats[j]}"
    for k in ("_weekcat",):
        sub.obs.drop(columns=[k], inplace=True, errors="ignore")
    return out


ORDERING_KEYS = ("spearman_cell", "p_cell", "spearman_cell_excl_root",
                 "p_cell_excl_root", "spearman_sample", "p_sample",
                 "n_samples", "pairs_ordered_correctly")


def ordering_agreement(pt, weeks, samples, root_week=None):
    """Cell-level and sample-level agreement between pseudotime and week.

    Always returns every key, so a cell type whose trajectory failed still
    produces a complete row rather than breaking the summary table.
    """
    out = {k: np.nan for k in ORDERING_KEYS}
    out["spearman_cell"], out["p_cell"] = _spearman(pt, weeks)

    if root_week is not None:
        m = weeks != root_week
        out["spearman_cell_excl_root"], out["p_cell_excl_root"] = \
            _spearman(pt[m], weeks[m])
    else:
        out["spearman_cell_excl_root"] = out["p_cell_excl_root"] = np.nan

    df = pd.DataFrame({"pt": pt, "week": weeks, "sample": samples}).dropna()
    if len(df) and df["pt"].notna().any():
        per = df.groupby("sample").agg(pt=("pt", "median"), week=("week", "first"))
        out["spearman_sample"], out["p_sample"] = \
            _spearman(per["pt"].to_numpy(), per["week"].to_numpy(), min_n=5)
        out["n_samples"] = int(len(per))
        # how often a pair of samples is ordered correctly
        w = per["week"].to_numpy(); t = per["pt"].to_numpy()
        conc = disc = 0
        for i in range(len(w)):
            for j in range(i + 1, len(w)):
                if w[i] == w[j]:
                    continue
                if (t[i] - t[j]) * (w[i] - w[j]) > 0:
                    conc += 1
                else:
                    disc += 1
        out["pairs_ordered_correctly"] = (conc / (conc + disc)) if conc + disc else np.nan
    return out


STAGE_KEYS = ("stage_early_median", "stage_intermediate_median",
              "stage_mature_median", "stage_monotonic", "n_stages")


def stage_agreement(pt, weeks):
    """The early -> intermediate -> mature reading of the same pseudotime.

    Coarser than the week correlation and far more robust: it only asks
    whether the three stages come out in the right order, so a single
    off-trend intermediate week cannot sink it.
    """
    out = {k: np.nan for k in STAGE_KEYS}
    st = np.array([stage_of(w) for w in weeks])
    meds = {}
    for s in STAGE_ORDER:
        v = pt[(st == s) & np.isfinite(pt)]
        if len(v) >= 10:
            meds[s] = float(np.median(v))
            out[f"stage_{s}_median"] = meds[s]
    out["n_stages"] = len(meds)
    present = [s for s in STAGE_ORDER if s in meds]
    if len(present) >= 2:
        vals = [meds[s] for s in present]
        out["stage_monotonic"] = bool(all(b > a for a, b in zip(vals, vals[1:])))
    return out


# -------------------------------------------------------------- signatures

def week_signatures(sub, cell_type, min_cells=MIN_CELLS_PER_WEEK):
    """One-vs-rest per week inside one cell type, then the cross-batch test."""
    import scanpy as sc

    weeks = sub.obs[WEEK_KEY].to_numpy(float)
    counts = pd.Series(weeks).value_counts()
    usable = sorted(counts[counts >= min_cells].index)
    if len(usable) < 2:
        return pd.DataFrame()

    sub = sub[np.isin(weeks, usable)].copy()
    sub.obs["_week"] = pd.Categorical([f"{w:g}" for w in sub.obs[WEEK_KEY]])
    try:
        sc.tl.rank_genes_groups(sub, "_week", method=SIG_METHOD, use_raw=False)
    except Exception as exc:
        _print(f"    ! signature test failed for {cell_type}: {exc}")
        return pd.DataFrame()

    df = sc.get.rank_genes_groups_df(sub, group=None)
    df = df.rename(columns={"group": "week", "names": "gene",
                            "logfoldchanges": "lfc", "pvals_adj": "padj"})
    df["cell_type"] = cell_type
    df = df[(df["lfc"] >= SIG_MIN_LFC) & (df["padj"] <= SIG_MAX_PADJ)]
    df = (df.sort_values(["week", "scores"], ascending=[True, False])
            .groupby("week", observed=True).head(SIG_TOP_N).reset_index(drop=True))
    if df.empty:
        return df

    return cross_batch_filter(sub, df, cell_type)


def cross_batch_filter(sub, sig, cell_type):
    """Keep genes that move the same way in every batch of their week.

    Week, batch and date are perfectly confounded across the design, so a
    one-vs-rest hit for week W could equally be the signature of the day W was
    processed. Where W spans two or more organoid batches, each batch is tested
    on its own against all cells outside W; a real age effect shows up in all of
    them, a processing effect shows up in one.
    """
    if BATCH_KEY not in sub.obs:
        sig["n_batches"] = np.nan
        sig["replicated"] = np.nan
        return sig

    X = sub.X
    genes = {g: i for i, g in enumerate(sub.var_names)}
    weeks = sub.obs["_week"].astype(str).to_numpy()
    batches = sub.obs[BATCH_KEY].astype(str).to_numpy()
    # a sample with no batch recorded cannot testify to replication: counting
    # its blank label as a batch of its own would manufacture a replicate
    batches = np.array(["" if b.strip().lower() in MISSING_LABELS else b
                        for b in batches], dtype=object)

    def col(g):
        j = genes[g]
        v = X[:, j]
        return np.asarray(v.todense()).ravel() if hasattr(v, "todense") else np.asarray(v).ravel()

    rows = []
    for week, block in sig.groupby("week", observed=True):
        in_w = weeks == week
        out_w = ~in_w
        wb = sorted(b for b in set(batches[in_w]) if b)
        for _, r in block.iterrows():
            v = col(r["gene"])
            base = v[out_w].mean()
            lfcs = []
            for b in wb:
                m = in_w & (batches == b)
                if m.sum() < MIN_CELLS_PER_WEEK:
                    continue
                lfcs.append(float(np.log2((v[m].mean() + 1e-9) / (base + 1e-9))))
            n_b = len(lfcs)
            rep = (n_b >= CROSS_BATCH_MIN
                   and all(l >= CROSS_BATCH_MIN_LFC for l in lfcs))
            rows.append({**r.to_dict(), "n_batches": n_b,
                         "batch_lfcs": ";".join(f"{l:.2f}" for l in lfcs),
                         "min_batch_lfc": min(lfcs) if lfcs else np.nan,
                         "replicated": bool(rep)})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------- figures

def _week_cmap(n):
    names = ["navy", "steelblue", "teal", "mediumseagreen", "olive",
             "darkkhaki", "gold", "darkorange", "crimson"]
    import matplotlib.colors as mc
    if n <= 1:
        return [mc.CSS4_COLORS["teal"]]
    idx = np.round(np.linspace(0, len(names) - 1, n)).astype(int)
    return [mc.CSS4_COLORS[names[i]] for i in idx]


def _series_colours(n):
    """Distinct named matplotlib colours for categorical series."""
    import matplotlib.colors as mc
    names = ["teal", "crimson", "gold", "navy", "darkorange", "mediumorchid",
             "olive", "steelblue", "seagreen", "firebrick", "slateblue",
             "chocolate", "mediumvioletred", "darkcyan", "peru", "darkkhaki",
             "orchid", "darkgreen"]
    return [mc.CSS4_COLORS[names[i % len(names)]] for i in range(n)]


def plot_umaps(cells, out_dir):
    """Joint UMAP coloured by pseudotime, by week, and by cell type."""
    if not {"umap_1", "umap_2"}.issubset(cells.columns):
        return
    fig, axes = plt.subplots(1, 3, figsize=(19, 6.2))
    order = np.random.default_rng(0).permutation(len(cells))
    d = cells.iloc[order]

    # with --skip-global there is no global pseudotime; fall back to the
    # per-cell-type values so the panel is not silently blank
    col, title = "pseudotime_global", "Global pseudotime (DPT, rank-normalised)"
    if col not in d or not d[col].notna().any():
        col, title = "pseudotime_type", ("Pseudotime within each cell type\n"
                                         "(global trajectory not run)")
    h = axes[0].scatter(d["umap_1"], d["umap_2"], c=d[col],
                        cmap="cividis", s=1.4, linewidths=0, rasterized=True)
    axes[0].set_title(title)
    plt.colorbar(h, ax=axes[0], shrink=0.8, label="pseudotime")

    weeks = sorted(d["week"].dropna().unique())
    cols = _week_cmap(len(weeks))
    for w, c in zip(weeks, cols):
        m = d["week"] == w
        axes[1].scatter(d.loc[m, "umap_1"], d.loc[m, "umap_2"], s=1.4, color=c,
                        linewidths=0, label=f"w{w:g}", rasterized=True)
    axes[1].set_title("Recorded week of development")
    axes[1].legend(markerscale=6, fontsize=8, loc="center left",
                   bbox_to_anchor=(1.0, 0.5), frameon=False)

    types = sorted(d["cell_type"].dropna().unique())
    tc = plt.cm.tab20(np.linspace(0, 1, max(len(types), 2)))
    for t, c in zip(types, tc):
        m = d["cell_type"] == t
        axes[2].scatter(d.loc[m, "umap_1"], d.loc[m, "umap_2"], s=1.4, color=c,
                        linewidths=0, label=t, rasterized=True)
    axes[2].set_title("Annotated cell type")
    axes[2].legend(markerscale=6, fontsize=7, loc="center left",
                   bbox_to_anchor=(1.0, 0.5), frameon=False)

    for ax in axes:
        ax.set_xticks([]); ax.set_yticks([])
        ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
    fig.suptitle("Trajectory, real time and cell identity on the joint UMAP",
                 fontsize=14, fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "umap_pseudotime_week_type.png"),
                dpi=FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def plot_pseudotime_vs_week(cells, summary, out_dir, col="pseudotime_type"):
    """Per cell type: distribution of pseudotime at each recorded week."""
    types = [t for t in summary.sort_values("spearman_cell", ascending=False)["cell_type"]
             if cells.loc[cells["cell_type"] == t, col].notna().any()]
    if not types:
        return
    ncols = 4
    nrows = int(np.ceil(len(types) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.4 * ncols, 3.4 * nrows),
                             squeeze=False)
    axes = axes.ravel()

    for ax, t in zip(axes, types):
        d = cells[(cells["cell_type"] == t) & cells[col].notna()]
        weeks = sorted(d["week"].dropna().unique())
        cols_ = _week_cmap(len(weeks))
        data = [d.loc[d["week"] == w, col].to_numpy() for w in weeks]
        parts = ax.violinplot(data, showextrema=False, widths=0.85)
        for body, c in zip(parts["bodies"], cols_):
            body.set_facecolor(c); body.set_alpha(0.85); body.set_edgecolor("none")
        for i, arr in enumerate(data, start=1):
            ax.plot([i], [np.median(arr)], marker="_", ms=14, color="black", mew=1.4)
        row = summary.loc[summary["cell_type"] == t]
        r = float(row["spearman_cell"].iloc[0]) if len(row) else np.nan
        rs = float(row["spearman_sample"].iloc[0]) if len(row) else np.nan
        ax.set_title(f"{t}\nrho(cell)={r:.2f}  rho(sample)={rs:.2f}", fontsize=9)
        ax.set_xticks(range(1, len(weeks) + 1))
        ax.set_xticklabels([f"{w:g}" for w in weeks], fontsize=8)
        ax.set_xlabel("recorded week", fontsize=8)
        ax.set_ylabel("pseudotime", fontsize=8)
        ax.grid(True, axis="y", alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
    for j in range(len(types), len(axes)):
        axes[j].axis("off")

    fig.suptitle("Pseudotemporal ordering against recorded week, within each cell type",
                 fontsize=14, fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "pseudotime_vs_week_by_celltype.png"),
                dpi=FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def plot_signature_heatmaps(expr, out_dir, replicated_only=True):
    """Mean scaled expression of the top per-week genes, cell type by cell type."""
    if expr.empty:
        return
    df = expr
    if replicated_only and "replicated" in expr:
        # select the replicated GENES, then keep all of their weeks. Filtering
        # the rows instead would leave each gene visible only in the week it was
        # called, which hides the very thing the heatmap is for: whether the
        # gene is actually specific to that week or merely highest there.
        hits = expr.loc[expr["replicated"], ["cell_type", "gene"]].drop_duplicates()
        df = expr.merge(hits, on=["cell_type", "gene"], how="inner")
    if df.empty:
        _print("    no replicated genes to plot")
        return
    types = sorted(df["cell_type"].unique())
    n = len(types)
    ncols = min(3, n)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(6.4 * ncols, 5.4 * nrows),
                             squeeze=False)
    axes = axes.ravel()

    for ax, t in zip(axes, types):
        d = df[df["cell_type"] == t]
        piv = d.pivot_table(index="gene", columns="week", values="z", aggfunc="mean")
        piv = piv.reindex(columns=sorted(piv.columns, key=float))
        # order genes by the week where they peak, so the block structure shows
        piv = piv.loc[piv.apply(lambda r: (np.nanargmax(r.values), -np.nanmax(r.values)),
                                axis=1).sort_values().index]
        im = ax.imshow(piv.values, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
        ax.set_xticks(range(piv.shape[1]))
        ax.set_xticklabels([f"w{c}" for c in piv.columns], fontsize=9)
        ax.set_yticks(range(piv.shape[0]))
        ax.set_yticklabels(piv.index, fontsize=7)
        ax.set_title(f"{t}  ({piv.shape[0]} genes)", fontsize=11)
        plt.colorbar(im, ax=ax, shrink=0.75, label="z of mean expression")
    for j in range(len(types), len(axes)):
        axes[j].axis("off")

    tag = "cross-batch replicated genes only" if replicated_only else "all candidate genes"
    fig.suptitle(f"Week-specific signature per cell type — {tag}",
                 fontsize=14, fontweight="bold", y=1.005)
    plt.tight_layout(rect=(0, 0, 1, 0.985))
    name = "signature_heatmaps.png" if replicated_only else "signature_heatmaps_all.png"
    plt.savefig(os.path.join(out_dir, name), dpi=FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- pipeline

def signature_expression(adata, sig, top_n=HEATMAP_TOP_N, unit_members=None):
    """Mean expression per (unit, week) of the top genes, z-scored per gene.

    ``unit_members`` maps a lineage-group label to the cell types in it, so a
    group's signature is averaged over its member types rather than looked up
    as an annotation that does not exist.
    """
    unit_members = unit_members or {}
    rows = []
    for t, block in sig.groupby("cell_type", observed=True):
        pick = block[block["replicated"] == True] if "replicated" in block else block
        if pick.empty:
            pick = block
        pick = (pick.sort_values(["week", "scores"], ascending=[True, False])
                    .groupby("week", observed=True).head(top_n))
        genes = [g for g in dict.fromkeys(pick["gene"]) if g in adata.var_names]
        if not genes:
            continue
        members = unit_members.get(t, [t])
        sub = adata[np.isin(adata.obs[TYPE_KEY].astype(str).to_numpy(), members)]
        X = sub[:, genes].X
        X = np.asarray(X.todense()) if hasattr(X, "todense") else np.asarray(X)
        wk = pd.to_numeric(sub.obs[WEEK_KEY], errors="coerce").to_numpy()
        for wi, w in enumerate(sorted(pd.unique(wk[np.isfinite(wk)]))):
            m = wk == w
            if m.sum() < MIN_CELLS_PER_WEEK:
                continue
            means = X[m].mean(0)
            for g, mu in zip(genes, means):
                rows.append({"cell_type": t, "week": f"{w:g}", "gene": g,
                             "mean_expr": float(mu)})
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["z"] = df.groupby(["cell_type", "gene"], observed=True)["mean_expr"].transform(
        lambda s: (s - s.mean()) / (s.std(ddof=0) or 1))
    rep = sig[["cell_type", "week", "gene"]].assign(replicated=True) \
        if "replicated" not in sig else \
        sig.loc[sig["replicated"] == True, ["cell_type", "week", "gene"]].assign(replicated=True)
    df = df.merge(rep.drop_duplicates(), on=["cell_type", "week", "gene"], how="left")
    df["replicated"] = df["replicated"].fillna(False)
    return df


def analyse_unit(adata, mask, label, members, out_dir, weeks, samples, obs,
                 root_week, pt_store=None):
    """One cell type, or one lineage group, end to end.

    Re-embed on its own cells, build the graph there, run DPT, ask the
    supervised PC question, run PAGA, and test the week signatures.
    """
    n = int(mask.sum())
    row = {"unit": label, "members": ";".join(members), "n_cells": n,
           "n_weeks": int(pd.Series(weeks[mask]).dropna().nunique()),
           "status": "ok"}

    use = mask
    if MAX_CELLS_PER_TYPE and n > MAX_CELLS_PER_TYPE:
        use = _cap_cells(mask, obs, MAX_CELLS_PER_TYPE)
        _print(f"    capped to {use.sum():,} cells, stratified by {SUBSAMPLE_STRATIFY}")
    row["n_cells_used"] = int(use.sum())

    sub = adata[use].copy()
    if REEMBED:
        sub = reembed(sub, label)

    pt, note = run_dpt(sub, label, rebuild_graph=True)
    sub.obs["dpt_pseudotime"] = pt
    if pt_store is not None:
        pt_store[use] = pt
    frac = float(np.isfinite(pt).mean()) if len(pt) else 0.0
    row["pct_cells_with_pseudotime"] = frac
    if frac == 0.0:
        row["status"] = f"no trajectory ({note})"
    elif frac < 0.5:
        row["status"] = f"partial trajectory ({frac:.0%} of cells reachable)"

    row.update(ordering_agreement(pt, weeks[use], samples[use], root_week))
    row.update(stage_agreement(pt, weeks[use]))
    _print(f"    rho(cell)={_f(row['spearman_cell'])}  "
           f"rho(sample)={_f(row['spearman_sample'])}  "
           f"pairs correct={_pct(row['pairs_ordered_correctly'])}  "
           f"stages ordered: {row['stage_monotonic']}")

    # the supervised question, with no root and no graph
    scan, _scan_df = pc_week_scan(sub, weeks[use], samples[use], out_dir, label)
    row.update(scan)
    _print(f"    best PC vs week: PC{scan['best_pc']} rho={_f(scan['best_pc_rho_cell'])} "
           f"(sample-level {_f(scan['best_pc_rho_sample'])}); week explains "
           f"{scan['best_pc_eta2_week']*100:.0f}% of that PC and "
           f"{scan['week_variance_explained']*100:.1f}% of the unit's total variance")

    if REEMBED_UMAP:
        try:
            import scanpy as sc
            sc.tl.umap(sub, random_state=RANDOM_SEED)
        except Exception as exc:
            _print(f"    UMAP skipped: {exc}")

    if RUN_PAGA:
        try:
            row.update(run_paga(sub, label, out_dir, weeks[use]))
            _print(f"    PAGA: {row.get('n_leiden')} clusters; "
                   f"{_pct(row.get('paga_week_monotonic'))} of weeks connect most "
                   f"strongly to an adjacent week")
        except Exception as exc:
            _print(f"    PAGA failed: {exc}")
            row.update({k: row.get(k, np.nan) for k in PAGA_KEYS})

    # per-unit cell table, so the unit's own embedding can be replotted
    d = os.path.join(out_dir, "units")
    os.makedirs(d, exist_ok=True)
    uc = pd.DataFrame({
        "cell": sub.obs_names, "sample": samples[use], "week": weeks[use],
        "stage": [stage_of(w) for w in weeks[use]],
        "cell_type": obs[TYPE_KEY].astype(str).to_numpy()[use],
        "batch": obs[BATCH_KEY].astype(str).to_numpy()[use] if BATCH_KEY in obs else "",
        "pseudotime": pt})
    if "_leiden" in sub.obs:
        uc["leiden"] = sub.obs["_leiden"].to_numpy()
    for j, k in ((0, "umap_1"), (1, "umap_2")):
        if "X_umap" in sub.obsm:
            uc[k] = np.asarray(sub.obsm["X_umap"])[:, j]
    for j, k in ((0, "pc1"), (1, "pc2"), (2, "pc3")):
        if "X_pca" in sub.obsm and sub.obsm["X_pca"].shape[1] > j:
            uc[k] = np.asarray(sub.obsm["X_pca"])[:, j]
    uc.to_csv(os.path.join(d, f"{label}_cells.csv.gz"), index=False,
              compression="gzip")

    sig = week_signatures(sub, label)
    if not sig.empty:
        n_rep = int(sig["replicated"].sum()) if "replicated" in sig else 0
        _print(f"    signature genes: {len(sig)} candidates, {n_rep} replicated "
               f"across batches")
    del sub
    gc.collect()
    return row, sig, uc


def plot_unit_umaps(units_dir, out_dir):
    """Each unit's own UMAP, coloured by week and by its pseudotime."""
    files = sorted(f for f in os.listdir(units_dir) if f.endswith("_cells.csv.gz"))
    if not files:
        return
    n = len(files)
    fig, axes = plt.subplots(n, 2, figsize=(11, 4.6 * n), squeeze=False)
    for i, f in enumerate(files):
        d = pd.read_csv(os.path.join(units_dir, f))
        label = f[:-len("_cells.csv.gz")]
        if not {"umap_1", "umap_2"}.issubset(d.columns):
            for ax in axes[i]:
                ax.axis("off")
            continue
        d = d.iloc[np.random.default_rng(0).permutation(len(d))]
        wk = sorted(pd.unique(d["week"].dropna()))
        cmap = _week_cmap(len(wk))
        for w, c in zip(wk, cmap):
            m = d["week"] == w
            axes[i][0].scatter(d.loc[m, "umap_1"], d.loc[m, "umap_2"], s=1.2,
                               color=c, linewidths=0, rasterized=True,
                               label=f"w{w:g}")
        axes[i][0].legend(markerscale=8, fontsize=7, frameon=False, ncol=2)
        axes[i][0].set_title(f"{label} — recorded week", fontsize=10)
        h = axes[i][1].scatter(d["umap_1"], d["umap_2"], c=d["pseudotime"],
                               cmap="cividis", s=1.2, linewidths=0, rasterized=True)
        plt.colorbar(h, ax=axes[i][1], shrink=0.8, label="pseudotime")
        axes[i][1].set_title(f"{label} — pseudotime on its own embedding", fontsize=10)
        for ax in axes[i]:
            ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle("Per-unit re-embeddings", fontsize=14, fontweight="bold", y=1.002)
    plt.tight_layout(rect=(0, 0, 1, 0.995))
    fig.savefig(os.path.join(out_dir, "unit_umaps.png"), dpi=FIGURE_DPI,
                bbox_inches="tight")
    plt.close(fig)


def plot_pc_week(summary, out_dir):
    """The supervised answer next to the DPT answer, unit by unit."""
    d = summary.dropna(subset=["best_pc_rho_cell"]).copy()
    if d.empty:
        return
    d["abs_best"] = d["best_pc_rho_cell"].abs()
    d = d.sort_values("abs_best")
    fig, axes = plt.subplots(1, 2, figsize=(14, max(4, 0.42 * len(d) + 2)))
    y = np.arange(len(d))

    axes[0].barh(y - 0.2, d["abs_best"], height=0.38, color="teal",
                 label="best PC vs week (supervised)")
    axes[0].barh(y + 0.2, d["spearman_cell"].abs(), height=0.38, color="darkorange",
                 label="DPT pseudotime vs week")
    axes[0].set_yticks(y); axes[0].set_yticklabels(d["unit"], fontsize=8)
    axes[0].set_xlabel("|Spearman rho| with recorded week, per cell")
    axes[0].legend(fontsize=8, frameon=False)
    axes[0].set_title("Is age in this unit at all, and does DPT find it?", fontsize=11)

    axes[1].barh(y, d["week_variance_explained"] * 100, color="slateblue")
    axes[1].set_yticks(y); axes[1].set_yticklabels([], fontsize=8)
    axes[1].set_xlabel("% of the unit's variance explained by week")
    axes[1].set_title("How much of the unit's variation is age", fontsize=11)
    for ax in axes:
        ax.grid(axis="x", alpha=0.3)
    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "pc_week_scan.png"), dpi=FIGURE_DPI,
                bbox_inches="tight")
    plt.close(fig)


def run(adata, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    t0 = time.time()

    obs = adata.obs
    weeks = pd.to_numeric(obs[WEEK_KEY], errors="coerce").to_numpy()
    types = obs[TYPE_KEY].astype(str).to_numpy()
    samples = obs[SAMPLE_KEY].astype(str).to_numpy()
    root_week = np.nanmin(weeks)

    # ---- can the cross-batch filter do anything at all in this design?
    n_multi = 0
    if BATCH_KEY in obs:
        wb = (pd.crosstab(pd.Series(weeks, name="week"),
                          obs[BATCH_KEY].astype(str).to_numpy()))
        wb.to_csv(os.path.join(out_dir, "week_by_batch_counts.csv"))
        bl = obs[BATCH_KEY].astype(str).str.strip().str.lower()
        n_nobatch = int(bl.isin(MISSING_LABELS).sum())
        drop_cols = [c for c in wb.columns
                     if str(c).strip().lower() in MISSING_LABELS]
        wb = wb.drop(columns=drop_cols)
        per_week = (wb >= MIN_CELLS_PER_WEEK).sum(axis=1)
        n_multi = int((per_week >= CROSS_BATCH_MIN).sum())
        _header("DESIGN CHECK")
        _print(f"  {len(per_week)} weeks; {n_multi} of them were collected in "
               f"{CROSS_BATCH_MIN}+ organoid batches")
        if n_nobatch:
            _print(f"  {n_nobatch:,} cells have no organoid batch recorded; they "
                   f"count towards a week's signature\n"
                   f"  but not towards its cross-batch replication")
        if CROSS_BATCH_REQUIRED and n_multi == 0:
            _print("  no week has replicate batches, so NO gene can pass the "
                   "cross-batch filter.\n"
                   "  week signatures are still written, but every one of them is "
                   "indistinguishable\n"
                   "  from a batch or processing-day effect. Run with "
                   "--no-cross-batch to drop the flag,\n"
                   "  knowing that is what it means.")

    stages = np.array([stage_of(w) for w in weeks])
    _print("\n  stage layout (early <= w%g, mature >= w%g):" % (STAGE_EARLY_MAX,
                                                               STAGE_MATURE_MIN))
    st = (pd.DataFrame({"stage": stages, "week": weeks, "sample": samples})
          .groupby("stage", observed=True)
          .agg(weeks=("week", lambda s: ", ".join(f"w{w:g}" for w in sorted(set(s)))),
               n_samples=("sample", "nunique"), n_cells=("week", "size")))
    st = st.reindex([s for s in STAGE_ORDER if s in st.index])
    for stage, r in st.iterrows():
        _print(f"    {stage:13s} {r['weeks']:34s} {r['n_samples']:>3} samples, "
               f"{r['n_cells']:>7,} cells")
    st.to_csv(os.path.join(out_dir, "stage_layout.csv"))
    if len(st) < 3:
        _print("    ! not all three stages are present, so the early -> "
               "intermediate -> mature reading is incomplete")

    _header("GLOBAL TRAJECTORY")
    if SKIP_GLOBAL:
        _print("  skipped (--skip-global)")
        pt_global = np.full(adata.n_obs, np.nan)
        how = "skipped"
        g = {k: np.nan for k in ORDERING_KEYS + STAGE_KEYS}
    else:
        pt_global, how = run_dpt(adata, "global")
        g = ordering_agreement(pt_global, weeks, samples, root_week)
        g.update(stage_agreement(pt_global, weeks))
    adata.obs["pseudotime_global"] = pt_global
    _print(f"  cell-level  rho = {_f(g['spearman_cell'])}   "
           f"(excluding the root week: {_f(g['spearman_cell_excl_root'])})")
    _print(f"  sample-level rho = {_f(g['spearman_sample'])} over "
           f"{g['n_samples']:.0f} samples; "
           f"{_pct(g['pairs_ordered_correctly'])} of sample pairs ordered correctly")

    # ---- what gets analysed: every cell type, plus the lineage groups
    counts = pd.Series(types).value_counts()
    units = [(t, [t]) for t in counts.index]
    if RUN_GROUPS:
        for gname, members in LINEAGE_GROUPS.items():
            present = [m for m in members if m in set(counts.index)]
            if len(present) >= 2:
                units.append((gname, present))

    _header("PER CELL TYPE AND LINEAGE GROUP")
    pt_type = np.full(adata.n_obs, np.nan)
    summary, sigs = [], []

    for label, members in units:
        if ONLY_TYPES is not None and label not in ONLY_TYPES:
            continue
        m = np.isin(types, members)
        n = int(m.sum())
        n_weeks = int(pd.Series(weeks[m]).dropna().nunique())
        grouped = len(members) > 1
        if n < MIN_CELLS_PER_TYPE or n_weeks < MIN_WEEKS_PER_TYPE:
            _print(f"  {label:26s} skipped ({n:,} cells, {n_weeks} weeks)")
            summary.append({"unit": label, "members": ";".join(members),
                            "n_cells": n, "n_weeks": n_weeks,
                            "status": "too few cells or weeks"})
            continue

        _print(f"  {label:26s} {n:,} cells, {n_weeks} weeks"
               + (f"  [group of {len(members)}]" if grouped else ""))
        try:
            # only single cell types write into the per-cell pseudotime column,
            # so a cell counted in both a type and its group is not overwritten
            row, sig, _ = analyse_unit(
                adata, m, label, members, out_dir, weeks, samples, obs, root_week,
                pt_store=None if grouped else pt_type)
            row["is_group"] = grouped
            summary.append(row)
            if not sig.empty:
                sigs.append(sig)
        except Exception as exc:
            import traceback; traceback.print_exc()
            summary.append({"unit": label, "members": ";".join(members),
                            "n_cells": n, "n_weeks": n_weeks,
                            "status": f"failed: {exc}", "is_group": grouped,
                            **{k: np.nan for k in ORDERING_KEYS}})
        gc.collect()

    adata.obs["pseudotime_type"] = pt_type

    # ---- tables
    _header("WRITING RESULTS")
    summary_df = pd.DataFrame(summary)
    # "cell_type" kept as an alias so older figures and scripts still read it
    if "unit" in summary_df:
        summary_df.insert(1, "cell_type", summary_df["unit"])
    summary_df.to_csv(os.path.join(out_dir, "celltype_ordering_summary.csv"), index=False)

    glob_row = pd.DataFrame([{"cell_type": "ALL CELLS (global)",
                              "n_cells": int(adata.n_obs),
                              "n_weeks": int(pd.Series(weeks).dropna().nunique()),
                              "status": "ok", "root": how, **g}])
    glob_row.to_csv(os.path.join(out_dir, "global_ordering_summary.csv"), index=False)

    sig = pd.concat(sigs, ignore_index=True) if sigs else pd.DataFrame()
    if not sig.empty:
        sig.to_csv(os.path.join(out_dir, "week_signatures.csv"), index=False)

    cells = pd.DataFrame({
        "cell": adata.obs_names, "sample": samples, "cell_type": types,
        "week": weeks, "stage": stages,
        "batch": obs[BATCH_KEY].astype(str).to_numpy()
        if BATCH_KEY in obs else "",
        "pseudotime_global": pt_global, "pseudotime_type": pt_type})
    for k, src in (("umap_1", "X_umap_uncorrected"), ("umap_2", "X_umap_uncorrected")):
        if src in adata.obsm:
            cells[k] = np.asarray(adata.obsm[src])[:, 0 if k.endswith("1") else 1]
    if "X_diffmap" in adata.obsm:
        dm = np.asarray(adata.obsm["X_diffmap"])
        cells["dc1"], cells["dc2"] = dm[:, 1], dm[:, 2]
    cells.to_csv(os.path.join(out_dir, "timecourse_cells.csv.gz"),
                 index=False, compression="gzip")

    unit_members = {label: members for label, members in units}
    expr = (signature_expression(adata, sig, unit_members=unit_members)
            if not sig.empty else pd.DataFrame())
    if not expr.empty:
        expr.to_csv(os.path.join(out_dir, "signature_expression.csv"), index=False)

    comp = (pd.crosstab(cells["cell_type"], cells["week"])
              .rename_axis(index="cell_type", columns="week"))
    comp.to_csv(os.path.join(out_dir, "celltype_by_week_counts.csv"))

    try:
        batch_ordering(cells, out_dir)
    except Exception as exc:
        _print(f"  batch ordering skipped: {exc}")

    # ---- figures
    _print("  figures")
    plot_umaps(cells, out_dir)
    plot_pseudotime_vs_week(cells, summary_df, out_dir)
    plot_pc_week(summary_df, out_dir)
    units_dir = os.path.join(out_dir, "units")
    if os.path.isdir(units_dir):
        plot_unit_umaps(units_dir, out_dir)
    if not expr.empty:
        plot_signature_heatmaps(expr, out_dir, replicated_only=True)
        plot_signature_heatmaps(expr, out_dir, replicated_only=False)

    _print(f"\n  done in {(time.time()-t0)/60:.1f} min -> {out_dir}")
    return summary_df, sig


def batch_ordering(cells, out_dir, col="pseudotime_type", min_cells=MIN_CELLS_PER_WEEK,
                   min_types=5):
    """Separate age from batch by comparing only within a batch, and only within
    a week.

    Week and organoid batch are largely confounded across this design, so a
    week-to-week difference in the pooled data can always be the batch. Two
    comparisons are not confounded:

      within a batch  — the same organoids harvested at different weeks. If
                        pseudotime rises with week here, it is age.
      within a week   — different batches at the same age. If they agree, the
                        trajectory is measuring biology and not provenance.
    """
    d = cells[cells[col].notna()] if col in cells else pd.DataFrame()
    if d.empty or "batch" not in d:
        return pd.DataFrame(), pd.DataFrame()

    n = d.groupby(["sample", "cell_type"], observed=True).size().rename("n").reset_index()
    per = (d.groupby(["sample", "week", "batch", "cell_type"], observed=True)[col]
             .median().reset_index().merge(n, on=["sample", "cell_type"]))
    per = per[per["n"] >= min_cells]
    # average over cell types so a sample's composition does not drive its score
    smp = (per.groupby(["sample", "week", "batch"], observed=True)
              .agg(mean_pt=(col, "mean"), n_types=("cell_type", "nunique"))
              .reset_index())
    smp = smp[smp["n_types"] >= min_types]
    smp.to_csv(os.path.join(out_dir, "sample_pseudotime.csv"), index=False)

    rows = []
    for b, g in smp.groupby("batch", observed=True):
        if g["week"].nunique() < 2:
            continue
        r, p = _spearman(g["mean_pt"].to_numpy(), g["week"].to_numpy(), min_n=3)
        med = g.groupby("week", observed=True)["mean_pt"].median()
        rows.append({"batch": b, "n_samples": len(g), "n_weeks": g["week"].nunique(),
                     "spearman": r, "p": p,
                     "monotonic": bool(all(x < y for x, y in
                                           zip(med.values, med.values[1:]))),
                     "medians": "  ".join(f"w{w:g}={v:.2f}" for w, v in med.items())})
    within = pd.DataFrame(rows)
    if not within.empty:
        within.to_csv(os.path.join(out_dir, "within_batch_ordering.csv"), index=False)

    rows = []
    for w, g in smp.groupby("week", observed=True):
        if g["batch"].nunique() < 2:
            continue
        med = g.groupby("batch", observed=True)["mean_pt"].agg(["median", "size"])
        rows.append({"week": w, "n_batches": len(med),
                     "spread": float(med["median"].max() - med["median"].min()),
                     "batches": "   ".join(f"{b}={r['median']:.2f} (n={int(r['size'])})"
                                           for b, r in med.iterrows())})
    between = pd.DataFrame(rows)
    if not between.empty:
        between.to_csv(os.path.join(out_dir, "between_batch_same_week.csv"), index=False)

    _header("AGE OR BATCH?")
    if not within.empty:
        _print("  within one batch, across weeks — this is the age test:")
        for _, r in within.iterrows():
            _print(f"    {r['batch']:22s} rho={_f(r['spearman'])} "
                   f"({r['n_samples']:>2} samples)  {r['medians']}")
    if not between.empty:
        _print("\n  within one week, across batches — this is the replication test:")
        for _, r in between.iterrows():
            _print(f"    w{r['week']:<5g} spread={r['spread']:.2f}   {r['batches']}")
    return within, between


def figures_only(out_dir):
    """Redraw the three figures from the CSVs already in out_dir."""
    _header(f"REDRAWING FIGURES — {out_dir}")
    cells = pd.read_csv(os.path.join(out_dir, "timecourse_cells.csv.gz"))
    summary = pd.read_csv(os.path.join(out_dir, "celltype_ordering_summary.csv"))
    plot_umaps(cells, out_dir)
    plot_pseudotime_vs_week(cells, summary, out_dir)
    try:
        batch_ordering(cells, out_dir)
    except Exception as exc:
        _print(f"  batch ordering skipped: {exc}")
    ep = os.path.join(out_dir, "signature_expression.csv")
    if os.path.exists(ep):
        expr = pd.read_csv(ep)
        plot_signature_heatmaps(expr, out_dir, replicated_only=True)
        plot_signature_heatmaps(expr, out_dir, replicated_only=False)
    _print(f"  done -> {out_dir}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--output-root", default=C.OUTPUT_ROOT)
    p.add_argument("--depth", default="raw")
    p.add_argument("--input", default=None, help="joint_processed.h5ad to use")
    p.add_argument("--out", default=None)
    p.add_argument("--root", default="youngest_week",
                   choices=["youngest_week", "progenitor"])
    p.add_argument("--no-cross-batch", action="store_true",
                   help="skip the cross-batch replication filter")
    p.add_argument("--max-cells-per-type", type=int, default=None,
                   help="cells used for one cell type's trajectory (0 = all)")
    p.add_argument("--types", nargs="*", default=None,
                   help="run only these cell types")
    p.add_argument("--figures-only", action="store_true",
                   help="redraw the figures from the CSVs already written")
    p.add_argument("--samples", nargs="*", default=None,
                   help="restrict to these samples (BD14 and BD_14 both work)")
    p.add_argument("--exclude-samples", nargs="*", default=None,
                   metavar="SAMPLE",
                   help="drop these samples after loading, e.g. to ask whether "
                        "they are carrying the result")
    p.add_argument("--exclude-file", default=None,
                   help="file of sample ids to drop, one per line")
    p.add_argument("--exclude-discarded", action="store_true",
                   help="drop the samples the sheet marks grey (low quality): "
                        + ", ".join(DISCARDED_SAMPLES))
    p.add_argument("--sample-file", default=None,
                   help="file with one sample id per line")
    p.add_argument("--no-reembed", action="store_true",
                   help="use the joint PCA instead of re-embedding each unit")
    p.add_argument("--no-groups", action="store_true",
                   help="skip the lineage groups, analyse single cell types only")
    p.add_argument("--no-paga", action="store_true")
    p.add_argument("--harmony", action="store_true",
                   help="correct each unit's PCA with Harmony before the graph")
    p.add_argument("--harmony-key", default=None,
                   help="what Harmony removes (default: the organoid batch)")
    p.add_argument("--skip-global", action="store_true",
                   help="skip the all-cells trajectory, which mostly measures "
                        "differentiation rather than age")
    p.add_argument("--set-week", nargs="*", default=None, metavar="SAMPLE=WEEK",
                   help="correct a sample's week without rebuilding the joint, "
                        "e.g. --set-week BD_132=38")
    p.add_argument("--set-obs", nargs="+", default=None,
                   metavar=("COLUMN", "SAMPLE=VALUE"),
                   help="correct any obs column, e.g. "
                        "--set-obs organoid_batch BD_46_ribodpl=LU-30")
    args = p.parse_args(argv)

    global ROOT_MODE, CROSS_BATCH_REQUIRED, MAX_CELLS_PER_TYPE, ONLY_TYPES
    global ONLY_SAMPLES, REEMBED, RUN_GROUPS, RUN_PAGA, WEEK_OVERRIDES, OBS_OVERRIDES
    global EXCLUDE_SAMPLES
    global REEMBED_HARMONY, HARMONY_KEY
    ROOT_MODE = args.root
    if args.max_cells_per_type is not None:
        MAX_CELLS_PER_TYPE = args.max_cells_per_type
    ONLY_TYPES = set(args.types) if args.types else None
    if args.no_cross_batch:
        CROSS_BATCH_REQUIRED = False
    REEMBED = not args.no_reembed
    REEMBED_HARMONY = args.harmony
    if args.harmony_key:
        HARMONY_KEY = args.harmony_key
    RUN_GROUPS = not args.no_groups
    RUN_PAGA = not args.no_paga
    global SKIP_GLOBAL
    SKIP_GLOBAL = args.skip_global
    for item in (args.set_week or []):
        k, _, v = item.partition("=")
        WEEK_OVERRIDES[k.strip()] = float(v)
    if args.set_obs:
        col, *pairs = args.set_obs
        for item in pairs:
            k, _, v = item.partition("=")
            OBS_OVERRIDES.setdefault(col, {})[k.strip()] = v
    ONLY_SAMPLES = list(args.samples) if args.samples else None
    if args.sample_file:
        with open(args.sample_file) as fh:
            ONLY_SAMPLES = [ln.strip() for ln in fh if ln.strip()
                            and not ln.startswith("#")]
    if args.exclude_samples:
        EXCLUDE_SAMPLES = list(EXCLUDE_SAMPLES) + list(args.exclude_samples)
    if args.exclude_file:
        with open(args.exclude_file) as fh:
            EXCLUDE_SAMPLES = list(EXCLUDE_SAMPLES) + [
                ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")]
    if args.exclude_discarded:
        EXCLUDE_SAMPLES = list(EXCLUDE_SAMPLES) + DISCARDED_SAMPLES

    tag = "raw" if args.depth == "raw" else f"ds{int(args.depth)}"
    joint = args.input or os.path.join(args.output_root, tag, "comparison",
                                       "joint", "joint_processed.h5ad")
    out_dir = args.out or os.path.join(args.output_root, tag, "comparison",
                                       "timecourse" + ("_harmony" if REEMBED_HARMONY else ""))

    if args.figures_only:
        figures_only(out_dir)
        return 0

    _header(f"TIMECOURSE — {tag}   root: {ROOT_MODE}"
            + (f"   Harmony on {HARMONY_KEY}" if REEMBED_HARMONY else "   uncorrected"))
    if not os.path.exists(joint):
        raise SystemExit(f"{joint} not found — run the joint analysis first")
    adata = load_joint(joint)
    if not adata.obs[SAMPLE_KEY].isin(C.RELEASE_SAMPLES).all():
        adata = filter_samples(adata, sorted(C.RELEASE_SAMPLES))
    if ONLY_SAMPLES:
        _print(f"  restricting to {len(ONLY_SAMPLES)} requested samples")
        adata = filter_samples(adata, ONLY_SAMPLES)
    if EXCLUDE_SAMPLES:
        adata = drop_samples(adata, EXCLUDE_SAMPLES)
    run(adata, out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
