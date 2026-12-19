"""
Joint all-sample analysis: what is the main axis of variability?

Three complementary views:
  1. per-cell  — concatenate a capped number of cells per sample, PCA + UMAP,
                 colour by every informative factor, and test each PC against
                 each factor (eta^2 for categorical, R^2 for numeric).
  2. pseudobulk— one mean expression profile per sample, PCA over 96 points,
                 then per-factor variance explained. Collinearity between
                 factors is reported so a confounded pair is visible.
  3. mixing    — kBET-style neighbourhood purity per factor on the joint graph,
                 uncorrected vs Harmony-corrected.
"""
import os
import gc
import itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from . import config as C
from .io_utils import write_h5ad


def _free():
    """Collect garbage and, where possible, return freed pages to the OS."""
    gc.collect()
    try:
        import ctypes
        ctypes.CDLL("libc.so.6").malloc_trim(0)
    except Exception:
        pass


def _mem():
    """Peak resident set size in GB (0 where unavailable).

    ru_maxrss is kilobytes on Linux and bytes on macOS — decided by platform,
    not by magnitude, since a magnitude test misreads any process under 1 GB.
    """
    try:
        import resource
        import sys as _sys
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return rss / 1e9 if _sys.platform == "darwin" else rss / 1e6
    except Exception:
        return 0.0


# ------------------------------------------------------------------ assembly

def build_joint(adatas, factor_table, cells_per_sample=None, seed=None):
    """Concatenate per-sample AnnDatas, capped, with factors attached to .obs.

    `adatas` is consumed: each entry is dropped as soon as it has been folded
    in, and the intermediate parts list is released before returning, so the
    peak is one copy of the data rather than two.
    """
    import anndata as ad

    cells_per_sample = cells_per_sample or C.JOINT_CELLS_PER_SAMPLE
    seed = C.JOINT_SUBSAMPLE_SEED if seed is None else seed
    rng = np.random.default_rng(seed)

    names = sorted(k for k, v in adatas.items() if v is not None and v.n_obs)
    if not names:
        raise ValueError("no samples available for the joint analysis")

    # honour a hard total-cell cap by shrinking the per-sample quota
    cap = getattr(C, "JOINT_MAX_TOTAL_CELLS", None)
    if cap:
        quota = max(50, int(cap // len(names)))
        if quota < cells_per_sample:
            print(f"  total-cell cap {cap:,}: per-sample quota "
                  f"{cells_per_sample} -> {quota}")
            cells_per_sample = quota

    parts = []
    for sample in names:
        sub = adatas.pop(sample)                 # hand over ownership
        if sub.n_obs > cells_per_sample:
            idx = np.sort(rng.choice(sub.n_obs, cells_per_sample, replace=False))
            sub = sub[idx].copy()
        sub.obs = sub.obs[[c for c in ("n_genes", "total_counts", "pct_mt",
                                       "pct_ribo") if c in sub.obs.columns]].copy()
        sub.obs["sample"] = sample
        sub.obs_names = [f"{sample}:{bc}" for bc in sub.obs_names]
        parts.append(sub)

    # outer join: per-sample gene filtering leaves slightly different gene sets,
    # and a gene absent from one sample is genuinely zero there.
    joint = ad.concat(parts, join="outer", label=None, index_unique=None, fill_value=0)
    parts.clear()
    _free()
    joint.obs_names_make_unique()

    # A per-sample factor must never overwrite a per-cell column of the same
    # name: `pct_mt` exists in both (per cell, and as the sample median added by
    # attach_derived), and the sample value silently replaced the cell value.
    for col in factor_table.columns:
        target = f"sample_{col}" if col in joint.obs.columns else col
        joint.obs[target] = factor_table[col].reindex(joint.obs["sample"]).values
    print(f"  joint object: {joint.n_obs:,} cells x {joint.n_vars:,} genes "
          f"({_mem():.1f} GB resident)")
    return joint


def embed_joint(joint, run_harmony=None, n_hvg=None):
    """Normalise, HVG, PCA, UMAP, leiden — and Harmony on the same PCs.

    Written to keep one copy of the data alive at a time: the counts layer is
    never duplicated (pseudobulk is computed from the counts before this runs),
    `.raw` is not stored unless config asks for it, and the matrix is forced to
    float32 before it is densified by scaling.
    """
    import scanpy as sc

    run_harmony = C.RUN_HARMONY if run_harmony is None else run_harmony
    n_hvg = n_hvg or C.JOINT_N_HVG
    dtype = np.dtype(getattr(C, "JOINT_DTYPE", "float32"))

    if joint.X.dtype != dtype:
        joint.X = joint.X.astype(dtype)
    sc.pp.normalize_total(joint, target_sum=C.NORM_TARGET_SUM)
    sc.pp.log1p(joint)
    sc.pp.highly_variable_genes(joint, n_top_genes=min(n_hvg, joint.n_vars - 1),
                                flavor="seurat", batch_key=None)
    if getattr(C, "JOINT_KEEP_RAW", False):
        joint.raw = joint.copy()

    # Score cell types here, on the full gene space and on all samples at once,
    # so the labels are directly comparable between samples (the per-sample
    # scores are computed independently and are not).
    score_cell_types_joint(joint)
    # Keep the scoring markers' expression aside before the HVG subset throws
    # most of them away — a marker that is not variable across the whole panel
    # is still the marker that called the type.
    stash_marker_expression(joint)

    hvg = joint.var.highly_variable.to_numpy()
    joint = joint[:, hvg].copy()
    _free()
    print(f"    HVG subset: {joint.n_obs:,} x {joint.n_vars:,}  ({_mem():.1f} GB)")

    # keep the sparse log-normalised values aside; scaling overwrites X in place
    lognorm = joint.X.copy() if getattr(C, "JOINT_STORE_LOGNORM", True) else None

    sc.pp.scale(joint, max_value=C.SCALE_MAX_VALUE)   # densifies, hence float32
    if joint.X.dtype != dtype:
        joint.X = joint.X.astype(dtype)
    _free()
    print(f"    scaled (dense): {_mem():.1f} GB")

    n_comps = int(min(C.JOINT_N_PCS, joint.n_obs - 1, joint.n_vars - 1))
    sc.tl.pca(joint, svd_solver=getattr(C, "JOINT_PCA_SOLVER", "randomized"),
              n_comps=n_comps)
    _free()
    print(f"    PCA done: {_mem():.1f} GB")

    # Neighbours, UMAP and leiden all read X_pca, so the dense scaled block is
    # dead weight from here on. Drop it — that is the single biggest allocation
    # in the joint step, and it also keeps the saved h5ad sparse.
    if getattr(C, "JOINT_FREE_DENSE_AFTER_PCA", True):
        from scipy.sparse import csr_matrix
        joint.X = lognorm if lognorm is not None else csr_matrix(joint.shape,
                                                                 dtype=dtype)
        del lognorm
        joint.uns["X_is"] = ("log1p-normalised counts (HVG subset); the scaled "
                             "matrix used for PCA was discarded after PCA")
        _free()
        print(f"    dense block released: {_mem():.1f} GB")
    elif lognorm is not None:
        joint.layers["lognorm"] = lognorm

    n_pcs = int(min(C.JOINT_N_PCS_NEIGHBORS, n_comps))
    sc.pp.neighbors(joint, n_neighbors=C.JOINT_N_NEIGHBORS, n_pcs=n_pcs,
                    key_added="uncorrected")
    _free()
    sc.tl.umap(joint, neighbors_key="uncorrected")
    joint.obsm["X_umap_uncorrected"] = joint.obsm["X_umap"].astype(np.float32)
    _free()
    print(f"    UMAP (uncorrected): {_mem():.1f} GB")
    sc.tl.leiden(joint, resolution=C.JOINT_LEIDEN_RES, key_added="leiden_uncorrected",
                 neighbors_key="uncorrected", flavor="igraph", n_iterations=2,
                 directed=False)

    if run_harmony:
        try:
            # harmonypy is called directly: the scanpy wrapper's orientation of
            # Z_corr differs between versions and silently stores a transposed
            # array. Orientation is asserted here instead.
            import harmonypy

            ho = harmonypy.run_harmony(joint.obsm["X_pca"], joint.obs,
                                       [C.HARMONY_BATCH_KEY],
                                       max_iter_harmony=C.HARMONY_MAX_ITER)
            Z = np.asarray(ho.Z_corr)
            if Z.shape[0] != joint.n_obs:
                Z = Z.T
            if Z.shape[0] != joint.n_obs:
                raise ValueError(f"unexpected Harmony output shape {Z.shape} "
                                 f"for {joint.n_obs} cells")
            joint.obsm["X_pca_harmony"] = np.ascontiguousarray(Z)
            sc.pp.neighbors(joint, n_neighbors=C.JOINT_N_NEIGHBORS, n_pcs=n_pcs,
                            use_rep="X_pca_harmony", key_added="harmony")
            sc.tl.umap(joint, neighbors_key="harmony")
            joint.obsm["X_umap_harmony"] = joint.obsm["X_umap"].astype(np.float32)
            _free()
            print(f"    UMAP (harmony): {_mem():.1f} GB")
            sc.tl.leiden(joint, resolution=C.JOINT_LEIDEN_RES,
                         key_added="leiden_harmony", neighbors_key="harmony",
                         flavor="igraph", n_iterations=2, directed=False)
        except Exception as exc:
            print(f"  ! Harmony failed, continuing uncorrected only ({exc})")

    joint.obsm["X_umap"] = joint.obsm["X_umap_uncorrected"]
    return joint


def score_cell_types_joint(joint):
    """Assign a retinal cell type per cell, scored across all samples together."""
    import scanpy as sc

    available = set(joint.var_names)
    scored = []
    for cell_type, markers in C.RETINAL_MARKERS.items():
        present = [g for g in markers if g in available]
        if len(present) < C.MIN_MARKERS_FOR_SCORE:
            continue
        try:
            sc.tl.score_genes(joint, present, score_name=f"score_{cell_type}",
                              use_raw=False)
            scored.append(cell_type)
        except Exception:
            pass

    cols = [f"score_{c}" for c in scored]
    if not cols:
        print("    ! no cell type could be scored on the joint object")
        return joint

    scores = joint.obs[cols]
    joint.obs["predicted_cell_type"] = (scores.idxmax(axis=1)
                                        .str.replace("score_", "", regex=False))
    joint.obs["max_score"] = scores.max(axis=1).astype(np.float32)
    joint.obs.loc[joint.obs["max_score"] < C.UNKNOWN_SCORE_CUTOFF,
                  "predicted_cell_type"] = "Unknown"
    joint.obs.drop(columns=cols, inplace=True)          # keep only the call
    n = joint.obs["predicted_cell_type"].nunique()
    print(f"    cell types scored on the joint object: {n} labels from "
          f"{len(scored)} panels")
    joint.uns["scored_panels"] = scored
    return joint


def marker_panels(available=None):
    """The scoring panels, in config order, restricted to genes that exist.

    A gene shared by two panels (PAX6, OTX2, VSX2) stays in both: the heatmap
    is meant to read as the marker table, and the table lists it twice.
    """
    panels, order, seen = {}, [], set()
    for cell_type, markers in C.RETINAL_MARKERS.items():
        present = [g for g in markers if available is None or g in available]
        if not present:
            continue
        panels[cell_type] = present
        for g in present:
            if g not in seen:
                seen.add(g)
                order.append(g)
    extra = [g for g in C.KEY_MARKERS
             if g not in seen and (available is None or g in available)]
    order.extend(extra)
    if extra:
        panels["Other key markers"] = extra
    return panels, order


def stash_marker_expression(joint):
    """Put log-normalised expression of every scoring marker into .obsm.

    Called while the full gene space is still present. `joint[:, hvg].copy()`
    carries .obsm through unchanged, so the matrix survives into the saved
    object and can be exported after embedding.
    """
    from scipy.sparse import issparse

    panels, order = marker_panels(set(joint.var_names))
    if not order:
        print("    ! none of the scoring markers are present; marker export skipped")
        return joint
    sub = joint[:, order].X
    sub = sub.toarray() if issparse(sub) else np.asarray(sub)
    joint.obsm["marker_expr"] = np.asarray(sub, dtype=np.float32)
    joint.uns["marker_genes"] = list(order)
    joint.uns["marker_panels"] = {k: list(v) for k, v in panels.items()}
    print(f"    marker expression stashed: {len(order)} genes x {joint.n_obs:,} cells")
    return joint


def export_marker_expression(joint, out_dir):
    """Write the stashed marker matrix next to the embedding table.

    float16 is plenty for log1p-normalised values that the page later bins to
    16 levels, and it halves a file that is read whole by make_artifact.
    """
    if "marker_expr" not in joint.obsm:
        return None
    path = os.path.join(out_dir, "marker_expression.npz")
    np.savez_compressed(
        path,
        expr=np.asarray(joint.obsm["marker_expr"], dtype=np.float16),
        genes=np.array(joint.uns["marker_genes"], dtype="U"),
        cells=np.array(list(joint.obs_names), dtype="U"),
        panel_names=np.array(list(joint.uns["marker_panels"]), dtype="U"),
        panel_genes=np.array([";".join(v) for v in
                              joint.uns["marker_panels"].values()], dtype="U"))
    print(f"  marker expression: {path}  "
          f"({joint.obsm['marker_expr'].shape[1]} genes, "
          f"{os.path.getsize(path)/1e6:.1f} MB)")
    return path


# ---------------------------------------------------------- factor statistics

def _numeric_array(x):
    """Positional float array — never index-aligned, so a PC vector and an .obs
    column with different indices can be compared safely."""
    return pd.to_numeric(pd.Series(np.asarray(x).ravel()), errors="coerce").to_numpy(float)


def _string_array(x):
    return pd.Series(np.asarray(x).ravel()).astype(str).to_numpy()


def eta_squared(values, groups):
    """Fraction of variance in `values` explained by categorical `groups`."""
    v = _numeric_array(values)
    g = _string_array(groups)
    if len(v) != len(g):
        return np.nan
    ok = ~np.isnan(v) & ~np.isin(g, ["unknown", "nan", "None", ""])
    v, g = v[ok], g[ok]
    if v.size < 3 or len(np.unique(g)) < 2:
        return np.nan
    grand = v.mean()
    ss_total = float(((v - grand) ** 2).sum())
    if ss_total == 0:
        return np.nan
    ss_between = 0.0
    for level in np.unique(g):
        sub = v[g == level]
        ss_between += len(sub) * (sub.mean() - grand) ** 2
    return float(ss_between / ss_total)


def r_squared(values, covariate):
    v = _numeric_array(values)
    x = _numeric_array(covariate)
    if len(v) != len(x):
        return np.nan
    ok = ~np.isnan(v) & ~np.isnan(x)
    if ok.sum() < 3 or len(np.unique(x[ok])) < 2 or np.std(v[ok]) == 0:
        return np.nan
    return float(np.corrcoef(v[ok], x[ok])[0, 1] ** 2)


def pc_factor_association(pcs, obs, factors, variance_ratio=None, n_pcs=None):
    """Variance in each PC explained by each factor (long form)."""
    n_pcs = n_pcs or C.VARIANCE_N_PCS
    n_pcs = int(min(n_pcs, pcs.shape[1]))
    rows = []
    for i in range(n_pcs):
        pc = pcs[:, i]
        for fname, kind in factors.items():
            if fname not in obs:
                continue
            score = (r_squared(pc, obs[fname]) if kind == "numeric"
                     else eta_squared(pc, obs[fname]))
            rows.append({
                "pc": f"PC{i+1}",
                "pc_index": i + 1,
                "factor": fname,
                "kind": kind,
                "variance_explained": score,
                "pc_variance_ratio": (float(variance_ratio[i])
                                      if variance_ratio is not None else np.nan),
            })
    df = pd.DataFrame(rows)
    if not df.empty and df["pc_variance_ratio"].notna().any():
        df["weighted"] = df["variance_explained"] * df["pc_variance_ratio"]
    return df


def rank_factors(assoc_df, top_pcs=None):
    """Total weighted variance each factor explains across the leading PCs."""
    if assoc_df.empty:
        return pd.DataFrame()
    df = assoc_df.copy()
    if top_pcs:
        df = df[df["pc_index"] <= top_pcs]
    if "weighted" not in df.columns:
        df["weighted"] = np.nan
    out = (df.groupby(["factor", "kind"], as_index=False)
             .agg(total_weighted_variance=("weighted", "sum"),
                  max_variance_explained=("variance_explained", "max"),
                  best_pc=("variance_explained",
                           lambda s: df.loc[s.idxmax(), "pc"] if s.notna().any() else None)))
    # express the weighted total as a share of the variance the used PCs capture,
    # so the number reads as "fraction of captured variance attributable to X"
    captured = (df.drop_duplicates("pc_index")["pc_variance_ratio"].sum()
                if "pc_variance_ratio" in df.columns else np.nan)
    out["share_of_captured_variance"] = (out["total_weighted_variance"] / captured
                                         if captured and captured > 0 else np.nan)
    return out.sort_values("total_weighted_variance", ascending=False).reset_index(drop=True)


def factor_collinearity(factor_table, factors):
    """Pairwise association between factors (Cramer's V / eta^2 / |r|)."""
    names = [f for f in factors if f in factor_table.columns]
    rows = []
    for a, b in itertools.combinations(names, 2):
        ka, kb = factors[a], factors[b]
        va, vb = factor_table[a], factor_table[b]
        if ka == "numeric" and kb == "numeric":
            stat, how = np.sqrt(r_squared(va, vb)), "abs_pearson_r"
        elif ka == "numeric":
            stat, how = eta_squared(va, vb), "eta2_num_by_cat"
        elif kb == "numeric":
            stat, how = eta_squared(vb, va), "eta2_num_by_cat"
        else:
            stat, how = _cramers_v(va, vb), "cramers_v"
        rows.append({"factor_a": a, "factor_b": b, "statistic": stat, "measure": how})
    return (pd.DataFrame(rows).dropna(subset=["statistic"])
            .sort_values("statistic", ascending=False).reset_index(drop=True))


def _cramers_v(a, b):
    from scipy.stats import chi2_contingency
    ct = pd.crosstab(pd.Series(a).astype(str), pd.Series(b).astype(str))
    if ct.shape[0] < 2 or ct.shape[1] < 2:
        return np.nan
    try:
        chi2 = chi2_contingency(ct.values, correction=False)[0]
    except Exception:
        return np.nan
    n = ct.values.sum()
    return float(np.sqrt((chi2 / n) / (min(ct.shape) - 1))) if n else np.nan


# ------------------------------------------------------------------ pseudobulk

def export_embedding(joint, factors, out_dir, n_pcs=None):
    """One tidy row per cell: both UMAPs, the leading PCs, leiden and factors.

    This is what downstream artifacts read — a few tens of MB rather than the
    multi-GB h5ad, and it carries the coordinates that already live in
    joint.obsm so the two can never disagree.
    """
    n_pcs = n_pcs or getattr(C, "JOINT_EXPORT_N_PCS", 10)
    df = pd.DataFrame(index=joint.obs_names)
    df.index.name = "cell"

    for basis, prefix in (("X_umap_uncorrected", "umap"),
                          ("X_umap_harmony", "umap_harmony")):
        if basis in joint.obsm:
            xy = np.asarray(joint.obsm[basis])
            df[f"{prefix}_1"] = xy[:, 0].astype(np.float32)
            df[f"{prefix}_2"] = xy[:, 1].astype(np.float32)

    for key, prefix in (("X_pca", "PC"), ("X_pca_harmony", "PCh")):
        if key in joint.obsm:
            pcs = np.asarray(joint.obsm[key])
            for i in range(min(n_pcs, pcs.shape[1])):
                df[f"{prefix}{i+1}"] = pcs[:, i].astype(np.float32)

    carry = (["sample", "predicted_cell_type", "max_score",
              "leiden_uncorrected", "leiden_harmony",
              "n_genes", "total_counts", "pct_mt", "pct_ribo"]
             + [f for f in factors if f in joint.obs.columns])
    for col in dict.fromkeys(carry):
        if col in joint.obs.columns:
            df[col] = joint.obs[col].values

    path = os.path.join(out_dir, "joint_embedding.csv.gz")
    df.to_csv(path, compression="gzip")
    print(f"  embedding table: {path}  ({len(df):,} cells x {df.shape[1]} cols)")
    return df


def export_pseudobulk_table(scores, var_ratio, factor_table, joint, out_dir):
    """One tidy row per sample: pseudobulk PCs, factors, QC and composition.

    The sample-level twin of `joint_embedding.csv.gz`, and the input the
    pseudobulk view of any downstream artifact reads.
    """
    df = scores.copy()
    df.index.name = "sample"
    ft = factor_table.reindex(df.index)
    for col in ft.columns:
        df[col] = ft[col].values

    if joint is not None and "sample" in joint.obs:
        g = joint.obs.groupby("sample", observed=True)
        df["n_cells_in_joint"] = g.size().reindex(df.index).values
        for col in ("n_genes", "total_counts", "pct_mt", "pct_ribo"):
            if col in joint.obs:
                df[f"median_{col}"] = (g[col].median().reindex(df.index)
                                       .astype(float).values)
        if "predicted_cell_type" in joint.obs:
            top = g["predicted_cell_type"].agg(
                lambda s: s.value_counts().idxmax() if len(s) else "")
            df["dominant_cell_type"] = top.reindex(df.index).values

    path = os.path.join(out_dir, "pseudobulk_table.csv")
    df.to_csv(path)
    vr = pd.Series(var_ratio, index=[f"PC{i+1}" for i in range(len(var_ratio))],
                   name="variance_ratio")
    vr.to_csv(os.path.join(out_dir, "pseudobulk_variance_ratio.csv"))
    print(f"  pseudobulk table: {path}  ({len(df)} samples x {df.shape[1]} cols)")
    return df


def pseudobulk_from_counts(X, samples, var_names):
    """log1p-CPM profile per sample, summed from raw counts.

    Called before normalisation so no extra copy of the matrix is needed, and
    so the profile is a true library-size-normalised bulk rather than a mean of
    per-cell normalised values.
    """
    samples = np.asarray(samples).astype(str)
    order = sorted(set(samples))
    mat = np.zeros((len(order), X.shape[1]), dtype=np.float64)
    for i, s in enumerate(order):
        rows = np.flatnonzero(samples == s)
        total = np.asarray(X[rows].sum(axis=0)).ravel()
        depth = total.sum()
        mat[i] = np.log1p(total / depth * 1e6) if depth > 0 else 0.0
    return pd.DataFrame(mat, index=order, columns=np.asarray(var_names))


def pseudobulk_pca(pb_df, n_comps=None):
    from sklearn.decomposition import PCA

    n_comps = int(min(n_comps or C.VARIANCE_N_PCS, pb_df.shape[0] - 1, pb_df.shape[1]))
    X = pb_df.values
    X = X[:, X.std(axis=0) > 0]
    X = (X - X.mean(0)) / X.std(0)
    model = PCA(n_components=n_comps, svd_solver="full")
    scores = model.fit_transform(X)
    return (pd.DataFrame(scores, index=pb_df.index,
                         columns=[f"PC{i+1}" for i in range(n_comps)]),
            model.explained_variance_ratio_)


# --------------------------------------------------------------------- mixing

def neighbourhood_purity(joint, factor, neighbors_key):
    """Mean share of a cell's neighbours carrying the same factor level."""
    key = joint.uns[neighbors_key]["connectivities_key"]
    graph = joint.obsp[key]
    labels = pd.Series(joint.obs[factor].astype(str).values)
    codes = pd.Categorical(labels).codes
    if codes.max() < 1:
        return np.nan
    graph = graph.tocsr()
    same, total = 0, 0
    for i in range(graph.shape[0]):
        nb = graph.indices[graph.indptr[i]:graph.indptr[i + 1]]
        if len(nb) == 0:
            continue
        same += int((codes[nb] == codes[i]).sum())
        total += len(nb)
    return float(same / total) if total else np.nan


def mixing_table(joint, factors):
    rows = []
    for key, label in (("uncorrected", "uncorrected"), ("harmony", "harmony")):
        if key not in joint.uns:
            continue
        for fname, kind in factors.items():
            if kind != "categorical" or fname not in joint.obs:
                continue
            rows.append({"embedding": label, "factor": fname,
                         "neighbour_purity": neighbourhood_purity(joint, fname, key)})
    df = pd.DataFrame(rows)
    if not df.empty:
        df["interpretation"] = np.where(
            df["neighbour_purity"] > 0.8, "strong separation by this factor",
            np.where(df["neighbour_purity"] > 0.5, "partial separation", "well mixed"))
    return df


# --------------------------------------------------------------------- figures

def plot_embedding_grid(joint, factors, out_dir, basis="X_umap_uncorrected",
                        tag="umap_uncorrected", headline_only=False):
    """One panel per factor over the chosen embedding."""
    from .comparison import factor_colors

    names = [f for f in (C.HEADLINE_FACTORS if headline_only else list(factors))
             if f in joint.obs.columns]
    if not names:
        return
    coords = joint.obsm[basis]
    ncols = 3
    nrows = int(np.ceil(len(names) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(6.2 * ncols, 5.4 * nrows))
    axes = np.atleast_1d(axes).ravel()
    order = np.random.default_rng(0).permutation(coords.shape[0])   # avoid overplot bias

    for ax, fname in zip(axes, names):
        colors, handles = factor_colors(joint.obs[fname].values, factors.get(fname, "categorical"))
        colors = np.asarray(colors, dtype=object)[order]
        ax.scatter(coords[order, 0], coords[order, 1], c=list(colors), s=1.5,
                   linewidths=0, alpha=0.7, rasterized=True)
        ax.set_title(fname, fontsize=11)
        ax.set_xticks([]); ax.set_yticks([])
        ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
        if handles and len(handles) <= 20:
            ax.legend(handles=handles, fontsize=5, loc="center left",
                      bbox_to_anchor=(1.0, 0.5), frameon=False, markerscale=1.4)
    for j in range(len(names), len(axes)):
        axes[j].axis("off")

    fig.suptitle(f"{tag.replace('_', ' ')} coloured by factor of variability",
                 fontsize=15, fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"{tag}_by_factor.{C.FIGURE_FORMAT}"),
                dpi=C.FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def plot_pca_grid(joint, factors, out_dir, tag="pca", pcs=(0, 1)):
    from .comparison import factor_colors

    names = [f for f in factors if f in joint.obs.columns]
    coords = joint.obsm["X_pca"]
    vr = joint.uns.get("pca", {}).get("variance_ratio")
    lab = (lambda i: f"PC{i+1}" + (f" ({vr[i]*100:.1f}%)" if vr is not None else ""))

    ncols = 3
    nrows = int(np.ceil(len(names) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(6.2 * ncols, 5.4 * nrows))
    axes = np.atleast_1d(axes).ravel()
    order = np.random.default_rng(0).permutation(coords.shape[0])

    for ax, fname in zip(axes, names):
        colors, handles = factor_colors(joint.obs[fname].values, factors.get(fname, "categorical"))
        colors = np.asarray(colors, dtype=object)[order]
        ax.scatter(coords[order, pcs[0]], coords[order, pcs[1]], c=list(colors),
                   s=1.5, linewidths=0, alpha=0.7, rasterized=True)
        ax.set_xlabel(lab(pcs[0]), fontsize=8); ax.set_ylabel(lab(pcs[1]), fontsize=8)
        ax.set_title(fname, fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        if handles and len(handles) <= 20:
            ax.legend(handles=handles, fontsize=5, loc="center left",
                      bbox_to_anchor=(1.0, 0.5), frameon=False, markerscale=1.4)
    for j in range(len(names), len(axes)):
        axes[j].axis("off")

    fig.suptitle("Joint PCA coloured by factor of variability", fontsize=15, fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"{tag}_by_factor.{C.FIGURE_FORMAT}"),
                dpi=C.FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def plot_variance_heatmap(assoc_df, out_dir, fname="pc_factor_heatmap", title=""):
    if assoc_df.empty:
        return
    pivot = assoc_df.pivot(index="factor", columns="pc_index", values="variance_explained")
    pivot = pivot.reindex(pivot.mean(axis=1).sort_values(ascending=False).index)

    fig, ax = plt.subplots(figsize=(0.42 * pivot.shape[1] + 5, 0.36 * pivot.shape[0] + 2.5))
    im = ax.imshow(pivot.values, aspect="auto", cmap="magma", vmin=0, vmax=1)
    ax.set_xticks(range(pivot.shape[1]))
    ax.set_xticklabels([f"PC{c}" for c in pivot.columns], rotation=90, fontsize=7)
    ax.set_yticks(range(pivot.shape[0]))
    ax.set_yticklabels(pivot.index, fontsize=8)
    ax.set_title(title or "Variance in each PC explained by each factor", fontsize=12)
    plt.colorbar(im, ax=ax, label="variance explained (eta^2 / R^2)")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"{fname}.{C.FIGURE_FORMAT}"),
                dpi=C.FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def plot_factor_ranking(rank_df, out_dir, fname="factor_ranking", title=""):
    if rank_df.empty:
        return
    df = rank_df.dropna(subset=["total_weighted_variance"]).sort_values(
        "total_weighted_variance")
    if df.empty:
        return
    fig, ax = plt.subplots(figsize=(9, 0.42 * len(df) + 2))
    colors = ["#4C72B0" if k == "categorical" else "#DD8452" for k in df["kind"]]
    ax.barh(np.arange(len(df)), df["total_weighted_variance"], color=colors,
            edgecolor="black", linewidth=0.5, alpha=0.9)
    ax.set_yticks(np.arange(len(df)))
    ax.set_yticklabels(df["factor"], fontsize=9)
    ax.set_xlabel("Variance attributable to the factor across the leading PCs\n"
                  "(per-PC eta^2/R^2 weighted by that PC's share of variance)")
    if "share_of_captured_variance" in df.columns and df["share_of_captured_variance"].notna().any():
        for yi, val in zip(np.arange(len(df)), df["share_of_captured_variance"]):
            ax.text(df["total_weighted_variance"].iloc[yi], yi, f"  {val*100:.0f}%",
                    va="center", fontsize=8)
    ax.set_title(title or "Which factor drives the main axis of variability?", fontsize=12)
    ax.grid(True, axis="x", alpha=0.3)
    ax.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"{fname}.{C.FIGURE_FORMAT}"),
                dpi=C.FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def plot_pseudobulk_pca(scores, var_ratio, factor_table, factors, out_dir):
    from .comparison import factor_colors

    names = [f for f in factors if f in factor_table.columns]
    ncols = 3
    nrows = int(np.ceil(len(names) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.8 * ncols, 5.0 * nrows))
    axes = np.atleast_1d(axes).ravel()
    vals = factor_table.reindex(scores.index)

    for ax, fname in zip(axes, names):
        colors, handles = factor_colors(vals[fname].values, factors.get(fname, "categorical"))
        ax.scatter(scores["PC1"], scores["PC2"], c=colors, s=55,
                   edgecolor="black", linewidth=0.4, alpha=0.9)
        ax.set_xlabel(f"PC1 ({var_ratio[0]*100:.1f}%)", fontsize=9)
        ax.set_ylabel(f"PC2 ({var_ratio[1]*100:.1f}%)", fontsize=9)
        ax.set_title(fname, fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        if handles and len(handles) <= 20:
            ax.legend(handles=handles, fontsize=6, loc="center left",
                      bbox_to_anchor=(1.0, 0.5), frameon=False)
    for j in range(len(names), len(axes)):
        axes[j].axis("off")

    fig.suptitle("Pseudobulk PCA (one point per sample) coloured by factor",
                 fontsize=15, fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"pseudobulk_pca_by_factor.{C.FIGURE_FORMAT}"),
                dpi=C.FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------- pipeline

def run_joint_analysis(adatas, factor_table, factors, out_dir, depth_label="raw"):
    """Everything above, wired together. Returns a dict of result tables."""
    os.makedirs(out_dir, exist_ok=True)
    print(f"\n  building joint object ({len(adatas)} samples, "
          f"<= {C.JOINT_CELLS_PER_SAMPLE} cells each)")
    joint = build_joint(adatas, factor_table)

    # pseudobulk from the raw counts, before anything is normalised or copied
    print("  pseudobulk from counts")
    pb = pseudobulk_from_counts(joint.X, joint.obs["sample"].values, joint.var_names)
    _free()

    joint = embed_joint(joint)
    out = {}

    # --- per-cell PC associations
    vr = joint.uns.get("pca", {}).get("variance_ratio")
    assoc = pc_factor_association(joint.obsm["X_pca"], joint.obs, factors, vr)
    assoc.to_csv(os.path.join(out_dir, "pc_factor_association.csv"), index=False)
    ranking = rank_factors(assoc)
    ranking.to_csv(os.path.join(out_dir, "factor_ranking_percell.csv"), index=False)
    out["assoc"], out["ranking"] = assoc, ranking

    plot_variance_heatmap(assoc, out_dir, "pc_factor_heatmap_percell",
                          f"Per-cell PCs vs factors (depth = {depth_label})")
    plot_factor_ranking(ranking, out_dir, "factor_ranking_percell",
                        f"Main axis of variability, per-cell (depth = {depth_label})")

    # --- compact per-cell export (coordinates come straight from joint.obsm)
    if getattr(C, "JOINT_EXPORT_EMBEDDING", True):
        out["embedding"] = export_embedding(joint, factors, out_dir)
        out["markers"] = export_marker_expression(joint, out_dir)

    # --- embeddings coloured by factor
    plot_pca_grid(joint, factors, out_dir, tag="joint_pca")
    plot_embedding_grid(joint, factors, out_dir, "X_umap_uncorrected", "umap_uncorrected")
    if "X_umap_harmony" in joint.obsm:
        plot_embedding_grid(joint, factors, out_dir, "X_umap_harmony", "umap_harmony")

    # --- pseudobulk
    print("  pseudobulk PCA")
    pb.to_csv(os.path.join(out_dir, "pseudobulk_log1p_cpm.csv.gz"), compression="gzip")
    scores, pb_vr = pseudobulk_pca(pb)
    scores.to_csv(os.path.join(out_dir, "pseudobulk_pca_scores.csv"))
    pb_assoc = pc_factor_association(scores.values, factor_table.reindex(scores.index),
                                     factors, pb_vr)
    pb_assoc.to_csv(os.path.join(out_dir, "pseudobulk_pc_factor_association.csv"), index=False)
    pb_rank = rank_factors(pb_assoc)
    pb_rank.to_csv(os.path.join(out_dir, "factor_ranking_pseudobulk.csv"), index=False)
    out["pseudobulk_ranking"] = pb_rank

    plot_variance_heatmap(pb_assoc, out_dir, "pc_factor_heatmap_pseudobulk",
                          f"Pseudobulk PCs vs factors (depth = {depth_label})")
    plot_factor_ranking(pb_rank, out_dir, "factor_ranking_pseudobulk",
                        f"Main axis of variability, pseudobulk (depth = {depth_label})")
    plot_pseudobulk_pca(scores, pb_vr, factor_table, factors, out_dir)
    if getattr(C, "JOINT_EXPORT_EMBEDDING", True):
        out["pseudobulk_table"] = export_pseudobulk_table(
            scores, pb_vr, factor_table, joint, out_dir)

    # --- collinearity between factors
    coll = factor_collinearity(factor_table.reindex(scores.index), factors)
    coll.to_csv(os.path.join(out_dir, "factor_collinearity.csv"), index=False)
    out["collinearity"] = coll

    # --- mixing
    print("  neighbourhood mixing")
    mix = mixing_table(joint, factors)
    mix.to_csv(os.path.join(out_dir, "neighbourhood_mixing.csv"), index=False)
    out["mixing"] = mix

    if C.SAVE_H5AD and getattr(C, "JOINT_SAVE_H5AD", True):
        write_h5ad(joint, os.path.join(out_dir, "joint_processed.h5ad"))
    out["joint"] = joint
    return out
