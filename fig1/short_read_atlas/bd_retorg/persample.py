"""Full per-sample scanpy pipeline at one depth level."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from . import config as C
from . import qc
from .io_utils import write_h5ad


def _score_cell_types(adata):
    import scanpy as sc

    available = set(adata.raw.var_names) if adata.raw is not None else set(adata.var_names)
    for cell_type, markers in C.RETINAL_MARKERS.items():
        present = [g for g in markers if g in available]
        if len(present) < C.MIN_MARKERS_FOR_SCORE:
            continue
        try:
            sc.tl.score_genes(adata, present, score_name=f"score_{cell_type}",
                              use_raw=adata.raw is not None)
        except Exception:
            pass

    score_cols = [c for c in adata.obs.columns if c.startswith("score_")]
    if score_cols:
        scores = adata.obs[score_cols]
        adata.obs["predicted_cell_type"] = (scores.idxmax(axis=1)
                                            .str.replace("score_", "", regex=False))
        adata.obs["max_score"] = scores.max(axis=1)
        adata.obs.loc[adata.obs["max_score"] < C.UNKNOWN_SCORE_CUTOFF,
                      "predicted_cell_type"] = "Unknown"
    return adata


def _umap_overview(adata, sample_name, out_dir, n_clusters, suffix=""):
    import scanpy as sc

    fig, axes = plt.subplots(1, 3, figsize=(18, 5))
    fig.suptitle(f"{sample_name} - UMAP Overview{suffix}", fontsize=14, fontweight="bold")
    sc.pl.umap(adata, color="leiden", ax=axes[0], show=False, legend_loc="on data",
               legend_fontsize=8, title=f"Leiden (n={n_clusters})")
    if "predicted_cell_type" in adata.obs:
        sc.pl.umap(adata, color="predicted_cell_type", ax=axes[1], show=False,
                   legend_loc="right margin", title="Predicted Cell Type")
    else:
        axes[1].axis("off")
    sc.pl.umap(adata, color="pct_mt", ax=axes[2], show=False, cmap="Reds", title="%MT")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"{sample_name}_umap_overview.{C.FIGURE_FORMAT}"),
                dpi=C.FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def joint_source(adata, sample_name, cells=None, seed=None):
    """A capped, full-gene-space raw-count copy used to build the joint object.

    Taken before the HVG subset so all samples share one gene space, and capped
    so holding one per sample stays affordable.
    """
    import scanpy as sc

    cells = cells or C.JOINT_CELLS_PER_SAMPLE
    seed = C.JOINT_SUBSAMPLE_SEED if seed is None else seed
    idx = np.arange(adata.n_obs)
    if adata.n_obs > cells:
        idx = np.sort(np.random.default_rng(seed).choice(adata.n_obs, cells, replace=False))
    keep = [c for c in ("sample", "source_folder", "n_genes", "total_counts",
                        "pct_mt", "pct_ribo", "ds_eligible") if c in adata.obs.columns]
    sub = sc.AnnData(X=adata.layers["raw_counts"][idx].copy(),
                     obs=adata.obs.iloc[idx][keep].copy())
    sub.var_names = adata.var_names.copy()
    sub.obs["sample"] = sample_name
    return sub


def process_sample(adata, sample_name, samples_dir, depth_label="raw",
                   full_pipeline=True):
    """QC -> normalise -> HVG -> PCA/UMAP -> leiden -> markers -> cell types.

    Returns (adata_or_None, results). `results` always carries the QC metrics,
    even when the sample is dropped for having too few cells.
    """
    import scanpy as sc

    out_dir = os.path.join(samples_dir, sample_name)
    os.makedirs(out_dir, exist_ok=True)

    results = {"sample": sample_name, "depth_level": depth_label}
    if "source_folder" in adata.obs:
        results["source_folder"] = str(adata.obs["source_folder"].iloc[0])
    results["pct_cells_above_target"] = float(adata.uns.get("pct_cells_above_target", 100.0))

    print(f"\n{'='*70}\nPROCESSING: {sample_name}   [depth={depth_label}]\n{'='*70}")

    # ---- QC ---------------------------------------------------------------
    adata, qc_res = qc.qc_pipeline(adata, sample_name, out_dir,
                                   suffix=f"  (depth={depth_label})")
    results.update(qc_res)

    if adata.n_obs < C.MIN_CELLS_PER_SAMPLE:
        results["status"] = "too_few_cells"
        print(f"  ! only {adata.n_obs} cells after filtering — stopping here")
        return None, results

    # raw counts kept for downstream saturation / pseudobulk work
    adata.layers["raw_counts"] = adata.X.copy()
    results["_raw_counts_matrix"] = adata.layers["raw_counts"].copy()
    # capped, full-gene-space copy for the joint analysis (built here, before the
    # HVG subset, so every sample enters the joint object on the same gene space)
    results["_joint_source"] = joint_source(adata, sample_name)

    if not full_pipeline:
        results["status"] = "qc_only"
        return adata, results

    # ---- normalise --------------------------------------------------------
    sc.pp.normalize_total(adata, target_sum=C.NORM_TARGET_SUM)
    sc.pp.log1p(adata)
    adata.obs["n_genes"] = np.asarray((adata.X > 0).sum(axis=1)).ravel()

    # ---- HVG --------------------------------------------------------------
    sc.pp.highly_variable_genes(adata, min_mean=C.HVG_MIN_MEAN,
                                max_mean=C.HVG_MAX_MEAN, min_disp=C.HVG_MIN_DISP)
    results["n_hvg"] = int(adata.var.highly_variable.sum())
    adata.raw = adata.copy()

    if results["n_hvg"] < 10:
        results["status"] = "too_few_hvg"
        print(f"  ! only {results['n_hvg']} HVGs — stopping here")
        return None, results

    adata = adata[:, adata.var.highly_variable].copy()

    # ---- PCA / UMAP -------------------------------------------------------
    sc.pp.scale(adata, max_value=C.SCALE_MAX_VALUE)
    n_comps = int(min(C.N_COMPS_PCA, adata.n_obs - 1, adata.n_vars - 1))
    sc.tl.pca(adata, svd_solver="arpack", n_comps=n_comps)
    n_pcs = int(min(C.N_PCS, n_comps))
    sc.pp.neighbors(adata, n_neighbors=min(C.N_NEIGHBORS, adata.n_obs - 1), n_pcs=n_pcs)
    sc.tl.umap(adata, min_dist=C.UMAP_MIN_DIST, spread=C.UMAP_SPREAD)

    # ---- clustering -------------------------------------------------------
    for res in C.LEIDEN_SWEEP:
        sc.tl.leiden(adata, resolution=res, key_added=f"leiden_{res}",
                     flavor="igraph", n_iterations=2, directed=False)
    sc.tl.leiden(adata, resolution=C.LEIDEN_RESOLUTION, key_added="leiden",
                 flavor="igraph", n_iterations=2, directed=False)
    results["n_clusters"] = int(adata.obs["leiden"].nunique())

    # ---- cell types -------------------------------------------------------
    adata = _score_cell_types(adata)

    # ---- markers ----------------------------------------------------------
    if C.SAVE_MARKERS and results["n_clusters"] > 1:
        try:
            sc.tl.rank_genes_groups(adata, "leiden", method=C.RANK_GENES_METHOD)
            (sc.get.rank_genes_groups_df(adata, group=None)
               .to_csv(os.path.join(out_dir, f"{sample_name}_markers.csv"), index=False))
        except Exception as exc:
            print(f"  ! marker detection failed ({exc})")

    # ---- figures ----------------------------------------------------------
    _umap_overview(adata, sample_name, out_dir, results["n_clusters"],
                   suffix=f"  (depth={depth_label})")

    present = [m for m in C.KEY_MARKERS if adata.raw is not None and m in adata.raw.var_names]
    if present and results["n_clusters"] > 1:
        try:
            sc.pl.dotplot(adata, var_names=present, groupby="leiden", use_raw=True,
                          standard_scale="var", show=False)
            plt.savefig(os.path.join(out_dir, f"{sample_name}_dotplot_markers.{C.FIGURE_FORMAT}"),
                        dpi=C.FIGURE_DPI, bbox_inches="tight")
            plt.close()
        except Exception as exc:
            print(f"  ! dotplot failed ({exc})")

    if "predicted_cell_type" in adata.obs:
        counts = adata.obs["predicted_cell_type"].value_counts()
        results["top_cell_type"] = counts.index[0]
        results["top_cell_type_pct"] = float(counts.iloc[0] / adata.n_obs * 100)

    # ---- save -------------------------------------------------------------
    if C.SAVE_H5AD:
        write_h5ad(adata, os.path.join(out_dir, f"{sample_name}_processed.h5ad"))
    meta = adata.obs.copy()
    meta["UMAP1"] = adata.obsm["X_umap"][:, 0]
    meta["UMAP2"] = adata.obsm["X_umap"][:, 1]
    meta.to_csv(os.path.join(out_dir, f"{sample_name}_cell_metadata.csv"))

    results["status"] = "ok"
    print(f"  done: {adata.n_obs:,} cells, {results['n_clusters']} clusters")
    return adata, results


def already_done(sample_name, samples_dir):
    return os.path.exists(os.path.join(samples_dir, sample_name,
                                       f"{sample_name}_processed.h5ad"))
