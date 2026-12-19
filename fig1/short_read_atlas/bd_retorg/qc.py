"""
QC module — metric computation, filtering and the pre-filter QC figure.

Thresholds and the figure layout are carried over unchanged from
batch_scanpy_analysis_retorg_dbscript.py / _w38_pool257.py so the numbers
remain comparable with the earlier pool runs.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from . import config as C


def annotate_qc(adata):
    """MT / ribo flags plus per-cell n_genes, total_counts, pct_mt, pct_ribo."""
    import scanpy as sc

    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    adata.var["ribo"] = (adata.var_names.str.startswith("RPL") |
                         adata.var_names.str.startswith("RPS"))
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"],
                               percent_top=None, log1p=False, inplace=True)
    adata.obs["n_genes"] = np.asarray((adata.X > 0).sum(axis=1)).ravel()
    adata.obs["total_counts"] = np.asarray(adata.X.sum(axis=1)).ravel()
    adata.obs["pct_mt"] = adata.obs["pct_counts_mt"]
    adata.obs["pct_ribo"] = adata.obs["pct_counts_ribo"]
    return adata


def prefilter_metrics(adata):
    return {
        "initial_cells": int(adata.n_obs),
        "initial_genes": int(adata.n_vars),
        "prefilter_median_genes": float(adata.obs["n_genes"].median()),
        "prefilter_median_counts": float(adata.obs["total_counts"].median()),
        "prefilter_median_pct_mt": float(adata.obs["pct_mt"].median()),
        "prefilter_median_pct_ribo": float(adata.obs["pct_ribo"].median()),
    }


def plot_prefilter_qc(adata, sample_name, out_dir, suffix=""):
    """The 2x3 pre-filtering QC panel."""
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    fig.suptitle(f"{sample_name} - Pre-filtering QC{suffix}", fontsize=14, fontweight="bold")

    ax = axes[0, 0]
    ax.hist(adata.obs["n_genes"], bins=50, alpha=0.7, color="#2E86AB", edgecolor="black")
    ax.axvline(adata.obs["n_genes"].median(), color="red", linestyle="--",
               label=f"Median: {adata.obs['n_genes'].median():.0f}")
    ax.set_xlabel("Genes per Cell"); ax.set_ylabel("Cells")
    ax.set_title("Genes per Cell"); ax.legend()

    ax = axes[0, 1]
    ax.hist(adata.obs["total_counts"], bins=50, alpha=0.7, color="#2E86AB", edgecolor="black")
    ax.axvline(adata.obs["total_counts"].median(), color="red", linestyle="--",
               label=f"Median: {adata.obs['total_counts'].median():.0f}")
    ax.set_xlabel("Total Counts"); ax.set_ylabel("Cells")
    ax.set_title("Counts per Cell"); ax.legend()

    ax = axes[0, 2]
    ax.hist(adata.obs["pct_mt"], bins=50, alpha=0.7, color="#E74C3C", edgecolor="black")
    ax.axvline(C.MAX_PCT_MT, color="black", linestyle="--", label=f"Threshold: {C.MAX_PCT_MT}%")
    ax.set_xlabel("% Mitochondrial"); ax.set_ylabel("Cells")
    ax.set_title("MT Percentage"); ax.legend()

    ax = axes[1, 0]
    ax.hist(adata.obs["pct_ribo"], bins=50, alpha=0.7, color="#27AE60", edgecolor="black")
    ax.set_xlabel("% Ribosomal"); ax.set_ylabel("Cells"); ax.set_title("Ribosomal Percentage")

    ax = axes[1, 1]
    h = ax.scatter(adata.obs["total_counts"], adata.obs["n_genes"],
                   c=adata.obs["pct_mt"], cmap="Reds", s=3, alpha=0.5)
    ax.set_xlabel("Total Counts"); ax.set_ylabel("Genes")
    ax.set_title("Genes vs Counts (by %MT)")
    plt.colorbar(h, ax=ax, label="%MT")

    ax = axes[1, 2]
    h = ax.scatter(adata.obs["n_genes"], adata.obs["pct_mt"],
                   c=adata.obs["total_counts"], cmap="viridis", s=3, alpha=0.5)
    ax.axhline(C.MAX_PCT_MT, color="red", linestyle="--")
    ax.set_xlabel("Genes"); ax.set_ylabel("% MT"); ax.set_title("MT% vs Genes")
    plt.colorbar(h, ax=ax, label="Counts")

    plt.tight_layout()
    path = os.path.join(out_dir, f"{sample_name}_qc_prefilter.{C.FIGURE_FORMAT}")
    plt.savefig(path, dpi=C.FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)
    return path


def apply_filters(adata):
    """Gene and cell filtering, in the same order as the original scripts."""
    import scanpy as sc

    sc.pp.filter_genes(adata, min_cells=C.MIN_CELLS_PER_GENE)
    adata = adata[adata.obs.total_counts > C.MIN_COUNTS, :]
    adata = adata[adata.obs.total_counts < C.MAX_COUNTS, :]
    sc.pp.filter_cells(adata, min_genes=C.MIN_GENES)
    adata = adata[adata.obs.n_genes < C.MAX_GENES, :]
    adata = adata[adata.obs.pct_mt < C.MAX_PCT_MT, :]

    detection = np.asarray((adata.X > 0).sum(axis=0)).ravel()
    adata = adata[:, detection >= C.MIN_GENE_DETECTION]
    return adata.copy()


def postfilter_metrics(adata):
    genes = np.asarray((adata.X > 0).sum(axis=1)).ravel()
    counts = np.asarray(adata.X.sum(axis=1)).ravel()
    return {
        "filtered_cells": int(adata.n_obs),
        "filtered_genes": int(adata.n_vars),
        "median_genes_raw": float(np.median(genes)) if len(genes) else np.nan,
        "median_counts_raw": float(np.median(counts)) if len(counts) else np.nan,
        "mean_genes_raw": float(np.mean(genes)) if len(genes) else np.nan,
        "median_pct_mt": float(adata.obs["pct_mt"].median()),
        "median_pct_ribo": float(adata.obs["pct_ribo"].median()),
    }


def qc_pipeline(adata, sample_name, out_dir, make_plot=True, suffix=""):
    """annotate -> pre-filter metrics/plot -> filter -> post-filter metrics."""
    adata = annotate_qc(adata)
    results = prefilter_metrics(adata)
    if make_plot:
        plot_prefilter_qc(adata, sample_name, out_dir, suffix=suffix)
    adata = apply_filters(adata)
    if adata.n_obs == 0:
        results.update(filtered_cells=0, filtered_genes=0)
        return adata, results
    results.update(postfilter_metrics(adata))
    return adata, results


def qc_metric_table(all_results):
    """Stack the per-sample result dicts into one tidy DataFrame."""
    rows = [{k: v for k, v in r.items() if not k.startswith("_")} for r in all_results]
    df = pd.DataFrame(rows)
    if "sample" in df.columns:
        df = df.sort_values("sample").reset_index(drop=True)
    return df
