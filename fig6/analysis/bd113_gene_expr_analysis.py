#!/usr/bin/env python3
"""
BD113_ctrl — adult mouse brain gene-expression analysis
=======================================================

Self-contained, CONFIG-driven analysis of the FLIGHT-seq UMI-corrected
gene x cell matrix for BD113_ctrl (PB555_1, bcM0001).

Everything that could change between samples lives in ``CONFIG`` at the top.
Nothing below ``CONFIG`` needs editing to run a different sample.

Pipeline
--------
1.  load the .mtx / genes.txt / cells.txt triplet             -> AnnData
2.  barcode-rank (knee) cell calling                          -> real cells
3.  QC metrics + min/max counts, min/max genes, %mt filtering
4.  standard scanpy: normalize -> log1p -> HVG -> scale -> PCA -> UMAP -> Leiden
5.  marker genes per cluster (Wilcoxon) + curated-panel scoring
6.  adult mouse-brain cell-type assignment (per-cluster majority vote)
7.  tentative anatomical placement via region-marker signatures,
    projected onto a schematic midline sagittal section

Outputs go to ``CONFIG["out_dir"]`` (figures/, tables/, *.h5ad, REPORT.md).

Run:  python bd113_gene_expr_analysis.py
"""

from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import json
import os
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.io import mmread

warnings.filterwarnings("ignore")


# =============================================================================
# CONFIG — the only block you edit
# =============================================================================
CONFIG = {
    # ---------------- sample / paths ----------------
    "sample": "BD113_ctrl",
    "species": "mouse",
    "tissue": "adult mouse brain",
    "data_dir": f"{_FLIGHTSEQ_DATA}/analysis_PB555_1_r0936/Read_Segmentation/"
                "PB555_1_sreads_bcM0001--bcM0001",
    "matrix_prefix": "BD113_ctrl_gene_count_matrix",   # <prefix>_umi_corrected_matrix.mtx etc.
    "out_dir": f"{_FLIGHTSEQ_DATA}/analysis_PB555_1_r0936/Read_Segmentation/"
               "PB555_1_sreads_bcM0001--bcM0001/BD113_ctrl_gene_expr_analysis",

    # ---------------- cell calling ----------------
    # Knee/inflection on the barcode-rank curve, restricted to a sane search
    # window so the fit is not dominated by the ambient tail.
    "cell_calling": {
        "method": "knee",           # "knee" | "ordmag" | "fixed"
        "expected_cells": 3000,     # prior from the wet-lab loading
        "rank_search_min": 300,     # do not call fewer cells than this
        "rank_search_max": 10000,   # do not look past this rank for the knee
        "umi_floor": 100,           # hard floor: a called cell needs > this many UMIs
        "fixed_min_umi": 300,       # used only when method == "fixed"
        "ordmag_quantile": 99,      # CellRanger-style: q-th pct of top `expected`
        "ordmag_divisor": 10,       # ... divided by this = the UMI threshold
    },

    # ---------------- QC filtering (applied on top of cell calling) -------
    # Set any bound to None to disable it.
    "qc": {
        "min_counts": 300,          # min UMIs per cell
        "max_counts": 30000,        # max UMIs per cell (doublet / debris upper tail)
        "min_genes": 200,           # min detected genes per cell
        "max_genes": 6000,          # max detected genes per cell
        "max_pct_mt": 10.0,         # max % mitochondrial UMIs
        "min_cells_per_gene": 3,    # gene detected in >= N cells
        "mt_prefix": "mt-",         # mouse GENCODE naming (human: "MT-")
        "ribo_prefix": ("Rps", "Rpl"),
        "hb_regex": r"^Hb[ab]-",
    },

    # ---------------- scanpy pipeline ----------------
    "pipeline": {
        "target_sum": 1e4,
        "hvg_flavor": "seurat",     # "seurat" (on log data) | "seurat_v3" (on counts)
        "hvg_min_mean": 0.0125,
        "hvg_max_mean": 3.0,
        "hvg_min_disp": 0.5,
        "hvg_n_top": None,          # set an int to force a fixed number of HVGs
        "regress_out": [],          # e.g. ["total_counts", "pct_mt"]
        "scale_max_value": 10,
        "n_comps": 50,
        "n_pcs": 30,
        "n_neighbors": 15,
        "leiden_resolution": 1.0,
        "leiden_resolutions_scan": [0.4, 0.6, 0.8, 1.0, 1.5],
        "umap_min_dist": 0.3,
        "random_state": 0,
    },

    # ---------------- annotation ----------------
    "annotation": {
        "score_threshold": 0.0,     # below this a cell is "Unknown"
        "min_markers_present": 2,   # panel needs >= N genes in the matrix to be scored
        "n_marker_genes_report": 25,
        "rank_genes_method": "wilcoxon",
        # A cluster is labelled by the highest-scoring panel, but only if that
        # score is actually positive and clearly ahead of the runner-up;
        # otherwise the cluster is called Ambiguous. Thresholds are on the raw
        # sc.tl.score_genes value (z across clusters is reported, not used to
        # pick the winner — it over-rewards panels that are flat and near zero).
        "min_score": 0.15,
        "min_margin": 0.05,
    },

    # ---------------- per-cluster quality flags ----------------
    # Clusters that are driven by mitochondrial reads or by ambient/low-complexity
    # profiles get flagged instead of receiving a (wrong) biological label.
    "cluster_qc": {
        "enabled": True,
        "max_median_pct_mt": 3.0,   # cluster median %mt above this -> high_mito
        "min_median_genes": 400,    # cluster median genes below this -> low_complexity
        "relabel": True,            # replace the cell-type label with the flag
    },

    # ---------------- spatial placement ----------------
    "spatial": {
        "enabled": True,
        "min_markers_present": 2,
        "min_score": 0.10,          # raw region signature score of the winner
        "min_margin": 0.05,         # gap to the runner-up region
        # Visium reference is fetched by the companion script
        # `visium_sagittal_mapping.py` when the machine has internet access to
        # cf.10xgenomics.com. This module always produces the marker-signature
        # placement, which needs no download.
    },

    "figure_dpi": 200,
    "save_h5ad": True,
    "random_seed": 0,
}


# =============================================================================
# Biology constants — adult mouse brain
# =============================================================================
# Cell-type panels (mouse gene symbols, GENCODE vM33 casing).
MOUSE_BRAIN_MARKERS = {
    "Excitatory_neurons":   ["Slc17a7", "Neurod6", "Satb2", "Camk2a", "Tbr1",
                             "Nrgn", "Slc17a6"],
    "Inhibitory_neurons":   ["Gad1", "Gad2", "Slc32a1", "Slc6a1", "Dlx1", "Dlx2"],
    "MSN_striatal_neurons": ["Ppp1r1b", "Adora2a", "Drd1", "Drd2", "Penk",
                             "Gpr88", "Pde10a"],
    "Granule_cells_DG":     ["Prox1", "C1ql2", "Dock10", "Trpc6", "Neurod1"],
    "Granule_cells_CB":     ["Gabra6", "Cbln3", "Fat2", "Neurod1", "Etv1"],
    "Purkinje_cells":       ["Pcp2", "Calb1", "Car8", "Itpr1", "Ppp1r17"],
    "Dopaminergic_neurons": ["Th", "Slc6a3", "Ddc", "Slc18a2", "Nr4a2"],
    "Astrocytes":           ["Aqp4", "Gja1", "Slc1a2", "Slc1a3", "Aldoc",
                             "Ntsr2", "Gfap", "Slc4a4"],
    "Oligodendrocytes":     ["Plp1", "Mbp", "Mog", "Mag", "Mobp", "Cnp",
                             "St18", "Mal"],
    "OPCs":                 ["Pdgfra", "Cspg4", "Lhfpl3", "Olig1", "Olig2", "Sox10"],
    "Microglia":            ["C1qa", "C1qb", "C1qc", "Csf1r", "Ctss", "Cx3cr1",
                             "P2ry12", "Hexb", "Tmem119"],
    "Endothelial_cells":    ["Cldn5", "Flt1", "Pecam1", "Slco1a4", "Ly6c1", "Ptprb"],
    "Pericytes_SMC":        ["Rgs5", "Pdgfrb", "Vtn", "Kcnj8", "Acta2", "Higd1b"],
    "VLMC_fibroblasts":     ["Dcn", "Col1a1", "Col1a2", "Slc6a13", "Ptgds", "Lum"],
    "Ependymal_cells":      ["Foxj1", "Tmem212", "Ccdc153", "Hdc", "Rarres2", "Dnah12"],
    "Choroid_plexus":       ["Ttr", "Folr1", "Kcnj13", "Clic6", "Prlr", "Htr2c"],
    "Neuroblasts_NSC":      ["Dcx", "Sox11", "Sox4", "Igfbpl1", "Nnat", "Cd24a"],
}

# Coarser grouping used for the composition plot.
SIMPLIFIED_MAPPING = {
    "Excitatory_neurons": "Neurons",
    "Inhibitory_neurons": "Neurons",
    "MSN_striatal_neurons": "Neurons",
    "Granule_cells_DG": "Neurons",
    "Granule_cells_CB": "Neurons",
    "Purkinje_cells": "Neurons",
    "Dopaminergic_neurons": "Neurons",
    "Neuroblasts_NSC": "Neurons",
    "Astrocytes": "Astrocytes",
    "Oligodendrocytes": "Oligodendrocytes",
    "OPCs": "OPCs",
    "Microglia": "Immune",
    "Endothelial_cells": "Vascular",
    "Pericytes_SMC": "Vascular",
    "VLMC_fibroblasts": "Vascular",
    "Ependymal_cells": "Ependymal_ChP",
    "Choroid_plexus": "Ependymal_ChP",
    "Unknown": "Unknown",
    "Ambiguous": "Ambiguous",
    "LowQuality_high_mito": "Low_quality",
    "LowQuality_low_complexity": "Low_quality",
}

# Region panels for the tentative anatomical placement. These are chosen to be
# discriminative along a MIDLINE SAGITTAL section of the adult mouse brain.
MOUSE_BRAIN_REGION_MARKERS = {
    "Olfactory_bulb":   ["Omp", "Doc2g", "Cdhr1", "Eomes", "S100a5", "Nrsn1"],
    "Isocortex":        ["Slc17a7", "Neurod6", "Satb2", "Cux2", "Rorb", "Fezf2",
                         "Bcl11b", "Tbr1", "Mef2c"],
    "Hippocampus_CA":   ["Fibcd1", "Wfs1", "Zbtb20", "Pou3f1", "Neurod6", "Itpka",
                         "Cabp7", "Spink8"],
    "Dentate_gyrus":    ["Prox1", "C1ql2", "Dock10", "Trpc6", "Npnt"],
    "Striatum_septum":  ["Ppp1r1b", "Adora2a", "Drd1", "Drd2", "Penk", "Gpr88",
                         "Pde10a", "Rarb"],
    "Thalamus":         ["Tcf7l2", "Prkcd", "Ntng1", "Ramp3", "Slc17a6", "Shox2",
                         "Tnnt1"],
    "Hypothalamus":     ["Nr5a1", "Pomc", "Agrp", "Hcrt", "Pmch", "Oxt", "Avp",
                         "Gal", "Trh", "Ghrh"],
    "Midbrain":         ["Th", "Slc6a3", "Pitx2", "Tfap2b", "Pou4f1", "Gata3",
                         "Nr4a2", "Ddc", "Sncg"],
    "Cerebellum":       ["Gabra6", "Cbln3", "Fat2", "Pcp2", "Calb1", "Car8",
                         "Zic1", "Ppp1r17"],
    "Pons_medulla":     ["Phox2b", "Slc6a5", "Hoxb3", "Hoxb5", "Tph2", "Fev",
                         "Chat", "Slc5a7", "Lhx1os"],
    "White_matter":     ["Mbp", "Plp1", "Mobp", "Mal", "Cnp", "Mog", "Trf"],
    "Ventricle_ChP":    ["Ttr", "Folr1", "Foxj1", "Ccdc153", "Kcnj13", "Enkur"],
}

# Only neurons carry anatomical identity in their transcriptome. Glia and
# vascular cells are transcriptionally similar across the whole brain, so their
# clusters are not given a region call (except oligodendrocytes -> fibre tracts
# and ependymal/choroid-plexus -> ventricle, which ARE anatomically defined).
REGION_BY_CLASS = {
    "Oligodendrocytes": "White_matter",
    "Ependymal_cells": "Ventricle_ChP",
    "Choroid_plexus": "Ventricle_ChP",
    "Astrocytes": "Non_regional",
    "OPCs": "Non_regional",
    "Microglia": "Non_regional",
    "Endothelial_cells": "Non_regional",
    "Pericytes_SMC": "Non_regional",
    "VLMC_fibroblasts": "Non_regional",
}
# regions a NEURONAL cluster may be assigned to
NEURONAL_REGIONS = ["Olfactory_bulb", "Isocortex", "Hippocampus_CA", "Dentate_gyrus",
                    "Striatum_septum", "Thalamus", "Hypothalamus", "Midbrain",
                    "Cerebellum", "Pons_medulla"]

REGION_COLORS = {
    "Olfactory_bulb":  "#e377c2",
    "Isocortex":       "#1f77b4",
    "Hippocampus_CA":  "#17becf",
    "Dentate_gyrus":   "#9edae5",
    "Striatum_septum": "#2ca02c",
    "Thalamus":        "#ff7f0e",
    "Hypothalamus":    "#d62728",
    "Midbrain":        "#9467bd",
    "Cerebellum":      "#8c564b",
    "Pons_medulla":    "#bcbd22",
    "White_matter":    "#7f7f7f",
    "Ventricle_ChP":   "#f1c40f",
    "Unassigned":      "#dddddd",
    "Non_regional":    "#eeeeee",
    "Low_quality":     "#bbbbbb",
}


# =============================================================================
# small helpers
# =============================================================================
def _paths(cfg: dict) -> dict:
    d, p = Path(cfg["data_dir"]), cfg["matrix_prefix"]
    return {
        "matrix": d / f"{p}_umi_corrected_matrix.mtx",
        "genes": d / f"{p}_genes.txt",
        "cells": d / f"{p}_cells.txt",
        "summary": d / f"{p}_summary.txt",
    }


def _outdirs(cfg: dict) -> dict:
    out = Path(cfg["out_dir"])
    dirs = {"root": out, "fig": out / "figures", "tab": out / "tables"}
    for v in dirs.values():
        v.mkdir(parents=True, exist_ok=True)
    return dirs


_FIGN = {"n": 0}


def savefig(fig, dirs, name, cfg):
    """Save a figure with an auto-incrementing numeric prefix."""
    _FIGN["n"] += 1
    path = dirs["fig"] / f"{_FIGN['n']:02d}_{name}.png"
    fig.savefig(path, dpi=cfg["figure_dpi"], bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"    figure -> {path.name}")
    return path


def _dense(x):
    return np.asarray(x.todense()).ravel() if sp.issparse(x) else np.asarray(x).ravel()


# =============================================================================
# 1. loading
# =============================================================================
def load_gene_adata(cfg: dict, verbose: bool = True) -> sc.AnnData:
    """Read the .mtx (genes x cells) + genes.txt + cells.txt triplet."""
    p = _paths(cfg)
    m = mmread(str(p["matrix"])).tocsr()                 # genes x cells
    genes = pd.read_csv(p["genes"], header=None, sep="\t")[0].astype(str).values
    cells = pd.read_csv(p["cells"], header=None, sep="\t")[0].astype(str).values

    adata = sc.AnnData(sp.csr_matrix(m.T))               # -> cells x genes
    adata.var_names = genes
    adata.obs_names = cells
    adata.var_names_make_unique()
    adata.uns["sclr"] = {"sample": cfg["sample"], "modality": "gene",
                         "species": cfg["species"], "tissue": cfg["tissue"]}

    if verbose:
        print(f"[{cfg['sample']}] raw matrix: {adata.n_obs:,} barcodes x "
              f"{adata.n_vars:,} genes | {adata.X.sum():,.0f} UMIs")
    if p["summary"].exists():
        adata.uns["matrix_summary"] = p["summary"].read_text()
    return adata


# =============================================================================
# 2. cell calling — barcode rank / knee
# =============================================================================
def call_cells(adata: sc.AnnData, cfg: dict, verbose: bool = True):
    """Find the knee of the barcode-rank curve and return the called barcodes.

    The knee is the point of maximum curvature of log10(UMI) vs log10(rank),
    found on a smoothed curve inside ``[rank_search_min, rank_search_max]``.
    The inflection (steepest descent) is reported alongside it as a more
    permissive alternative.
    """
    cc = cfg["cell_calling"]
    tot = np.asarray(adata.X.sum(axis=1)).ravel()
    order = np.argsort(-tot)
    srt = tot[order]

    keep_nonzero = srt > 0
    ranks = np.arange(1, srt.size + 1)
    x = np.log10(ranks[keep_nonzero])
    y = np.log10(srt[keep_nonzero])

    # smooth in log-log space before differentiating
    win = max(11, (x.size // 400) | 1)
    kern = np.ones(win) / win
    ys = np.convolve(y, kern, mode="same")
    # fix the convolution edges
    ys[: win // 2] = y[: win // 2]
    ys[-(win // 2):] = y[-(win // 2):]

    lo = max(cc["rank_search_min"], win)
    hi = min(cc["rank_search_max"], x.size - win)
    window = slice(lo, hi)
    xw, yw = x[window], ys[window]

    # --- knee = Kneedle: point furthest below the chord joining the window ends.
    # This is far more stable on a barcode-rank curve than raw curvature, which
    # is dominated by the near-vertical ambient cliff in the tail.
    chord = (yw[0] + (yw[-1] - yw[0]) * (xw - xw[0]) / (xw[-1] - xw[0]))
    knee_rank = int(ranks[keep_nonzero][window][np.argmax(chord - yw)])

    # --- inflection = steepest descent inside the same window
    d1 = np.gradient(yw, xw)
    infl_rank = int(ranks[keep_nonzero][window][np.argmin(d1)])

    # --- CellRanger-style order-of-magnitude estimate, as a cross-check
    n_exp = min(cc["expected_cells"], srt.size)
    ordmag_thr = np.percentile(srt[:n_exp], cc["ordmag_quantile"]) / cc["ordmag_divisor"]
    ordmag_rank = int((srt >= ordmag_thr).sum())

    if cc["method"] == "fixed":
        n_cells = int((tot >= cc["fixed_min_umi"]).sum())
        chosen = "fixed"
    elif cc["method"] == "ordmag":
        n_cells = ordmag_rank
        chosen = "ordmag"
    else:
        n_cells = knee_rank
        chosen = "knee"

    # hard UMI floor
    n_cells = min(n_cells, int((tot > cc["umi_floor"]).sum()))
    umi_cut = srt[n_cells - 1]

    called = adata.obs_names[order[:n_cells]]
    stats = {
        "method": chosen,
        "knee_rank": knee_rank,
        "knee_umi": float(srt[knee_rank - 1]),
        "inflection_rank": infl_rank,
        "inflection_umi": float(srt[infl_rank - 1]),
        "ordmag_rank": ordmag_rank,
        "ordmag_umi": float(ordmag_thr),
        "n_called": int(n_cells),
        "umi_cutoff": float(umi_cut),
        "expected_cells": cc["expected_cells"],
        "total_barcodes": int(adata.n_obs),
        "umi_in_called": float(srt[:n_cells].sum()),
        "umi_total": float(tot.sum()),
    }
    stats["pct_umi_in_called"] = 100 * stats["umi_in_called"] / stats["umi_total"]

    if verbose:
        print(f"    knee at rank {knee_rank:,} (UMI {stats['knee_umi']:,.0f}); "
              f"inflection at rank {infl_rank:,} (UMI {stats['inflection_umi']:,.0f}); "
              f"ordmag at rank {ordmag_rank:,} (UMI {ordmag_thr:,.0f})")
        print(f"    -> calling {n_cells:,} cells at UMI > {umi_cut:,.0f} "
              f"(expected ~{cc['expected_cells']:,}); "
              f"{stats['pct_umi_in_called']:.1f}% of all UMIs are in called cells")

    adata.uns["cell_calling"] = stats
    return called, stats, (ranks, srt)


def plot_barcode_rank(srt, stats, cfg, dirs):
    ranks = np.arange(1, srt.size + 1)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    ax = axes[0]
    ax.loglog(ranks, np.maximum(srt, 1e-1), color="black", lw=1.2)
    ax.axvline(stats["knee_rank"], color="#d62728", ls="--", lw=1.2,
               label=f"knee: rank {stats['knee_rank']:,} (UMI {stats['knee_umi']:,.0f})")
    ax.axvline(stats["inflection_rank"], color="#1f77b4", ls=":", lw=1.2,
               label=f"inflection: rank {stats['inflection_rank']:,}")
    ax.axvline(stats["ordmag_rank"], color="#9467bd", ls=":", lw=1.2,
               label=f"CellRanger ordmag: rank {stats['ordmag_rank']:,} "
                     f"(UMI {stats['ordmag_umi']:,.0f})")
    ax.axvline(stats["expected_cells"], color="#2ca02c", ls="-.", lw=1.2,
               label=f"expected ~{stats['expected_cells']:,} cells")
    ax.fill_between(ranks[:stats["n_called"]], 1e-1,
                    np.maximum(srt[:stats["n_called"]], 1e-1),
                    color="#2ca02c", alpha=0.15, label="called cells")
    ax.set_xlabel("Barcode rank"); ax.set_ylabel("UMIs per barcode")
    ax.set_title(f"{cfg['sample']} — barcode rank (knee) plot")
    ax.legend(fontsize=8, loc="lower left")
    ax.grid(alpha=0.3, which="both")

    ax = axes[1]
    top = min(20000, srt.size)
    ax.semilogy(ranks[:top], np.maximum(srt[:top], 1e-1), color="black", lw=1.2)
    ax.axvline(stats["n_called"], color="#2ca02c", ls="-.", lw=1.2)
    ax.axhline(stats["umi_cutoff"], color="#2ca02c", ls=":", lw=1.0)
    ax.set_xlabel("Barcode rank (zoom)"); ax.set_ylabel("UMIs per barcode")
    ax.set_title(f"called {stats['n_called']:,} cells @ UMI > {stats['umi_cutoff']:,.0f}")
    ax.grid(alpha=0.3, which="both")

    plt.tight_layout()
    return savefig(fig, dirs, "barcode_rank_knee", cfg)


# =============================================================================
# 3. QC
# =============================================================================
def compute_qc_metrics(adata: sc.AnnData, cfg: dict) -> sc.AnnData:
    q = cfg["qc"]
    adata.var["mt"] = adata.var_names.str.startswith(q["mt_prefix"])
    adata.var["ribo"] = adata.var_names.str.startswith(tuple(q["ribo_prefix"]))
    adata.var["hb"] = adata.var_names.str.contains(q["hb_regex"], regex=True)
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"],
                               percent_top=None, log1p=False, inplace=True)
    adata.obs["pct_mt"] = adata.obs["pct_counts_mt"]
    adata.obs["pct_ribo"] = adata.obs["pct_counts_ribo"]
    adata.obs["pct_hb"] = adata.obs["pct_counts_hb"]
    adata.obs["n_genes"] = adata.obs["n_genes_by_counts"]
    return adata


def filter_cells_and_genes(adata: sc.AnnData, cfg: dict, verbose=True):
    """Apply the min/max counts, min/max genes and %mt bounds from CONFIG."""
    q = cfg["qc"]
    log = []

    def step(name, ad):
        log.append({"step": name, "n_cells": int(ad.n_obs), "n_genes": int(ad.n_vars)})
        if verbose:
            print(f"    {name:<34s} {ad.n_obs:>7,} cells x {ad.n_vars:>6,} genes")
        return ad

    adata = step("called cells", adata.copy())

    if q["min_counts"] is not None:
        adata = adata[adata.obs.total_counts >= q["min_counts"]].copy()
        adata = step(f"total_counts >= {q['min_counts']:,}", adata)
    if q["max_counts"] is not None:
        adata = adata[adata.obs.total_counts <= q["max_counts"]].copy()
        adata = step(f"total_counts <= {q['max_counts']:,}", adata)
    if q["min_genes"] is not None:
        adata = adata[adata.obs.n_genes >= q["min_genes"]].copy()
        adata = step(f"n_genes >= {q['min_genes']:,}", adata)
    if q["max_genes"] is not None:
        adata = adata[adata.obs.n_genes <= q["max_genes"]].copy()
        adata = step(f"n_genes <= {q['max_genes']:,}", adata)
    if q["max_pct_mt"] is not None:
        adata = adata[adata.obs.pct_mt <= q["max_pct_mt"]].copy()
        adata = step(f"pct_mt <= {q['max_pct_mt']}%", adata)
    if q["min_cells_per_gene"] is not None:
        sc.pp.filter_genes(adata, min_cells=q["min_cells_per_gene"])
        adata = step(f"gene in >= {q['min_cells_per_gene']} cells", adata)

    filter_df = pd.DataFrame(log)
    adata.uns["filter_log"] = filter_df
    return adata, filter_df


def plot_qc(adata, cfg, dirs, tag=""):
    obs = adata.obs
    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    panels = [
        ("total_counts", "UMIs per cell", True),
        ("n_genes", "Genes per cell", True),
        ("pct_mt", "% mitochondrial UMIs", False),
        ("pct_ribo", "% ribosomal UMIs", False),
        ("pct_hb", "% haemoglobin UMIs", False),
    ]
    for ax, (col, title, logx) in zip(axes.ravel(), panels):
        v = obs[col].values
        bins = (np.logspace(np.log10(max(v.min(), 1)), np.log10(max(v.max(), 2)), 60)
                if logx else 60)
        ax.hist(v, bins=bins, color="#4c72b0", edgecolor="white", lw=0.3)
        if logx:
            ax.set_xscale("log")
        med = np.median(v)
        ax.axvline(med, color="#d62728", ls="--", lw=1.2, label=f"median {med:,.0f}")
        ax.set_title(title, fontsize=11)
        ax.legend(fontsize=8)
        ax.grid(alpha=0.25)

    ax = axes.ravel()[5]
    sca = ax.scatter(obs["total_counts"], obs["n_genes"], c=obs["pct_mt"],
                     s=4, alpha=0.6, cmap="viridis")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("UMIs per cell"); ax.set_ylabel("Genes per cell")
    ax.set_title("counts vs genes (colour = %mt)", fontsize=11)
    plt.colorbar(sca, ax=ax, fraction=0.046, pad=0.04)

    fig.suptitle(f"{cfg['sample']} — QC {tag} ({adata.n_obs:,} cells)",
                 fontsize=13, fontweight="bold")
    plt.tight_layout()
    return savefig(fig, dirs, f"qc_{tag.replace(' ', '_')}", cfg)


def qc_summary_table(adata, cfg) -> pd.DataFrame:
    obs = adata.obs
    rows = []
    for col, label in [("total_counts", "UMIs per cell"),
                       ("n_genes", "Genes per cell"),
                       ("pct_mt", "% mitochondrial UMIs"),
                       ("pct_ribo", "% ribosomal UMIs"),
                       ("pct_hb", "% haemoglobin UMIs")]:
        v = obs[col].values.astype(float)
        rows.append({
            "metric": label,
            "mean": v.mean(), "median": np.median(v), "sd": v.std(),
            "q10": np.percentile(v, 10), "q25": np.percentile(v, 25),
            "q75": np.percentile(v, 75), "q90": np.percentile(v, 90),
            "min": v.min(), "max": v.max(),
        })
    return pd.DataFrame(rows).round(3)


# =============================================================================
# 4. standard scanpy pipeline
# =============================================================================
def standard_pipeline(adata: sc.AnnData, cfg: dict, dirs, verbose=True):
    p = cfg["pipeline"]
    adata.layers["counts"] = adata.X.copy()

    sc.pp.normalize_total(adata, target_sum=p["target_sum"])
    sc.pp.log1p(adata)
    adata.raw = adata

    hvg_kw = dict(flavor=p["hvg_flavor"])
    if p["hvg_n_top"]:
        hvg_kw["n_top_genes"] = p["hvg_n_top"]
    else:
        hvg_kw.update(min_mean=p["hvg_min_mean"], max_mean=p["hvg_max_mean"],
                      min_disp=p["hvg_min_disp"])
    sc.pp.highly_variable_genes(adata, **hvg_kw)
    n_hvg = int(adata.var.highly_variable.sum())
    if verbose:
        print(f"    {n_hvg:,} highly variable genes")

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(adata.var["means"], adata.var["dispersions_norm"], s=3,
               c=np.where(adata.var["highly_variable"], "#d62728", "#cccccc"),
               alpha=0.6)
    ax.set_xscale("log")
    ax.set_xlabel("mean expression"); ax.set_ylabel("normalised dispersion")
    ax.set_title(f"Highly variable genes (n={n_hvg:,})")
    ax.grid(alpha=0.25)
    savefig(fig, dirs, "highly_variable_genes", cfg)

    sub = adata[:, adata.var.highly_variable].copy()
    if p["regress_out"]:
        sc.pp.regress_out(sub, p["regress_out"])
    sc.pp.scale(sub, max_value=p["scale_max_value"])

    n_comps = max(2, min(p["n_comps"], sub.n_vars - 1, sub.n_obs - 1))
    sc.tl.pca(sub, svd_solver="arpack", n_comps=n_comps,
              mask_var=None, random_state=p["random_state"])

    vr = sub.uns["pca"]["variance_ratio"]
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(np.arange(1, len(vr) + 1), vr * 100, "o-", ms=3, color="#4c72b0")
    ax.axvline(p["n_pcs"], color="#d62728", ls="--", lw=1.2,
               label=f"n_pcs = {p['n_pcs']}")
    ax.set_xlabel("PC"); ax.set_ylabel("% variance explained")
    ax.set_title("PCA elbow"); ax.legend(); ax.grid(alpha=0.25)
    savefig(fig, dirs, "pca_variance_ratio", cfg)

    n_pcs = min(p["n_pcs"], n_comps)
    sc.pp.neighbors(sub, n_neighbors=p["n_neighbors"], n_pcs=n_pcs,
                    random_state=p["random_state"])
    sc.tl.umap(sub, min_dist=p["umap_min_dist"], random_state=p["random_state"])

    # resolution scan (stored, for the record) then the chosen resolution
    scan = {}
    for res in p["leiden_resolutions_scan"]:
        key = f"leiden_res{res}"
        sc.tl.leiden(sub, resolution=res, key_added=key, flavor="igraph",
                     n_iterations=2, directed=False, random_state=p["random_state"])
        scan[str(res)] = int(sub.obs[key].nunique())
        adata.obs[key] = sub.obs[key].values
    sc.tl.leiden(sub, resolution=p["leiden_resolution"], key_added="leiden",
                 flavor="igraph", n_iterations=2, directed=False,
                 random_state=p["random_state"])

    adata.obsm["X_pca"] = sub.obsm["X_pca"]
    adata.obsm["X_umap"] = sub.obsm["X_umap"]
    adata.obs["leiden"] = sub.obs["leiden"].values
    adata.obsp["distances"] = sub.obsp["distances"]
    adata.obsp["connectivities"] = sub.obsp["connectivities"]
    adata.uns["neighbors"] = sub.uns["neighbors"]
    adata.uns["pca"] = sub.uns["pca"]
    adata.uns["leiden_resolution_scan"] = scan
    adata.uns["n_hvg"] = n_hvg

    if verbose:
        print(f"    resolution scan: " +
              ", ".join(f"{r}->{n}" for r, n in scan.items()))
        print(f"    {adata.obs['leiden'].nunique()} Leiden clusters at "
              f"resolution {p['leiden_resolution']}")
    return adata


def plot_umap_overview(adata, cfg, dirs):
    fig, axes = plt.subplots(2, 3, figsize=(17, 10))
    xy = adata.obsm["X_umap"]

    ax = axes[0, 0]
    cats = adata.obs["leiden"].astype(str)
    order = sorted(cats.unique(), key=int)
    cmap = plt.get_cmap("tab20")
    for i, c in enumerate(order):
        m = (cats == c).values
        ax.scatter(xy[m, 0], xy[m, 1], s=5, color=cmap(i % 20), label=c, alpha=0.85)
        ax.text(*xy[m].mean(axis=0), c, fontsize=9, fontweight="bold",
                ha="center", va="center")
    ax.set_title(f"Leiden clusters (n={len(order)})")

    for ax, col, cm, title in [
        (axes[0, 1], "total_counts", "viridis", "UMIs per cell"),
        (axes[0, 2], "n_genes", "viridis", "Genes per cell"),
        (axes[1, 0], "pct_mt", "Reds", "% mitochondrial"),
        (axes[1, 1], "pct_ribo", "Blues", "% ribosomal"),
    ]:
        sca = ax.scatter(xy[:, 0], xy[:, 1], c=adata.obs[col], s=5, cmap=cm, alpha=0.85)
        ax.set_title(title)
        plt.colorbar(sca, ax=ax, fraction=0.046, pad=0.04)

    ax = axes[1, 2]
    counts = adata.obs["leiden"].value_counts().reindex(order)
    ax.bar(range(len(order)), counts.values,
           color=[cmap(i % 20) for i in range(len(order))])
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, fontsize=8)
    ax.set_xlabel("Leiden cluster"); ax.set_ylabel("cells")
    ax.set_title("Cells per cluster")

    for ax in axes.ravel()[:5]:
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")

    fig.suptitle(f"{cfg['sample']} — UMAP overview ({adata.n_obs:,} cells)",
                 fontsize=13, fontweight="bold")
    plt.tight_layout()
    return savefig(fig, dirs, "umap_overview", cfg)


# =============================================================================
# 5-6. marker genes + cell type annotation
# =============================================================================
def find_marker_genes(adata, cfg, dirs):
    a = cfg["annotation"]
    sc.tl.rank_genes_groups(adata, "leiden", method=a["rank_genes_method"],
                            use_raw=True, pts=True)
    df = sc.get.rank_genes_groups_df(adata, group=None)
    df = df.rename(columns={"group": "cluster"})

    fig = plt.figure()
    sc.pl.rank_genes_groups_dotplot(
        adata, n_genes=5, groupby="leiden", standard_scale="var", show=False)
    fig = plt.gcf(); fig.set_size_inches(max(14, adata.obs.leiden.nunique() * 1.4), 7)
    savefig(fig, dirs, "top_marker_genes_dotplot", cfg)

    return df


def score_panels(adata, panels, cfg, prefix="score_", min_present=2, verbose=True):
    """Score each curated panel with sc.tl.score_genes; return the score matrix."""
    present_genes = set(adata.raw.var_names if adata.raw is not None
                        else adata.var_names)
    scored, coverage = [], {}
    for name, genes in panels.items():
        present = [g for g in genes if g in present_genes]
        coverage[name] = (len(present), len(genes), present)
        if len(present) >= min_present:
            sc.tl.score_genes(adata, present, score_name=f"{prefix}{name}",
                              use_raw=True, random_state=0)
            scored.append(name)
        elif verbose:
            print(f"    skipping {name}: only {len(present)}/{len(genes)} "
                  f"marker genes present")
    scores = adata.obs[[f"{prefix}{n}" for n in scored]].copy()
    scores.columns = scored
    return scores, coverage


def annotate_cell_types(adata, cfg, dirs):
    a = cfg["annotation"]
    scores, coverage = score_panels(adata, MOUSE_BRAIN_MARKERS, cfg,
                                    prefix="score_ct_",
                                    min_present=a["min_markers_present"])
    adata.obs["predicted_cell_type"] = scores.idxmax(axis=1)
    adata.obs["max_ct_score"] = scores.max(axis=1)
    adata.obs.loc[adata.obs["max_ct_score"] < a["score_threshold"],
                  "predicted_cell_type"] = "Unknown"

    # per-cluster mean score, z-scored ACROSS clusters so that panels with
    # different baselines are comparable and a cluster that matches nothing in
    # particular is visible as such
    mean_by_cluster = scores.groupby(adata.obs["leiden"].values, observed=True).mean()
    z = (mean_by_cluster - mean_by_cluster.mean()) / mean_by_cluster.std().replace(0, 1)

    cq = cfg["cluster_qc"]
    assign, base_assign, flags, rows = {}, {}, {}, []
    for cl in sorted(adata.obs["leiden"].unique(), key=int):
        cells = (adata.obs["leiden"] == cl).values
        med_mt = float(adata.obs.loc[cells, "pct_mt"].median())
        med_genes = float(adata.obs.loc[cells, "n_genes"].median())
        med_umi = float(adata.obs.loc[cells, "total_counts"].median())

        top = mean_by_cluster.loc[cl].sort_values(ascending=False)
        by_mean, second = top.index[0], top.index[1]
        margin = float(top.iloc[0] - top.iloc[1])
        by_vote = adata.obs.loc[cells, "predicted_cell_type"].value_counts().index[0]
        confident = (top.iloc[0] >= a["min_score"]) and (margin >= a["min_margin"])

        # per-cluster quality flag
        flag = ""
        if cq["enabled"]:
            if med_mt > cq["max_median_pct_mt"]:
                flag = "high_mito"
            elif med_genes < cq["min_median_genes"]:
                flag = "low_complexity"
        flags[cl] = flag

        if flag and cq["relabel"]:
            winner = f"LowQuality_{flag}"
        elif confident:
            winner = by_mean
        else:
            winner = "Ambiguous"

        base_assign[cl] = winner
        n_same = sum(1 for v in base_assign.values() if v == winner) - 1
        assign[cl] = f"{winner}_c{n_same + 1}" if n_same else winner

        rows.append({
            "cluster": cl, "n_cells": int(cells.sum()),
            "cell_type": assign[cl],
            "qc_flag": flag or "-",
            "best_panel": by_mean, "best_score": round(float(top.iloc[0]), 3),
            "second_panel": second, "second_score": round(float(top.iloc[1]), 3),
            "margin": round(margin, 3),
            "best_z_across_clusters": round(float(z.loc[cl, by_mean]), 3),
            "confident": bool(confident),
            "by_majority_vote": by_vote,
            "agreement": by_mean == by_vote,
            "median_umi": med_umi, "median_genes": med_genes,
            "median_pct_mt": round(med_mt, 3),
        })

    adata.obs["cell_type"] = adata.obs["leiden"].map(assign).astype("category")
    adata.obs["cell_type_base"] = adata.obs["leiden"].map(base_assign).astype("category")
    adata.obs["cluster_qc_flag"] = (
        adata.obs["leiden"].map(lambda c: flags[c] or "pass").astype("category"))
    adata.obs["cell_type_simplified"] = (
        adata.obs["cell_type_base"].astype(str)
        .map(lambda x: SIMPLIFIED_MAPPING.get(x, x)).astype("category"))
    adata.uns["cell_type_scores"] = mean_by_cluster
    adata.uns["cell_type_scores_z"] = z
    adata.uns["marker_coverage"] = {k: f"{v[0]}/{v[1]}" for k, v in coverage.items()}

    return pd.DataFrame(rows), z, coverage


def plot_cell_types(adata, z, cfg, dirs):
    xy = adata.obsm["X_umap"]
    types = adata.obs["cell_type"].astype(str)
    order = sorted(types.unique())
    cmap = plt.get_cmap("tab20")

    fig, axes = plt.subplots(1, 2, figsize=(20, 8),
                             gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axes[0]
    for i, t in enumerate(order):
        m = (types == t).values
        ax.scatter(xy[m, 0], xy[m, 1], s=6, color=cmap(i % 20),
                   label=f"{t} ({m.sum():,})", alpha=0.85)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_title("Assigned cell types")
    ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5),
              frameon=False, markerscale=2)

    ax = axes[1]
    zt = z.T
    im = ax.imshow(zt.values, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
    ax.set_xticks(range(zt.shape[1])); ax.set_xticklabels(zt.columns, fontsize=8)
    ax.set_yticks(range(zt.shape[0])); ax.set_yticklabels(zt.index, fontsize=8)
    ax.set_xlabel("Leiden cluster")
    ax.set_title("Cell-type signature score (z per panel)")
    plt.colorbar(im, ax=ax, fraction=0.03, pad=0.02)

    plt.tight_layout()
    return savefig(fig, dirs, "cell_type_assignment", cfg)


def plot_celltype_marker_dotplot(adata, cfg, dirs):
    present = set(adata.raw.var_names)
    panel = {k: [g for g in v if g in present][:5]
             for k, v in MOUSE_BRAIN_MARKERS.items()}
    panel = {k: v for k, v in panel.items() if v}
    sc.pl.dotplot(adata, panel, groupby="cell_type", standard_scale="var",
                  show=False, dendrogram=False)
    fig = plt.gcf()
    fig.set_size_inches(22, max(5, adata.obs.cell_type.nunique() * 0.45 + 2))
    return savefig(fig, dirs, "canonical_marker_dotplot", cfg)


def plot_composition(adata, cfg, dirs):
    fig, axes = plt.subplots(1, 2, figsize=(15, 6))
    for ax, col, title in [(axes[0], "cell_type", "Cell type"),
                           (axes[1], "cell_type_simplified", "Class")]:
        vc = adata.obs[col].value_counts()
        pct = 100 * vc / vc.sum()
        cmap = plt.get_cmap("tab20")
        ax.barh(range(len(vc))[::-1], vc.values,
                color=[cmap(i % 20) for i in range(len(vc))])
        ax.set_yticks(range(len(vc))[::-1]); ax.set_yticklabels(vc.index, fontsize=9)
        for i, (n, p) in enumerate(zip(vc.values, pct.values)):
            ax.text(n, len(vc) - 1 - i, f"  {n:,} ({p:.1f}%)", va="center", fontsize=8)
        ax.set_xlabel("cells"); ax.set_title(title)
        ax.set_xlim(0, vc.max() * 1.28)
    fig.suptitle(f"{cfg['sample']} — composition ({adata.n_obs:,} cells)",
                 fontsize=13, fontweight="bold")
    plt.tight_layout()
    return savefig(fig, dirs, "cell_type_composition", cfg)


# =============================================================================
# 7. tentative anatomical placement
# =============================================================================
# Schematic midline-sagittal layout: (x, y) centre in a 0-10 x 0-6 box,
# roughly anterior(left)->posterior(right), plus an approximate radius. This is
# a hand-drawn schematic for orientation only, NOT a registered atlas image.
SAGITTAL_LAYOUT = {
    # region: (x, y, where to put the label relative to the disc)
    "Olfactory_bulb":  (0.90, 3.15, "top"),
    "Isocortex":       (3.55, 4.10, "top"),
    "White_matter":    (3.95, 3.05, "left"),
    "Striatum_septum": (2.85, 2.50, "bottom"),
    "Ventricle_ChP":   (4.90, 4.05, "top"),
    "Hippocampus_CA":  (5.55, 3.75, "top"),
    "Dentate_gyrus":   (6.10, 3.15, "top"),
    "Thalamus":        (4.90, 2.55, "bottom"),
    "Hypothalamus":    (4.35, 1.60, "bottom"),
    "Midbrain":        (6.55, 2.45, "bottom"),
    "Cerebellum":      (8.20, 3.60, "top"),
    "Pons_medulla":    (7.70, 1.55, "bottom"),
}

BRAIN_OUTLINE = [
    (0.30, 2.60), (0.35, 3.30), (0.75, 3.85), (1.35, 4.05), (2.00, 4.35),
    (2.80, 4.75), (3.70, 5.00), (4.60, 5.05), (5.50, 4.90), (6.20, 4.60),
    (6.80, 4.30), (7.10, 4.55), (7.60, 4.95), (8.30, 5.05), (8.95, 4.75),
    (9.35, 4.15), (9.45, 3.45), (9.20, 2.85), (8.75, 2.50), (8.95, 1.95),
    (8.90, 1.30), (8.45, 0.85), (7.80, 0.70), (7.10, 0.85), (6.40, 1.10),
    (5.60, 1.15), (4.80, 1.05), (4.00, 1.05), (3.20, 1.30), (2.40, 1.70),
    (1.60, 2.00), (0.85, 2.25),
]


def place_in_space(adata, cfg, dirs):
    """Score region signatures per cluster and place clusters on a schematic."""
    s = cfg["spatial"]
    scores, coverage = score_panels(adata, MOUSE_BRAIN_REGION_MARKERS, cfg,
                                    prefix="score_reg_",
                                    min_present=s["min_markers_present"])
    mean_by_cluster = scores.groupby(adata.obs["leiden"].values, observed=True).mean()

    # Which clusters can carry an anatomical signal at all? Only neurons; glia
    # and vascular cells get a fixed call (fibre tracts / ventricle) or none.
    base = (adata.obs.groupby("leiden", observed=True)["cell_type_base"]
            .agg(lambda s: s.iloc[0]).astype(str))
    neuronal = {cl: b for cl, b in base.items()
                if b not in REGION_BY_CLASS and not b.startswith("LowQuality")
                and b != "Ambiguous"}

    # Candidate regions for a neuronal cluster; the winner is the highest RAW
    # signature score (z across clusters is reported as a confidence readout).
    cand = [r for r in NEURONAL_REGIONS if r in mean_by_cluster.columns]
    raw_neu = mean_by_cluster[cand]
    z = (mean_by_cluster - mean_by_cluster.mean()) / mean_by_cluster.std().replace(0, 1)

    rows, assign = [], {}
    for cl in mean_by_cluster.index:
        b = base[cl]
        n_cells = int((adata.obs["leiden"] == cl).sum())
        rec = {"cluster": cl, "n_cells": n_cells, "cell_type": str(base[cl]),
               "basis": "", "region_call": "", "top_region": "",
               "top_score": np.nan, "second_region": "", "second_score": np.nan,
               "margin": np.nan, "top_z_across_clusters": np.nan}

        if b.startswith("LowQuality"):
            assign[cl] = "Low_quality"
            rec.update(basis="excluded (low quality)", region_call="Low_quality")
        elif b in REGION_BY_CLASS:
            assign[cl] = REGION_BY_CLASS[b]
            rec.update(basis=f"fixed by cell class ({b})",
                       region_call=REGION_BY_CLASS[b])
        elif cl in neuronal and len(cand):
            top = raw_neu.loc[cl].sort_values(ascending=False)
            best, second = top.index[0], top.index[1]
            margin = float(top.iloc[0] - top.iloc[1])
            confident = (top.iloc[0] >= s["min_score"]) and (margin >= s["min_margin"])
            assign[cl] = best if confident else "Unassigned"
            rec.update(basis="neuronal region signature",
                       region_call=assign[cl], top_region=best,
                       top_score=round(float(top.iloc[0]), 3), second_region=second,
                       second_score=round(float(top.iloc[1]), 3),
                       margin=round(margin, 3),
                       top_z_across_clusters=round(float(z.loc[cl, best]), 3))
        else:
            assign[cl] = "Unassigned"
            rec.update(basis="ambiguous cell type", region_call="Unassigned")
        rows.append(rec)

    adata.obs["region"] = adata.obs["leiden"].map(assign).astype("category")
    adata.uns["region_scores"] = mean_by_cluster
    region_df = pd.DataFrame(rows)

    # ---- heatmap + UMAP ----
    fig, axes = plt.subplots(1, 2, figsize=(20, 8),
                             gridspec_kw={"width_ratios": [1, 1.15]})
    ax = axes[0]
    im = ax.imshow(z.T.values, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
    ax.set_xticks(range(z.shape[0])); ax.set_xticklabels(z.index, fontsize=8)
    ax.set_yticks(range(z.shape[1])); ax.set_yticklabels(z.columns, fontsize=9)
    ax.set_xlabel("Leiden cluster")
    ax.set_title("Anatomical region signature score (z across clusters)")
    plt.colorbar(im, ax=ax, fraction=0.03, pad=0.02)

    ax = axes[1]
    xy = adata.obsm["X_umap"]
    regs = adata.obs["region"].astype(str)
    for r in sorted(regs.unique()):
        m = (regs == r).values
        ax.scatter(xy[m, 0], xy[m, 1], s=6, alpha=0.85,
                   color=REGION_COLORS.get(r, "#999999"),
                   label=f"{r} ({m.sum():,})")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_title("Tentative anatomical origin")
    ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5),
              frameon=False, markerscale=2)
    plt.tight_layout()
    savefig(fig, dirs, "region_signatures", cfg)

    # ---- schematic sagittal section ----
    counts = adata.obs["region"].value_counts()
    total = counts.sum()

    fig, ax = plt.subplots(figsize=(13, 8))
    outline = mpatches.Polygon(BRAIN_OUTLINE, closed=True, facecolor="#f7f7f7",
                               edgecolor="#555555", lw=1.6, zorder=0)
    ax.add_patch(outline)

    placed = {r: int(counts.get(r, 0)) for r in SAGITTAL_LAYOUT}
    max_n = max(placed.values()) or 1
    for reg, (x, y, side) in SAGITTAL_LAYOUT.items():
        n = placed[reg]
        frac = n / total if total else 0
        # anchor ring: marks where the region sits even when no cells land there
        ax.add_patch(mpatches.Circle((x, y), 0.30, facecolor="none",
                                     edgecolor=REGION_COLORS[reg], lw=1.0,
                                     ls=":", alpha=0.7, zorder=1))
        # area of the disc is proportional to the number of cells
        r = 0.30 + 0.52 * np.sqrt(n / max_n)
        if n:
            ax.add_patch(mpatches.Circle((x, y), r, facecolor=REGION_COLORS[reg],
                                         edgecolor="black", lw=0.9, alpha=0.75,
                                         zorder=2))
        label = reg.replace("_", " ")
        off = {"top": (0, r + 0.13, "center", "bottom"),
               "bottom": (0, -r - 0.13, "center", "top"),
               "left": (-r - 0.12, 0, "right", "center"),
               "right": (r + 0.12, 0, "left", "center")}[side]
        ax.text(x + off[0], y + off[1], label, ha=off[2], va=off[3],
                fontsize=8, fontweight="bold", zorder=4)
        ax.text(x, y, f"{n:,}\n{100*frac:.1f}%" if n else "0",
                ha="center", va="center", fontsize=7.5, zorder=4)

    unplaced = {k: int(v) for k, v in counts.items() if k not in SAGITTAL_LAYOUT}
    if unplaced:
        txt = "not placed:\n" + "\n".join(
            f"  {k.replace('_', ' ')}: {v:,} ({100*v/total:.1f}%)"
            for k, v in sorted(unplaced.items(), key=lambda kv: -kv[1]))
        ax.text(10.2, 6.1, txt, ha="right", va="top", fontsize=8,
                bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="#bbbbbb"))

    ax.annotate("", xy=(9.8, 0.15), xytext=(0.2, 0.15),
                arrowprops=dict(arrowstyle="<->", lw=1.0, color="#666666"))
    ax.text(0.25, 0.30, "anterior", fontsize=8, color="#666666")
    ax.text(9.0, 0.30, "posterior", fontsize=8, color="#666666")

    ax.set_xlim(-0.3, 10.3); ax.set_ylim(-0.1, 6.2)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(f"{cfg['sample']} — tentative placement on a schematic midline "
                 f"sagittal section\n(disc area = number of cells whose "
                 f"transcriptome matches that region's signature)",
                 fontsize=12, fontweight="bold")
    ax.text(0.5, -0.04,
            "Schematic for orientation only — positions are approximate and NOT "
            "registered to a reference atlas.\nFor a data-driven mapping onto a "
            "real sagittal section, run visium_sagittal_mapping.py.",
            transform=ax.transAxes, ha="center", va="top", fontsize=8,
            color="#777777")
    plt.tight_layout()
    savefig(fig, dirs, "sagittal_schematic_placement", cfg)

    return region_df, z, coverage


# =============================================================================
# report
# =============================================================================
def write_report(adata, cfg, dirs, stats, filter_df, qc_tab, ct_df, region_df,
                 marker_df, coverage_ct, coverage_reg):
    p = dirs["root"] / "REPORT.md"
    obs = adata.obs
    scan = adata.uns.get("leiden_resolution_scan", {})

    top5 = (marker_df.sort_values(["cluster", "scores"], ascending=[True, False])
            .groupby("cluster").head(5)
            .groupby("cluster")["names"].apply(lambda s: ", ".join(s)))

    lines = [
        f"# {cfg['sample']} — gene-expression analysis",
        "",
        f"Input: `{_paths(cfg)['matrix'].name}` "
        f"({stats['total_barcodes']:,} barcodes x {adata.raw.n_vars if adata.raw else adata.n_vars:,} genes"
        f", {stats['umi_total']:,.0f} UMIs)",
        f"Tissue: {cfg['tissue']}. Expected cells: ~{stats['expected_cells']:,}.",
        "",
        "## 1. Cell calling",
        "",
        f"- Barcode-rank knee at rank **{stats['knee_rank']:,}** "
        f"(UMI {stats['knee_umi']:,.0f}); inflection at rank {stats['inflection_rank']:,} "
        f"(UMI {stats['inflection_umi']:,.0f}); CellRanger-style ordmag at rank "
        f"{stats['ordmag_rank']:,} (UMI {stats['ordmag_umi']:,.0f}).",
        f"- Called **{stats['n_called']:,} cells** at UMI > {stats['umi_cutoff']:,.0f}.",
        f"- {stats['pct_umi_in_called']:.1f}% of all UMIs fall inside called cells.",
        f"- After QC filtering: **{adata.n_obs:,} cells x {adata.n_vars:,} genes**.",
        "",
        "### Filtering steps",
        "",
        filter_df.to_markdown(index=False),
        "",
        "## 2. QC metrics (post-filter)",
        "",
        qc_tab.to_markdown(index=False),
        "",
        "> % intronic reads is **not** derivable from this matrix — it was built "
        "exon-only (`Exon-only matching (no introns/intergenic)` in the matrix "
        "summary). Run `intronic_fraction_from_bam.py` on the aligned BAM to get it.",
        "",
        "## 3. Clustering",
        "",
        f"- {adata.uns.get('n_hvg', 0):,} highly variable genes; "
        f"{cfg['pipeline']['n_pcs']} PCs; {cfg['pipeline']['n_neighbors']} neighbours.",
        f"- Leiden resolution scan: " +
        ", ".join(f"{r} -> {n} clusters" for r, n in scan.items()) + ".",
        f"- Chosen resolution {cfg['pipeline']['leiden_resolution']}: "
        f"**{obs['leiden'].nunique()} clusters**.",
        "",
        "### Top 5 marker genes per cluster (Wilcoxon)",
        "",
        top5.to_frame("top_markers").to_markdown(),
        "",
        "## 4. Cell types",
        "",
        ct_df.to_markdown(index=False),
        "",
        "## 5. Tentative anatomical placement",
        "",
        region_df.to_markdown(index=False),
        "",
        "## Marker-panel coverage in this matrix",
        "",
        "| panel | genes found / in panel |",
        "|---|---|",
    ]
    for name, (found, tot, _) in {**coverage_ct, **coverage_reg}.items():
        lines.append(f"| {name} | {found}/{tot} |")
    p.write_text("\n".join(lines))
    print(f"    report -> {p}")
    return p


# =============================================================================
# main
# =============================================================================
def main(cfg=CONFIG):
    np.random.seed(cfg["random_seed"])
    sc.settings.verbosity = 1
    dirs = _outdirs(cfg)
    print(f"\n=== {cfg['sample']} — {cfg['tissue']} ===")
    print(f"out_dir: {dirs['root']}\n")

    print("[1] loading matrix")
    adata = load_gene_adata(cfg)

    print("[2] cell calling (barcode rank / knee)")
    called, stats, (ranks, srt) = call_cells(adata, cfg)
    plot_barcode_rank(srt, stats, cfg, dirs)

    print("[3] QC + filtering")
    adata_called = adata[called].copy()
    compute_qc_metrics(adata_called, cfg)
    plot_qc(adata_called, cfg, dirs, tag="called cells (pre-filter)")
    adata_f, filter_df = filter_cells_and_genes(adata_called, cfg)
    compute_qc_metrics(adata_f, cfg)
    plot_qc(adata_f, cfg, dirs, tag="post-filter")
    qc_tab = qc_summary_table(adata_f, cfg)
    qc_tab.to_csv(dirs["tab"] / "qc_metrics_summary.csv", index=False)
    filter_df.to_csv(dirs["tab"] / "filtering_steps.csv", index=False)
    adata_f.obs.to_csv(dirs["tab"] / "per_cell_qc.csv")
    print(qc_tab.to_string(index=False))

    print("[4] standard scanpy pipeline")
    standard_pipeline(adata_f, cfg, dirs)
    plot_umap_overview(adata_f, cfg, dirs)

    print("[5] marker genes")
    marker_df = find_marker_genes(adata_f, cfg, dirs)
    marker_df.to_csv(dirs["tab"] / "cluster_marker_genes.csv", index=False)
    (marker_df.sort_values(["cluster", "scores"], ascending=[True, False])
     .groupby("cluster").head(cfg["annotation"]["n_marker_genes_report"])
     .to_csv(dirs["tab"] / "cluster_marker_genes_top.csv", index=False))

    print("[6] cell type annotation")
    ct_df, ct_z, cov_ct = annotate_cell_types(adata_f, cfg, dirs)
    ct_df.to_csv(dirs["tab"] / "cluster_cell_type_assignment.csv", index=False)
    ct_z.to_csv(dirs["tab"] / "cluster_cell_type_scores_z.csv")
    adata_f.uns["cell_type_scores"].to_csv(
        dirs["tab"] / "cluster_cell_type_scores.csv")
    plot_cell_types(adata_f, ct_z, cfg, dirs)
    plot_celltype_marker_dotplot(adata_f, cfg, dirs)
    plot_composition(adata_f, cfg, dirs)
    print(ct_df[["cluster", "n_cells", "cell_type", "best_score", "margin",
                 "qc_flag"]].to_string(index=False))

    region_df, zreg, cov_reg = (pd.DataFrame(), pd.DataFrame(), {})
    if cfg["spatial"]["enabled"]:
        print("[7] tentative anatomical placement")
        region_df, zreg, cov_reg = place_in_space(adata_f, cfg, dirs)
        region_df.to_csv(dirs["tab"] / "cluster_region_assignment.csv", index=False)
        zreg.to_csv(dirs["tab"] / "cluster_region_scores_z.csv")
        adata_f.uns["region_scores"].to_csv(dirs["tab"] / "cluster_region_scores.csv")
        print(region_df[["cluster", "n_cells", "cell_type", "region_call",
                         "basis", "top_score", "margin"]].to_string(index=False))

    print("[8] writing outputs")
    if cfg["save_h5ad"]:
        h5 = dirs["root"] / f"{cfg['sample']}_filtered_annotated.h5ad"
        adata_f.write(h5)
        print(f"    h5ad -> {h5.name}")
    write_report(adata_f, cfg, dirs, stats, filter_df, qc_tab, ct_df,
                 region_df, marker_df, cov_ct, cov_reg)
    (dirs["root"] / "config_used.json").write_text(json.dumps(cfg, indent=2, default=str))

    print(f"\nDone. {adata_f.n_obs:,} cells x {adata_f.n_vars:,} genes -> {dirs['root']}")
    return adata_f


if __name__ == "__main__":
    main()
