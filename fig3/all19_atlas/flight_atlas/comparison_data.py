"""Inputs and independent gene embedding for the restored all19 comparison plots."""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import os
from pathlib import Path
import sys

import anndata as ad
import numpy as np
import pandas as pd

from .build import ATLAS_FILE, EMBEDDING, RELEASE, seeded_embedding
from .markers import gene_counts


GENE_ATLAS = RELEASE / "all19_gene_atlas.h5ad"
GENE_HVGS = 3000
ORIGINAL_NOTEBOOK = Path(f"{_FLIGHTSEQ_DATA}/hybrid_chain_std13_vs_all19_comparison.ipynb")
PLOT_MODULES = Path(__file__).resolve().parents[2] / "isoform_markers_atlas_compare"


def original_plot_paths():
    """Use the archived plotting modules bundled alongside the atlas notebooks."""
    if str(PLOT_MODULES) not in sys.path:
        sys.path.insert(0, str(PLOT_MODULES))


def load_layers(iso=None, path=GENE_ATLAS, rebuild=False):
    """Build/load gene counts on the released cells, with an independent UMAP."""
    iso = ad.read_h5ad(ATLAS_FILE) if iso is None else iso
    iso.obs["week_true"] = pd.to_numeric(iso.obs["week"], errors="raise")
    if rebuild or not path.is_file():
        counts, genes = gene_counts(iso)
        assert np.array_equal(np.asarray(counts.sum(1)).ravel(), iso.obs.total_counts_retained)
        gobs = iso.obs[["sample", "barcode", "week", "week_true", "group", "batch", "chemistry",
                         "cell_type", "in_std13", "chemistry_exact_std", "independent_library"]].copy()
        print(f"Fitting gene embedding on {len(gobs):,} cells and {len(genes):,} aggregated genes", flush=True)
        gene = seeded_embedding(counts, gobs, pd.DataFrame(index=genes), hvg_limit=GENE_HVGS)
        # The figures need coordinates, cluster labels and counts; avoid shipping graphs.
        gene.obsp.clear()
        gene.uns.pop("neighbors", None)
        gene.uns["all19_gene_embedding"] = {
            **EMBEDDING, "n_hvg": GENE_HVGS, "expression_source": "sum of retained all19 splice-chain UMIs",
            "iso_atlas": str(ATLAS_FILE),
        }
        path.parent.mkdir(parents=True, exist_ok=True)
        partial = path.with_suffix(".partial.h5ad")
        gene.write_h5ad(partial)
        partial.replace(path)
    else:
        gene = ad.read_h5ad(path)
    if not gene.obs_names.equals(iso.obs_names):
        raise ValueError("The all19 gene and splice-chain layers disagree on cell IDs or order")
    if np.array_equal(gene.obsm["X_umap_integrated"], iso.obsm["X_umap_integrated"]):
        raise ValueError("Expected distinct fitted gene and splice-chain coordinates")
    gene.obs["cell_type"] = iso.obs["cell_type"].copy()
    return gene, iso
