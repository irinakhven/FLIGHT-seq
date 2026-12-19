"""
sclr.splicing
=============

Thin convenience layer over the external ``sc_alternative_splicing_analysis``
module (the ``SingleCellASAnalyzer`` / ``run_complete_analysis`` you already
have on your path). This module does **not** reimplement that analyzer; it just

* loads / saves the pickled analyzer,
* records whether a dataset is hybrid so the right GTF(s) get passed to the
  per-event plotting functions.

The actual ``plot_as_event_with_isoforms`` / ``analyze_top_differential_events``
functions are large and depend on the analyzer's internals; keep using the ones
from your notebook (or move them here later). The helpers below remove the
boilerplate around them.
"""

from __future__ import annotations

import pickle
from typing import Optional

import scanpy as sc

from .io import is_hybrid


def load_analyzer(path: str):
    """Unpickle a previously saved ``SingleCellASAnalyzer``."""
    with open(path, "rb") as fh:
        return pickle.load(fh)


def save_analyzer(analyzer, path: str) -> None:
    """Pickle an analyzer to disk."""
    with open(path, "wb") as fh:
        pickle.dump(analyzer, fh)


def run_analysis(adata_iso: sc.AnnData, *, cluster_key: str = "leiden",
                 cache_path: Optional[str] = None, **kwargs):
    """Run the external analyzer, optionally caching the result.

    If ``cache_path`` exists it is loaded instead of recomputing. Requires the
    external module to be importable.
    """
    import os
    if cache_path and os.path.exists(cache_path):
        print(f"Loading cached analyzer from {cache_path}")
        return load_analyzer(cache_path)

    from sc_alternative_splicing_analysis import run_complete_analysis
    analyzer = run_complete_analysis(adata_iso, cluster_key=cluster_key, **kwargs)
    if cache_path:
        save_analyzer(analyzer, cache_path)
    return analyzer


def gtf_kwargs_for(adata_iso: sc.AnnData, *, gencode_gtf: str,
                   pigeon_gtf: Optional[str] = None) -> dict:
    """Return the right GTF keyword(s) for the per-event plotters.

    Hybrid datasets need both ``pigeon_gtf`` and ``gencode_gtf``; GENCODE-only
    datasets just need ``gencode_gtf``. Spreads the result into your plotting
    call, e.g. ``plot_as_event_with_isoforms(..., **gtf_kwargs_for(adata, ...))``.
    """
    if is_hybrid(adata_iso):
        if pigeon_gtf is None:
            raise ValueError("Hybrid dataset requires pigeon_gtf as well.")
        return {"pigeon_gtf": pigeon_gtf, "gencode_gtf": gencode_gtf}
    return {"gencode_gtf": gencode_gtf}
