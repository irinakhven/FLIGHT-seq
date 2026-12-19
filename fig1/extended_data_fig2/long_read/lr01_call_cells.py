#!/usr/bin/env python3
"""
lr01_call_cells.py — per-sample cell calling for the FLIGHT-seq long-read
gene + GENCODE-isoform matrices.

The long-read matrix builder records every barcode it sees (150-300k per
sample), so the matrices have to be reduced to the real cells before any joint
analysis. Per sample:

  1. barcode-rank curve on gene-matrix UMIs; the cell/background boundary is
     the steepest descent of the smoothed log-log curve (the "cliff"), searched
     inside KNEE_SEARCH_RANKS. A per-sample UMI cut in MANUAL_UMI_CUT wins.
  2. bd_retorg QC thresholds on the barcodes above the cut
     (200-10k genes, 300-50k UMI, <=25 % MT).
  3. scrublet (scanpy.pp.scrublet) on the survivors; predicted doublets dropped
     when REMOVE_DOUBLETS.
  4. the GENCODE isoform matrix is aligned to the same barcodes.

Writes OUT_DIR/cells/<S>_gene.h5ad and <S>_iso.h5ad (raw counts, filtered cells),
OUT_DIR/qc/<S>_knee.png and OUT_DIR/qc/cell_calling_summary.csv.

    python lr01_call_cells.py              # every sample in SAMPLES not yet done
    python lr01_call_cells.py BD132 BD67   # a subset
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import sys
import json
import numpy as np
import pandas as pd
import scipy.sparse as sp

# =============================================================================
# CONFIG
# =============================================================================
MATRIX_ROOTS = {
    "oranoids": f"{_FLIGHTSEQ_DATA}/oranoids_matrices/{{s}}",
    "minimap2": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_merged_20261007/samples/{{s}}/matrices",
}
# sample -> (matrix root key, short-read sample id in sample_metadata.csv)
SAMPLES = {
    "BD14":   ("oranoids", "BD_14"),
    "BD45":   ("oranoids", "BD_45"),
    "BD46":   ("oranoids", "BD_46"),
    "BD67":   ("oranoids", "BD_67"),
    "BD70":   ("oranoids", "BD_70"),
    "BD166b": ("oranoids", "BD_166b"),
    "BD174a": ("oranoids", "BD_174a"),
    "BD176c": ("oranoids", "BD_176c"),
    "BD178b": ("oranoids", "BD_178b"),
    "BD117c": ("minimap2", "BD_117c"),
    "BD132":  ("minimap2", "BD_132"),
    "BD154":  ("minimap2", "BD_154"),
    "BD180c": ("minimap2", "BD_180c"),
}
ISOFORM_ARM = "gencode"
OUT_DIR = os.environ.get("LR_OUT", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_embedding_explorer")
# optional: remap data/... to a local copy (used when staged elsewhere)
PATH_REMAP = json.loads(os.environ.get("LR_PATH_REMAP", "{}"))
OVERWRITE = os.environ.get("LR_OVERWRITE", "0") == "1"

# --- cell calling
KNEE_SEARCH_RANKS = (300, 20000)   # where the cliff may sit
KNEE_MIN_UMI = 200                 # ...and only where the curve is above this many UMIs;
                                   # keeps the search off the second (ambient-end) cliff
KNEE_SMOOTH_POINTS = 400           # log-spaced grid for the smoothed curve
KNEE_SMOOTH_WIDTH = 9              # moving-average width on that grid
MANUAL_UMI_CUT = {}                # e.g. {"BD154": 2500} overrides the knee
EXPECTED_CELLS = (1500, 3500)      # only used to flag samples for review

# --- QC (identical to bd_retorg.config)
MIN_GENES, MAX_GENES = 200, 10000
MIN_COUNTS, MAX_COUNTS = 300, 50000
MAX_PCT_MT = 25

# --- doublets
RUN_SCRUBLET = True
REMOVE_DOUBLETS = True
SCRUBLET_RATE = 0.06               # ~3k cells loaded on BD Rhapsody
SEED = 0

ISO_META_COLS = ["transcript_id", "transcript_name", "associated_gene", "gene_id",
                 "transcript_type", "mane_select", "ensembl_canonical", "length", "exons"]


# =============================================================================
def remap(p):
    for a, b in PATH_REMAP.items():
        if p.startswith(a):
            return b + p[len(a):]
    return p


def paths(s):
    root = remap(MATRIX_ROOTS[SAMPLES[s][0]].format(s=s))
    g, i, a = os.path.join(root, "gene"), os.path.join(root, ISOFORM_ARM), ISOFORM_ARM
    return dict(gene_mtx=f"{g}/{s}_gene_umi_corrected_matrix.mtx",
                genes=f"{g}/{s}_gene_genes.txt", gene_cells=f"{g}/{s}_gene_cells.txt",
                iso_mtx=f"{i}/{s}_{a}_umi_corrected_isoform_matrix.mtx",
                isoforms=f"{i}/{s}_{a}_isoforms.txt", iso_cells=f"{i}/{s}_{a}_cells.txt",
                iso_meta=f"{i}/{s}_{a}_isoform_metadata.txt")


def read_lines(p):
    with open(p) as fh:
        return [l.rstrip("\n") for l in fh if l.strip()]


def read_mtx_cells_by_features(p):
    """features x cells .mtx -> cells x features CSR float32."""
    try:
        import fast_matrix_market as fmm
        m = fmm.mmread(p)
    except ImportError:
        import scipy.io
        m = scipy.io.mmread(p)
    return sp.csr_matrix(m.T, dtype=np.float32)


def find_knee(totals):
    """Steepest descent of the smoothed log10(UMI) vs log10(rank) curve.

    Returns (umi_cut, rank_at_cut, curve) where curve carries the smoothed grid
    for plotting. The cut is the UMI value at the steepest point; barcodes at or
    above it are called cells.
    """
    t = np.sort(totals[totals > 0])[::-1]
    ranks = np.arange(1, len(t) + 1)
    lo, hi = KNEE_SEARCH_RANKS
    hi = min(hi, len(t) - 1)
    grid = np.unique(np.round(np.logspace(0, np.log10(len(t)), KNEE_SMOOTH_POINTS)).astype(int))
    y = np.log10(t[grid - 1])
    x = np.log10(grid)
    k = KNEE_SMOOTH_WIDTH
    ys = np.convolve(np.pad(y, k // 2, mode="edge"), np.ones(k) / k, mode="valid")
    dy = np.gradient(ys, x)
    win = (grid >= lo) & (grid <= hi) & (10 ** ys >= KNEE_MIN_UMI)
    j = np.flatnonzero(win)[np.argmin(dy[win])]
    rank_cut = int(grid[j])
    umi_cut = float(t[rank_cut - 1])
    return umi_cut, rank_cut, dict(rank=grid, umi=10 ** ys, slope=dy, sorted=t)


def plot_knee(s, curve, umi_cut, n_called, n_final, out_png, qc_note=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = curve["sorted"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].loglog(np.arange(1, len(t) + 1), t, color="#2a78d6", lw=1.2)
    ax[0].axhline(umi_cut, color="#e34948", ls="--", lw=1,
                  label=f"cut {umi_cut:,.0f} UMI -> {n_called:,} barcodes")
    ax[0].axhline(MIN_COUNTS, color="#8a8985", ls=":", lw=1, label=f"QC min {MIN_COUNTS} UMI")
    ax[0].axvspan(*KNEE_SEARCH_RANKS, color="#eeeeee", zorder=0)
    ax[0].set_xlabel("barcode rank"); ax[0].set_ylabel("gene UMIs")
    ax[0].set_title(f"{s}: barcode-rank curve"); ax[0].legend(fontsize=8, frameon=False)
    r = curve["rank"]
    ax[1].semilogx(r, curve["slope"], color="#52514e", lw=1)
    ax[1].axvline(n_called, color="#e34948", ls="--", lw=1)
    ax[1].set_xlabel("barcode rank"); ax[1].set_ylabel("d log UMI / d log rank (smoothed)")
    ax[1].set_title(f"final after QC + doublets: {n_final:,} cells {qc_note}", fontsize=10)
    for a in ax:
        for sp_ in ("top", "right"):
            a.spines[sp_].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_png, dpi=130)
    plt.close(fig)


def process(s):
    import anndata as ad
    import scanpy as sc

    fg = os.path.join(OUT_DIR, "cells", f"{s}_gene.h5ad")
    fi = os.path.join(OUT_DIR, "cells", f"{s}_iso.h5ad")
    if not OVERWRITE and os.path.exists(fg) and os.path.exists(fi):
        print(f"{s}: done already")
        return ad.read_h5ad(fg, backed="r").uns["qc"]
    p = paths(s)

    G = read_mtx_cells_by_features(p["gene_mtx"])
    genes = read_lines(p["genes"])
    cells = np.array(read_lines(p["gene_cells"]))
    assert G.shape == (len(cells), len(genes)), f"{s}: gene shape {G.shape}"
    tot = np.asarray(G.sum(1)).ravel()

    if s in MANUAL_UMI_CUT:
        umi_cut, curve = float(MANUAL_UMI_CUT[s]), find_knee(tot)[2]
        how = "manual"
    else:
        umi_cut, _, curve = find_knee(tot)
        how = "knee"
    called = tot >= umi_cut
    n_called = int(called.sum())

    G = G[called]
    cells = cells[called]
    a = ad.AnnData(G, obs=pd.DataFrame(index=pd.Index(cells, name="barcode")),
                   var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    a.var_names_make_unique()
    a.var["mt"] = a.var_names.str.startswith("MT-")
    a.var["ribo"] = a.var_names.str.startswith(("RPL", "RPS"))
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt", "ribo"], percent_top=None,
                               log1p=False, inplace=True)
    a.obs["n_genes"] = a.obs["n_genes_by_counts"].astype(int)
    a.obs["pct_mt"] = a.obs["pct_counts_mt"].astype(np.float32)
    a.obs["pct_ribo"] = a.obs["pct_counts_ribo"].astype(np.float32)
    a.obs = a.obs[["n_genes", "total_counts", "pct_mt", "pct_ribo"]]
    qc_ok = ((a.obs.total_counts >= MIN_COUNTS) & (a.obs.total_counts <= MAX_COUNTS)
             & (a.obs.n_genes >= MIN_GENES) & (a.obs.n_genes <= MAX_GENES)
             & (a.obs.pct_mt <= MAX_PCT_MT)).to_numpy()
    fails = dict(
        fail_low_genes=int((a.obs.n_genes < MIN_GENES).sum()),
        fail_high_genes=int((a.obs.n_genes > MAX_GENES).sum()),
        fail_high_counts=int((a.obs.total_counts > MAX_COUNTS).sum()),
        fail_mt=int((a.obs.pct_mt > MAX_PCT_MT).sum()))
    a = a[qc_ok].copy()
    n_qc = a.n_obs

    a.obs["doublet_score"] = np.nan
    a.obs["predicted_doublet"] = False
    if RUN_SCRUBLET and a.n_obs > 200:
        try:
            sc.pp.scrublet(a, expected_doublet_rate=SCRUBLET_RATE, random_state=SEED)
        except Exception as exc:
            print(f"  ! {s}: scrublet failed ({exc})")
    n_dbl = int(a.obs["predicted_doublet"].sum())
    if REMOVE_DOUBLETS:
        a = a[~a.obs["predicted_doublet"].to_numpy()].copy()
    a.obs["predicted_doublet"] = a.obs["predicted_doublet"].astype(bool)
    keep_cells = a.obs_names.to_numpy()

    # ---- isoform matrix aligned to the same barcodes
    I = read_mtx_cells_by_features(p["iso_mtx"])
    iso_ids = read_lines(p["isoforms"])
    iso_cells = read_lines(p["iso_cells"])
    assert I.shape == (len(iso_cells), len(iso_ids)), f"{s}: isoform shape {I.shape}"
    idx = pd.Index(iso_cells).get_indexer(keep_cells)
    found = idx >= 0
    sel = sp.csr_matrix((np.ones(found.sum(), np.float32),
                         (np.flatnonzero(found), idx[found])),
                        shape=(len(keep_cells), I.shape[0]))
    I = (sel @ I).tocsr()
    detected = np.asarray((I > 0).sum(0)).ravel() > 0
    I = I[:, detected]
    iso_ids = np.array(iso_ids)[detected]
    meta = pd.read_csv(p["iso_meta"], sep="\t", usecols=lambda c: c in ISO_META_COLS,
                       dtype=str).drop_duplicates("transcript_id").set_index("transcript_id")
    var = meta.reindex(iso_ids)
    var.index.name = "transcript_id"
    ai = ad.AnnData(I, obs=pd.DataFrame(index=pd.Index(keep_cells, name="barcode")), var=var)
    a.obs["iso_counts"] = np.asarray(I.sum(1)).ravel()
    a.obs["n_isoforms"] = np.asarray((I > 0).sum(1)).ravel()
    ai.obs = a.obs.copy()

    # keep only genes seen in the called cells
    a = a[:, np.asarray((a.X > 0).sum(0)).ravel() > 0].copy()

    qc = dict(sample=s, sr_sample=SAMPLES[s][1], source=SAMPLES[s][0],
              barcodes=int(len(tot)), cut_method=how, umi_cut=round(umi_cut, 1),
              barcodes_above_cut=n_called, **fails, after_qc=int(n_qc),
              predicted_doublets=n_dbl, cells=int(a.n_obs),
              cells_missing_in_isoform_matrix=int((~found).sum()),
              frac_umi_in_cells=float(a.obs.total_counts.sum() / tot.sum()),
              median_gene_umi=float(a.obs.total_counts.median()),
              median_genes=float(a.obs.n_genes.median()),
              median_iso_umi=float(a.obs.iso_counts.median()),
              median_isoforms=float(a.obs.n_isoforms.median()),
              median_pct_mt=float(a.obs.pct_mt.median()),
              n_genes_detected=int(a.n_vars), n_isoforms_detected=int(ai.n_vars))
    lo, hi = EXPECTED_CELLS
    qc["flag"] = "" if lo <= qc["cells"] <= hi else "outside expected range - review knee"
    a.uns["qc"] = qc
    ai.uns["qc"] = qc
    os.makedirs(os.path.dirname(fg), exist_ok=True)
    a.write_h5ad(fg, compression="gzip")
    ai.write_h5ad(fi, compression="gzip")
    os.makedirs(os.path.join(OUT_DIR, "qc"), exist_ok=True)
    plot_knee(s, curve, umi_cut, n_called, qc["cells"],
              os.path.join(OUT_DIR, "qc", f"{s}_knee.png"))
    pd.Series(curve["sorted"][:20000]).to_csv(
        os.path.join(OUT_DIR, "qc", f"{s}_top20k_umi.csv.gz"), index=False, header=["umi"])
    print(f"{s}: {len(tot):,} barcodes -> cut {umi_cut:,.0f} UMI ({how}) -> {n_called:,} "
          f"-> QC {n_qc:,} -> doublets -{n_dbl} -> {qc['cells']:,} cells; median "
          f"{qc['median_gene_umi']:.0f} gene UMI, {qc['median_genes']:.0f} genes, "
          f"{qc['median_iso_umi']:.0f} isoform UMI {qc['flag']}")
    return qc


def write_summary():
    import anndata as ad
    rows = []
    for s in SAMPLES:
        f = os.path.join(OUT_DIR, "cells", f"{s}_gene.h5ad")
        if os.path.exists(f):
            rows.append(dict(ad.read_h5ad(f, backed="r").uns["qc"]))
    if rows:
        df = pd.DataFrame(rows)
        df.to_csv(os.path.join(OUT_DIR, "qc", "cell_calling_summary.csv"), index=False)
        return df


if __name__ == "__main__":
    todo = sys.argv[1:] or list(SAMPLES)
    for s in todo:
        process(s)
    write_summary()
