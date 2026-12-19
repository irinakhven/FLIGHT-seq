"""QC-filter the per-sample hybrid joint-chain matrices of the pooled runs (std11 / std13 / std19).

    python prefilter_hybrid.py [group ...] [--sample S ...]

Each pooled run (reads of a sample group pooled -> FlightCollapse 0.6.3 -> hybrid GENCODE v49 +
FlightCollapse splice-chain catalogue -> per-sample UMI-corrected counts) records EVERY barcode.
Cells are called exactly as in hybrid_chain_std13_vs_all19_comparison.ipynb (QC dict there):
    MIN_COUNTS < isoform UMIs < MAX_COUNTS  and  MIN_FEATURES < detected isoforms < MAX_FEATURES
Per sample this writes OUT_ROOT/<group>/filtered/<sample>/
    counts.npz        cells x isoforms (csr, float32), QC cells only, isoforms seen in them
    cells.txt         barcodes (no sample prefix), row order of counts.npz
    isoforms.txt      chain ids, column order of counts.npz
    reason_counts.tsv.gz   per-isoform assignment tiers (all barcodes), for the isoforms kept
    barcode_umis.npy  isoform UMIs of every barcode with >= 10 UMIs (knee / QC plots)
    qc.json           raw barcodes, QC cells, medians
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[3]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import gzip
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

# =============================================================================
# CONFIG
# =============================================================================
FC = f"{_FLIGHTSEQ_DATA}/flightcollapse_dev"
GROUPS = {   # group -> (hybrid run root, sample manifest)
    "std13": (f"{FC}/organoid_pooled_std13_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial_refined3p_v2",
              f"{FC}/organoid_pooled_std13_063/samples.tsv"),
    "std19": (f"{FC}/organoid_pooled_all19_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial",
              f"{FC}/organoid_pooled_all19_063/samples.tsv"),
    "std11": (f"{FC}/organoid_pooled_tc11_063/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial",
              f"{FC}/organoid_pooled_tc11_063/samples.tsv"),
}
OUT_ROOT = f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled"
QC = dict(MIN_COUNTS=500, MAX_COUNTS=50_000, MIN_FEATURES=200, MAX_FEATURES=10_000)   # notebook QC
CHUNK = 5_000_000
MIN_BARCODE_UMIS_SAVED = 10
# =============================================================================


def sample_files(root, s):
    d = os.path.join(root, "samples", s)
    return dict(mtx=f"{d}/{s}_joint_umi_corrected_isoform_matrix.mtx", cells=f"{d}/{s}_joint_cells.txt",
                isoforms=f"{d}/{s}_joint_isoforms.txt", reason=f"{d}/{s}_joint_isoform_reason_counts.tsv")


def mtx_header(path):
    n = 0
    with open(path) as fh:
        for line in fh:
            n += 1
            if not line.startswith("%"):
                return n, tuple(int(x) for x in line.split())


def filter_sample(group, s, files, out):
    t0 = time.time()
    hl, (n_iso, n_cell, nnz) = mtx_header(files["mtx"])
    cells = pd.read_csv(files["cells"], header=None, dtype=str)[0].to_numpy()
    isos = pd.read_csv(files["isoforms"], header=None, dtype=str)[0].to_numpy()
    assert len(cells) == n_cell and len(isos) == n_iso, f"{s}: header {n_iso}x{n_cell} vs lists"
    rows, cols, vals = [], [], []
    for ch in pd.read_csv(files["mtx"], sep=" ", header=None, skiprows=hl, names=["f", "c", "v"],
                          dtype={"f": np.int32, "c": np.int32, "v": np.int32}, chunksize=CHUNK):
        rows.append(ch["c"].to_numpy() - 1)            # features x cells on disk
        cols.append(ch["f"].to_numpy() - 1)
        vals.append(ch["v"].to_numpy())
    r, c, v = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
    assert len(r) == nnz, f"{s}: read {len(r)} entries, header says {nnz}"
    umis = np.bincount(r, weights=v, minlength=n_cell)
    niso = np.bincount(r, minlength=n_cell)
    keep = ((umis > QC["MIN_COUNTS"]) & (umis < QC["MAX_COUNTS"])
            & (niso > QC["MIN_FEATURES"]) & (niso < QC["MAX_FEATURES"]))
    rmap = np.full(n_cell, -1, np.int64)
    rmap[keep] = np.arange(keep.sum())
    m = rmap[r] >= 0
    X = sp.csr_matrix((v[m].astype(np.float32), (rmap[r[m]], c[m])), shape=(int(keep.sum()), n_iso))
    X.sum_duplicates()
    used = np.flatnonzero(np.asarray((X > 0).sum(0)).ravel() > 0)
    X = X[:, used].tocsr()
    os.makedirs(out, exist_ok=True)
    sp.save_npz(os.path.join(out, "counts.npz"), X, compressed=True)
    pd.Series(cells[keep]).to_csv(os.path.join(out, "cells.txt"), index=False, header=False)
    pd.Series(isos[used]).to_csv(os.path.join(out, "isoforms.txt"), index=False, header=False)
    if os.path.exists(files["reason"]):
        rc = pd.read_csv(files["reason"], sep="\t", index_col=0)
        rc.reindex(isos[used]).fillna(0).astype(int).to_csv(os.path.join(out, "reason_counts.tsv.gz"), sep="\t")
    np.save(os.path.join(out, "barcode_umis.npy"),
            np.sort(umis[umis >= MIN_BARCODE_UMIS_SAVED]).astype(np.int32)[::-1])
    qc = dict(group=group, sample=s, raw_barcodes=int(n_cell), qc_cells=int(keep.sum()),
              isoforms_in_matrix=int(n_iso), isoforms_in_qc_cells=int(len(used)),
              umis_all_barcodes=int(umis.sum()), umis_in_qc_cells=int(umis[keep].sum()),
              median_umis=float(np.median(umis[keep])), median_isoforms=float(np.median(niso[keep])),
              qc=QC, seconds=round(time.time() - t0, 1))
    json.dump(qc, open(os.path.join(out, "qc.json"), "w"), indent=1)
    print(f"{group}/{s}: {qc['qc_cells']} of {n_cell} barcodes, median {qc['median_umis']:.0f} UMIs / "
          f"{qc['median_isoforms']:.0f} isoforms, {len(used)} isoforms ({qc['seconds']}s)", flush=True)
    return qc


def main(argv):
    groups = [a for a in argv if a in GROUPS] or list(GROUPS)
    only = argv[argv.index("--sample") + 1:] if "--sample" in argv else None
    for g in groups:
        root, manifest = GROUPS[g]
        samples = pd.read_csv(manifest, sep="\t")["sample"].tolist()
        for s in samples:
            if only and s not in only:
                continue
            out = os.path.join(OUT_ROOT, g, "filtered", s)
            if os.path.exists(os.path.join(out, "qc.json")):
                print(f"{g}/{s}: done"); continue
            filter_sample(g, s, sample_files(root, s), out)


if __name__ == "__main__":
    main(sys.argv[1:])
