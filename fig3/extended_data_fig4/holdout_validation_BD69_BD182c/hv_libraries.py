#!/usr/bin/env python3
"""Stage `libraries`: the same cell QC and pseudobulk for the 19 in-sample libraries and the hold-outs.

For every library (per-sample matrix of the all19 build, or the hold-out matrix from the `count` stage):
  * cell QC exactly as flight_atlas/build.py: UMIs in (500, 50000) and detected chains in (200, 10000)
  * pseudobulk over QC cells: UMIs and n_cells per splice chain
  * the counter's read-assignment report
Writes to libraries/:
  library_qc.tsv               barcodes, QC cells, median UMIs/chains per QC cell, total QC UMIs
  pseudobulk.tsv.gz            library, chain, umi, n_cells (QC cells only)
  assignment.tsv               library x assignment metric (reads, % of admitted)
  chain_annotation.tsv.gz      union of the counters' isoform metadata (source, category, gene ...)
  holdout_<S>_qc_counts.npz    hold-out QC cells x chains (sparse) + barcodes + chain ids, for `project`
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hv_config import CONFIG, PATHS  # noqa: E402

META_COLS = ["transcript_id", "associated_gene", "gene_id", "transcript_type", "exons", "source",
             "structural_category", "novelty_class", "subcategory"]


def read_mtx(path, chunksize=5_000_000):
    """Counter output (isoforms x cells, 1-based MatrixMarket) -> CSR cells x isoforms (int32)."""
    with open(path) as fh:
        for n_header, line in enumerate(fh, 1):
            if not line.startswith("%"):
                n_iso, n_cell, n_nnz = map(int, line.split())
                break
    rows, cols, vals = [], [], []
    for part in pd.read_csv(path, skiprows=n_header, sep=r"\s+", names=["i", "c", "v"],
                            dtype={"i": np.int32, "c": np.int32, "v": np.int32}, chunksize=chunksize):
        rows.append(part.c.to_numpy() - 1)
        cols.append(part.i.to_numpy() - 1)
        vals.append(part.v.to_numpy())
    m = sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(n_cell, n_iso), dtype=np.int32)
    if m.nnz != n_nnz:
        m.sum_duplicates()
        if m.nnz != n_nnz:
            raise ValueError(f"{path}: {m.nnz} entries read, header says {n_nnz}")
    return m


def qc_mask(m, qc):
    tot = np.asarray(m.sum(axis=1)).ravel()
    det = np.diff(m.indptr)
    keep = (tot > qc["min_umis"]) & (tot < qc["max_umis"]) & (det > qc["min_chains"]) & (det < qc["max_chains"])
    return keep, tot, det


def library_table():
    """All libraries: in-sample from the all19 manifest, hold-outs from CONFIG."""
    man = pd.read_csv(CONFIG["IN_SAMPLES_TSV"], sep="\t", dtype=str)
    rows = []
    for _, r in man.iterrows():
        rows.append(dict(library=r["sample"], role="in_sample", age_week=float(r["age_week"]), stage=r["stage"],
                         organoid_batch=r.get("organoid_batch", ""), condition=r.get("condition", ""),
                         prefix=f"{CONFIG['MATRIX_ROOT']}/samples/{r['sample']}/{r['sample']}_joint"))
    for s, h in CONFIG["HOLDOUTS"].items():
        rows.append(dict(library=s, role="holdout", age_week=np.nan if h["age_week"] is None else float(h["age_week"]),
                         stage=h["stage"], organoid_batch=h["organoid_batch"], condition=h["condition"],
                         prefix=f"{PATHS['samples']}/{s}/{s}_joint"))
    t = pd.DataFrame(rows)
    t["independent"] = ~t.library.isin(CONFIG["NOT_INDEPENDENT"])
    return t


def read_assignment(prefix):
    a = pd.read_csv(f"{prefix}_assignment_report.tsv", sep="\t")
    return a.set_index("metric")[["reads", "pct_of_admitted"]]


def main():
    os.makedirs(PATHS["libs"], exist_ok=True)
    libs = library_table()
    missing = [p for p in libs.prefix if not os.path.exists(f"{p}_umi_corrected_isoform_matrix.mtx")]
    if missing:
        raise SystemExit("missing matrices (run `count` first for hold-outs):\n" + "\n".join(missing))
    pb_path = f"{PATHS['libs']}/pseudobulk.tsv.gz"
    qc_rows, asg, metas = [], [], []
    with __import__("gzip").open(pb_path + ".partial", "wt") as pb:
        pb.write("library\tchain\tumi\tn_cells\n")
        for _, L in libs.iterrows():
            print(f"[libraries] {L.library}", flush=True)
            m = read_mtx(f"{L.prefix}_umi_corrected_isoform_matrix.mtx")
            chains = pd.read_csv(f"{L.prefix}_isoforms.txt", header=None)[0].astype(str).to_numpy()
            cells = pd.read_csv(f"{L.prefix}_cells.txt", header=None)[0].astype(str).to_numpy()
            keep, tot, det = qc_mask(m, CONFIG["QC"])
            q = m[keep]
            umi = np.asarray(q.sum(axis=0)).ravel()
            nc = np.diff(q.tocsc().indptr)
            nz = umi > 0
            pd.DataFrame(dict(library=L.library, chain=chains[nz], umi=umi[nz], n_cells=nc[nz])).to_csv(
                pb, sep="\t", header=False, index=False)
            qc_rows.append(dict(library=L.library, role=L.role, barcodes=m.shape[0], qc_cells=int(keep.sum()),
                                qc_umis=int(umi.sum()), median_umis=float(np.median(tot[keep])) if keep.any() else 0,
                                median_chains=float(np.median(det[keep])) if keep.any() else 0,
                                chains_detected=int(nz.sum())))
            if L.role == "holdout":
                sparse.save_npz(f"{PATHS['libs']}/holdout_{L.library}_qc_counts.npz", q.tocsr())
                np.save(f"{PATHS['libs']}/holdout_{L.library}_barcodes.npy", cells[keep])
                np.save(f"{PATHS['libs']}/holdout_{L.library}_chains.npy", chains)
            a = read_assignment(L.prefix)
            asg.append(a.reads.rename(L.library))
            meta = pd.read_csv(f"{L.prefix}_isoform_metadata.txt", sep="\t", usecols=lambda c: c in META_COLS,
                               dtype=str)
            metas.append(meta)
    os.replace(pb_path + ".partial", pb_path)
    qc = libs.drop(columns="prefix").merge(pd.DataFrame(qc_rows), on=["library", "role"])
    qc.to_csv(f"{PATHS['libs']}/library_qc.tsv", sep="\t", index=False)
    a = pd.concat(asg, axis=1).T
    a.index.name = "library"
    pct = a.div(a["admitted"], axis=0).mul(100).add_prefix("pct_")
    pd.concat([a, pct], axis=1).to_csv(f"{PATHS['libs']}/assignment.tsv", sep="\t")
    ann = pd.concat(metas).drop_duplicates("transcript_id").rename(columns={"transcript_id": "chain"})
    ann.to_csv(f"{PATHS['libs']}/chain_annotation.tsv.gz", sep="\t", index=False)
    print(qc[["library", "role", "barcodes", "qc_cells", "median_umis", "chains_detected"]].to_string(index=False))
    print(f"[libraries] done -> {PATHS['libs']}")


if __name__ == "__main__":
    main()
