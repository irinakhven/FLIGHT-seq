"""
nova01_counts.py
================
Step 1 (all19 splice-chain atlas): one streaming pass over the raw chain x cell matrix,
restricted to the QC'd atlas cells (release/final_cell_annotations.tsv.gz, 51,923 cells),
keeping ALL chains (the atlas itself drops chains seen in < 20 cells, which removes many
novel chains).

Outputs (OUT_DIR):
  pb_lib_celltype.npz        sparse (library|cell_type groups x chains) UMI sums
  pb_lib_celltype_groups.tsv group, sample, cell_type, n_cells
  pb_lib_cells.npz           sparse (library x chains) number of atlas cells with >= 1 UMI
  pb_lib_cells_ge2.npz       sparse (library x chains) number of atlas cells with >= 2 UMIs
  chains.tsv.gz              chain index (matrix order) with source, category, gene and class
  cell_class_umis.tsv.gz     per atlas cell: UMIs by chain class (gencode/shared/fc_NIC/fc_NNC/...)
  counts_summary.json
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
from pathlib import Path

ROOT = Path(os.environ.get("ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"))
MATRIX_ROOT = ROOT / "hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial"
MATRIX_NAME = "organoids_pooled_3endfilt_stagefilt_splice_chains_fsm_ism_partial_joint"
ATLAS_DIR = Path(os.environ.get("ATLAS_DIR", f"{_FLIGHTSEQ_DATA}/all19_atlas"))
# ============================== CONFIG ======================================
CONFIG = {
    "MTX": MATRIX_ROOT / f"matrix/{MATRIX_NAME}_umi_corrected_isoform_matrix.mtx",
    "CELLS_TXT": MATRIX_ROOT / f"matrix/{MATRIX_NAME}_cells.txt",
    "ISOFORMS_TXT": MATRIX_ROOT / f"matrix/{MATRIX_NAME}_isoforms.txt",
    "ISO_META": MATRIX_ROOT / f"matrix/{MATRIX_NAME}_isoform_metadata.txt",
    "CELL_ANNOT": ATLAS_DIR / "release/final_cell_annotations.tsv.gz",
    "CELLTYPE_KEY": "cell_type",          # reviewed labels (= analysis_cell_type)
    "CHUNK": 5_000_000,
    "OUT_DIR": Path(os.environ.get("OUT_DIR", ROOT / "novel_isoforms_all19")),
}
# ============================================================================

import json
import time

import numpy as np
import pandas as pd
from scipy import sparse

CLASSES = ["gencode", "shared", "fc_NIC", "fc_NNC", "fc_ISM", "fc_FSM", "fc_fusion", "fc_other"]
CAT2 = {"novel_in_catalog": "fc_NIC", "novel_not_in_catalog": "fc_NNC", "incomplete-splice_match": "fc_ISM",
        "full-splice_match": "fc_FSM", "fusion": "fc_fusion"}


def chain_table(cfg):
    ids = pd.read_csv(cfg["ISOFORMS_TXT"], header=None)[0].astype(str)
    meta = pd.read_csv(cfg["ISO_META"], sep="\t", low_memory=False,
                       usecols=["transcript_id", "associated_gene", "gene_id", "chrom", "strand", "exons",
                                "source", "structural_category", "subcategory", "associated_transcript"])
    meta = meta.set_index("transcript_id").reindex(ids)
    meta.index.name = "chain_id"
    src = meta["source"].fillna("unknown").astype(str)
    cls = np.where(src == "flightcollapse", meta["structural_category"].map(CAT2).fillna("fc_other"), src)
    cls = np.where(np.isin(cls, CLASSES), cls, "fc_other")
    meta["chain_class"] = cls
    meta["gene_key"] = meta["gene_id"].astype(str).str.split(".").str[0]
    return meta.reset_index()


def main(cfg=CONFIG):
    out = cfg["OUT_DIR"]; out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    chains = chain_table(cfg)
    chains.to_csv(out / "chains.tsv.gz", sep="\t", index=False)
    cls_idx = pd.Index(CLASSES).get_indexer(chains["chain_class"]).astype(np.int64)
    print(f"{len(chains):,} chains; classes: {chains.chain_class.value_counts().to_dict()}", flush=True)

    ann = pd.read_csv(cfg["CELL_ANNOT"], sep="\t", index_col=0, low_memory=False)
    ann.index = ann.index.astype(str)
    cells = pd.read_csv(cfg["CELLS_TXT"], header=None)[0].astype(str)
    pos = pd.Index(ann.index).get_indexer(cells)               # matrix cell -> atlas row (-1 = not in atlas)
    found = (pos >= 0).sum()
    print(f"atlas cells found in the matrix: {found:,} / {len(ann):,} (matrix has {len(cells):,} barcodes)", flush=True)
    if found < len(ann):
        raise SystemExit("some atlas cells are missing from the matrix cell list; check the cell ID format")
    ct = ann[cfg["CELLTYPE_KEY"]].astype(str)
    smp = ann["sample"].astype(str)
    groups = (smp + "|" + ct)
    gcat = pd.Categorical(groups)
    gtab = pd.DataFrame({"group": gcat.categories})
    gtab[["sample", "cell_type"]] = gtab.group.str.split("|", n=1, expand=True)
    gtab["n_cells"] = pd.Series(gcat.codes).value_counts().reindex(range(len(gtab))).fillna(0).astype(int).values
    gtab.to_csv(out / "pb_lib_celltype_groups.tsv", sep="\t", index=False)
    scat = pd.Categorical(smp)
    lib_names = list(scat.categories)
    cell_group = np.full(len(cells), -1, np.int32)
    cell_lib = np.full(len(cells), -1, np.int32)
    cell_row = np.full(len(cells), -1, np.int64)
    ok = pos >= 0
    cell_group[ok] = gcat.codes[pos[ok]]
    cell_lib[ok] = scat.codes[pos[ok]]
    cell_row[ok] = pos[ok]

    path = cfg["MTX"]
    with open(path) as fh:
        for line_no, line in enumerate(fh, 1):
            if not line.startswith("%"):
                n_chain, n_cell, n_entries = map(int, line.split())
                break
    if n_chain != len(chains) or n_cell != len(cells):
        raise SystemExit(f"matrix header {n_chain} x {n_cell} does not match isoforms/cells lists")
    G, L, C = len(gtab), len(lib_names), n_chain
    pb = sparse.csr_matrix((G, C), dtype=np.float64)
    nc1 = sparse.csr_matrix((L, C), dtype=np.float64)
    nc2 = sparse.csr_matrix((L, C), dtype=np.float64)
    cell_cls = np.zeros(len(ann) * len(CLASSES), np.float64)
    seen = kept = 0
    for part in pd.read_csv(path, skiprows=line_no, sep=r"\s+", names=["chain", "cell", "umi"],
                            dtype={"chain": "int32", "cell": "int32", "umi": "int32"}, chunksize=cfg["CHUNK"]):
        seen += len(part)
        ch = part.chain.to_numpy() - 1
        ce = part.cell.to_numpy() - 1
        u = part.umi.to_numpy().astype(np.float64)
        g = cell_group[ce]
        take = g >= 0
        if take.any():
            ch, ce, u, g = ch[take], ce[take], u[take], g[take]
            kept += len(u)
            lb = cell_lib[ce]
            pb = pb + sparse.csr_matrix((u, (g, ch)), shape=(G, C))
            nc1 = nc1 + sparse.csr_matrix((np.ones_like(u), (lb, ch)), shape=(L, C))
            m2 = u >= 2
            nc2 = nc2 + sparse.csr_matrix((np.ones(m2.sum()), (lb[m2], ch[m2])), shape=(L, C))
            cell_cls += np.bincount(cell_row[ce] * len(CLASSES) + cls_idx[ch], weights=u,
                                    minlength=len(cell_cls))
        print(f"  {seen:,} / {n_entries:,} entries, {kept:,} in atlas cells ({time.time() - t0:.0f}s)", flush=True)
    if seen != n_entries:
        raise SystemExit("entry count differs from the Matrix Market header")
    sparse.save_npz(out / "pb_lib_celltype.npz", pb.astype(np.float32).tocsr())
    sparse.save_npz(out / "pb_lib_cells.npz", nc1.astype(np.float32).tocsr())
    sparse.save_npz(out / "pb_lib_cells_ge2.npz", nc2.astype(np.float32).tocsr())
    (out / "pb_libs.txt").write_text("\n".join(lib_names) + "\n")
    cc = pd.DataFrame(cell_cls.reshape(len(ann), len(CLASSES)), index=ann.index, columns=CLASSES)
    cc.index.name = "cell_id"
    cc.round(0).astype(np.int64).to_csv(out / "cell_class_umis.tsv.gz", sep="\t")
    summ = dict(cells=int(len(ann)), chains=int(C), entries=int(n_entries), entries_in_atlas=int(kept),
                umis_in_atlas=float(pb.sum()), groups=int(G), libraries=lib_names,
                umis_by_class={k: float(v) for k, v in cc.sum().items()}, seconds=round(time.time() - t0))
    (out / "counts_summary.json").write_text(json.dumps(summ, indent=2))
    print(json.dumps(summ, indent=2))


if __name__ == "__main__":
    main()
