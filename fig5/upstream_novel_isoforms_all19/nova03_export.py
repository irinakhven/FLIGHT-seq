"""
nova03_export.py
================
Step 3 (all19 splice-chain atlas): per-cell data for the atlas page, for every gene in the catalogue.

For each gene with a novel chain of >= MIN_CHAIN_UMI UMIs it exports, over the 51,923 atlas cells:
  - the gene's UMIs per cell (sum of all its chains),
  - the UMIs per cell of its novel chains (>= MIN_CHAIN_UMI, at most MAX_NOVEL) and of its most expressed
    annotated chain(s) (MANE when expressed, else the top GENCODE chain; at most MAX_ANNOTATED).
Cell coordinates are the atlas UMAP (release h5ad, the integrated embedding shared by all 19 libraries).

Outputs (OUT_DIR/page):
  cells.json            per cell: UMAP x/y (uint16), cell type, sample, stage, isoform cluster, total UMIs
  feat_index.json       gene_key -> chunk number, and per gene the exported chain ids
  feat_<k>.bin          gzip( uint32 header length | header JSON | vectors ); each vector = n LEB128 deltas of
                        sorted cell indices followed by n uint8 UMI counts (capped at 255)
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
    "OUT_DIR": Path(os.environ.get("OUT_DIR", ROOT / "novel_isoforms_all19")),
    "MTX": MATRIX_ROOT / f"matrix/{MATRIX_NAME}_umi_corrected_isoform_matrix.mtx",
    "CELLS_TXT": MATRIX_ROOT / f"matrix/{MATRIX_NAME}_cells.txt",
    "ISO_META": MATRIX_ROOT / f"matrix/{MATRIX_NAME}_isoform_metadata.txt",
    "CELL_ANNOT": ATLAS_DIR / "release/final_cell_annotations.tsv.gz",
    "ATLAS": ATLAS_DIR / "release/all19_final_atlas.h5ad",
    "UMAP_KEYS": ["X_umap_release", "X_umap_integrated", "X_umap"],
    "MIN_CHAIN_UMI": 20,       # novel chains in the page catalogue
    "MAX_NOVEL": 12,
    "MAX_ANNOTATED": 2,
    "TARGET_CHUNK_BYTES": 350_000,
    "CHUNK": 5_000_000,
}
# ============================================================================

import gzip
import json
import struct
import time

import numpy as np
import pandas as pd
from scipy import sparse


def log(*a):
    print(*a, flush=True)


def varint(deltas):
    """LEB128 encode a non-negative int array (vectorised)"""
    v = np.asarray(deltas, np.uint64)
    if not len(v):
        return b""
    nb = np.ones(len(v), np.int64)
    for k in range(1, 10):
        nb += (v >= (np.uint64(1) << np.uint64(7 * k))).astype(np.int64)
    out = np.zeros(int(nb.sum()), np.uint8)
    start = np.r_[0, np.cumsum(nb)[:-1]]
    for k in range(int(nb.max())):
        sel = nb > k
        byte = ((v[sel] >> np.uint64(7 * k)) & np.uint64(0x7F)).astype(np.uint8)
        more = nb[sel] > k + 1
        out[start[sel] + k] = byte | (more.astype(np.uint8) << 7)
    return out.tobytes()


def encode(idx, val):
    idx = np.asarray(idx, np.int64); order = np.argsort(idx); idx = idx[order]
    val = np.minimum(np.asarray(val)[order], 255).astype(np.uint8)
    d = np.diff(np.r_[0, idx])
    return varint(d) + val.tobytes(), len(idx)


def q(xy):
    xy = np.asarray(xy, float)
    lo, hi = np.nanmin(xy, 0), np.nanmax(xy, 0)
    qq = np.nan_to_num(np.round((xy - lo) / np.maximum(hi - lo, 1e-9) * 65535), nan=0).astype(np.uint16)
    import base64
    return dict(lo=lo.tolist(), hi=hi.tolist(), x=base64.b64encode(qq[:, 0].tobytes()).decode(),
                y=base64.b64encode(qq[:, 1].tobytes()).decode())


def read_umap(path, keys, cell_ids):
    import anndata as ad
    a = ad.read_h5ad(path, backed="r")
    try:
        key = next((k for k in keys if k in a.obsm), None)
        if key is None:
            raise KeyError(f"{path}: none of {keys} in obsm ({list(a.obsm)})")
        xy = np.asarray(a.obsm[key])[:, :2]
        ix = pd.Index(a.obs_names.astype(str))
    finally:
        a.file.close()
    pos = ix.get_indexer(cell_ids)
    if (pos < 0).any():
        raise ValueError(f"{path}: {(pos < 0).sum()} atlas cells missing")
    log(f"  UMAP: {path.name} obsm[{key}]")
    return xy[pos], key


def main(cfg=CONFIG):
    import base64
    t0 = time.time()
    out = cfg["OUT_DIR"]; pdir = out / "page"; pdir.mkdir(parents=True, exist_ok=True)
    nv = pd.read_csv(out / "novel_chains.tsv", sep="\t", low_memory=False,
                     usecols=["chain_id", "gene_key", "associated_gene", "umi"])
    ch = pd.read_csv(out / "chains.tsv.gz", sep="\t", low_memory=False)
    key_of = dict(zip(nv.chain_id, nv.gene_key))
    ch["gene_key"] = [key_of.get(c, k) for c, k in zip(ch.chain_id, ch.gene_key.astype(str))]
    mane = pd.read_csv(cfg["ISO_META"], sep="\t", usecols=["transcript_id", "mane_select"], low_memory=False)
    mane = set(mane.transcript_id[mane.mane_select.fillna(0).astype(int) == 1])
    cat = nv[nv.umi >= cfg["MIN_CHAIN_UMI"]]
    genes = sorted(set(cat.gene_key))
    gpos = {g: i for i, g in enumerate(genes)}
    chain_gene = np.array([gpos.get(g, -1) for g in ch.gene_key], dtype=np.int32)
    log(f"genes: {len(genes):,}; chains of these genes: {(chain_gene >= 0).sum():,}")

    # chain UMIs in atlas cells (from step 1) to pick annotated chains
    pb = sparse.load_npz(out / "pb_lib_celltype.npz")
    ch["umi"] = np.asarray(pb.sum(0)).ravel()
    ann_cls = ch.chain_class.isin(["gencode", "shared"]).to_numpy()
    export = {}
    for g, d in cat.sort_values("umi", ascending=False).groupby("gene_key"):
        export[g] = list(d.chain_id.head(cfg["MAX_NOVEL"]))
    sub = ch[(chain_gene >= 0) & ann_cls & (ch.umi > 0)].sort_values("umi", ascending=False)
    for g, d in sub.groupby("gene_key"):
        m = [c for c in d.chain_id if c in mane][:1]
        top = list(dict.fromkeys(m + list(d.chain_id)))[:cfg["MAX_ANNOTATED"]]
        export.setdefault(g, []).extend(top)
    ch_index = {c: i for i, c in enumerate(ch.chain_id)}
    exp_ids = [c for g in genes for c in export.get(g, [])]
    exp_pos = np.full(len(ch), -1, np.int32)
    for k, c in enumerate(exp_ids):
        exp_pos[ch_index[c]] = k
    log(f"exported chains: {len(exp_ids):,}")

    ann = pd.read_csv(cfg["CELL_ANNOT"], sep="\t", index_col=0, low_memory=False)
    ann.index = ann.index.astype(str)
    cells = pd.read_csv(cfg["CELLS_TXT"], header=None)[0].astype(str)
    pos = pd.Index(ann.index).get_indexer(cells)
    cell_row = np.where(pos >= 0, pos, -1).astype(np.int64)
    N = len(ann)

    with open(cfg["MTX"]) as fh:
        for line_no, line in enumerate(fh, 1):
            if not line.startswith("%"):
                n_chain, n_cell, n_entries = map(int, line.split()); break
    G = sparse.csr_matrix((len(genes), N), dtype=np.float32)
    X = sparse.csr_matrix((len(exp_ids), N), dtype=np.float32)
    seen = 0
    for part in pd.read_csv(cfg["MTX"], skiprows=line_no, sep=r"\s+", names=["chain", "cell", "umi"],
                            dtype={"chain": "int32", "cell": "int32", "umi": "int32"}, chunksize=cfg["CHUNK"]):
        seen += len(part)
        c0 = part.chain.to_numpy() - 1
        r = cell_row[part.cell.to_numpy() - 1]
        u = part.umi.to_numpy().astype(np.float32)
        gi = chain_gene[c0]
        m = (gi >= 0) & (r >= 0)
        G = G + sparse.csr_matrix((u[m], (gi[m], r[m])), shape=G.shape)
        ei = exp_pos[c0]
        m2 = (ei >= 0) & (r >= 0)
        X = X + sparse.csr_matrix((u[m2], (ei[m2], r[m2])), shape=X.shape)
        log(f"  {seen:,} / {n_entries:,} entries ({time.time() - t0:.0f}s)")
    G.sort_indices(); X.sort_indices()
    log(f"gene x cell nnz {G.nnz:,}; chain x cell nnz {X.nnz:,}")

    # cells
    xy, key = read_umap(cfg["ATLAS"], cfg["UMAP_KEYS"], ann.index)
    cells_out = dict(n=N, umap=q(xy), umap_key=key)
    for col in ["cell_type", "sample", "group", "isoform_cluster"]:
        c = pd.Categorical(ann[col].astype(str))
        cells_out[col] = dict(cats=list(c.categories), codes=base64.b64encode(c.codes.astype(np.uint8).tobytes()).decode())
    tot = ann["total_counts_raw"].to_numpy()
    cells_out["total"] = base64.b64encode(np.minimum(tot, 65535).astype(np.uint16).tobytes()).decode()
    json.dump(cells_out, open(pdir / "cells.json", "w"), separators=(",", ":"))

    # features
    for f in pdir.glob("feat_*.bin"):
        f.unlink()
    index = {}
    k, header, body = 0, {}, bytearray()
    exp_by_gene = {}
    for j, c in enumerate(exp_ids):
        exp_by_gene.setdefault(genes[chain_gene[ch_index[c]]], []).append(j)

    def flush():
        nonlocal k, header, body
        if not header:
            return
        hj = json.dumps(header, separators=(",", ":")).encode()
        raw = struct.pack("<I", len(hj)) + hj + bytes(body)
        (pdir / f"feat_{k}.bin").write_bytes(gzip.compress(raw, 6))
        k += 1; header = {}; body = bytearray()

    for gi, g in enumerate(genes):
        row = G.getrow(gi)
        b, n = encode(row.indices, row.data)
        rec = dict(tot=[len(body), len(b), n], chains={})
        body += b
        for j in exp_by_gene.get(g, []):
            row = X.getrow(j)
            b, n = encode(row.indices, row.data)
            rec["chains"][exp_ids[j]] = [len(body), len(b), n]
            body += b
        header[g] = rec
        index[g] = dict(k=k, chains=list(rec["chains"]))
        if len(body) >= cfg["TARGET_CHUNK_BYTES"] * 3:     # ~3x gzip ratio
            flush()
    flush()
    json.dump(index, open(pdir / "feat_index.json", "w"), separators=(",", ":"))
    size = sum(f.stat().st_size for f in pdir.glob("feat_*.bin"))
    log(f"wrote {pdir}: {k} feature files, {size / 1e6:.1f} MB ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
