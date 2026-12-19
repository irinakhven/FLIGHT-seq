#!/usr/bin/env python3
"""Pooled barcode/UMI index for a multi-sample flightcollapse run.

flightcollapse takes ONE read-name-keyed barcode/UMI table and compiles it into
a compact index (read_hash, cell_id, umi_code, barcodes). Concatenating the 13
per-sample TSVs would mean a ~250 GB text file, so this builds the pooled index
directly from each sample's cached ``<tsv>.fcidx.none.npz``:

  * cell barcodes are prefixed with the sample (``BD67:<barcode>``) so the same
    BD barcode in two samples stays two cells, and every model's per-sample
    molecule count can be read back from the pooled matrix;
  * with FILTER_TO_SELECTED (default), each sample's index is cut down to the
    reads in its dedup selected_read_names.txt -- the reads actually in the
    pooled BAM -- which keeps the pooled index ~5 GB instead of ~20 GB;
  * a read hash present in two samples is ambiguous and removed (reported).

Writes OUT_NPZ in flightcollapse's own MoleculeIndex format, plus a header-only
OUT_TSV (flightcollapse needs a TSV path; the explicit index_path is newer than
it, so the TSV is never scanned), plus a per-sample manifest.

Run with the flightcollapse 0.6.x interpreter:
  python build_pooled_umi_index.py [--set KEY=VALUE]
"""

from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

from flightcollapse.molecules import MoleculeIndex, default_index_path, hash_read_name

HERE = os.path.dirname(os.path.abspath(__file__))

CONFIG = dict(
    SAMPLES_TSV=os.path.join(HERE, "samples.tsv"),
    OUTDIR=os.path.join(HERE, "pooled"),
    PREFIX="organoids_pooled",
    FILTER_TO_SELECTED=True,     # False when the pooled BAM is built from raw aligned BAMs
    BARCODE_SEP=":",
    COL_CELL="cell_barcode", COL_UMI="umi", COL_READ="read_name",
)


def log(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


def hash_names(path: str) -> np.ndarray:
    with open(path) as fh:
        h = np.fromiter((hash_read_name(l.rstrip("\n")) for l in fh if l.strip()), dtype=np.uint64)
    return np.unique(h)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    args = ap.parse_args()
    cfg = dict(CONFIG)
    for ov in args.set:
        k, v = ov.split("=", 1)
        if k not in cfg:
            sys.exit(f"unknown CONFIG key {k}")
        cfg[k] = v.lower() in ("1", "true", "yes") if isinstance(cfg[k], bool) else v
    os.makedirs(cfg["OUTDIR"], exist_ok=True)
    out_npz = os.path.join(cfg["OUTDIR"], f"{cfg['PREFIX']}.umi_index.npz")
    out_tsv = os.path.join(cfg["OUTDIR"], f"{cfg['PREFIX']}.umi_header.tsv")
    st = pd.read_csv(cfg["SAMPLES_TSV"], sep="\t")
    sep = cfg["BARCODE_SEP"]

    H, C, U, S, barcodes, man = [], [], [], [], [], []
    for si, r in enumerate(st.itertuples()):
        t0 = time.time()
        idx_path = default_index_path(r.umi_tsv, "none")
        if os.path.exists(idx_path):
            idx = MoleculeIndex.load(idx_path)
        else:
            log(f"{r.sample}: no cached index, building from {r.umi_tsv}")
            idx = MoleculeIndex.open_or_build(r.umi_tsv, None, verbose=True, col_cell=cfg["COL_CELL"],
                                              col_umi=cfg["COL_UMI"], col_read=cfg["COL_READ"])
        if idx.normalise != "none":
            sys.exit(f"{r.sample}: index uses read-name normalisation {idx.normalise!r}; expected none")
        n_all = len(idx)
        keep = np.ones(n_all, dtype=bool)
        n_sel = np.nan
        if cfg["FILTER_TO_SELECTED"]:
            sel = hash_names(r.selected_names)
            n_sel = sel.size
            keep = np.isin(idx.read_hash, sel, assume_unique=False)
            hit = np.isin(sel, idx.read_hash[keep]).mean() if sel.size else 0.0
            if hit < 0.95:
                log(f"WARNING {r.sample}: only {hit:.1%} of selected reads are in the barcode index")
        off = len(barcodes)
        used = np.unique(idx.cell_id[keep])
        remap = np.full(len(idx.barcodes), np.iinfo(np.uint32).max, dtype=np.uint32)
        remap[used] = np.arange(used.size, dtype=np.uint32) + off
        barcodes.extend(f"{r.sample}{sep}{idx.barcodes[i]}" for i in used)
        H.append(idx.read_hash[keep])
        C.append(remap[idx.cell_id[keep]])
        U.append(idx.umi_code[keep])
        S.append(np.full(int(keep.sum()), si, dtype=np.uint8))
        man.append(dict(sample=r.sample, index_reads=n_all, selected_reads=n_sel,
                        kept_reads=int(keep.sum()), barcodes=int(used.size), cell_id_offset=off))
        log(f"{r.sample}: {n_all:,} indexed -> {int(keep.sum()):,} kept, {used.size:,} barcodes "
            f"({time.time() - t0:.0f}s)")
        del idx, keep

    h = np.concatenate(H); del H
    c = np.concatenate(C); del C
    u = np.concatenate(U); del U
    s = np.concatenate(S); del S
    order = np.argsort(h, kind="stable")
    h, c, u, s = h[order], c[order], u[order], s[order]
    del order
    same = h[1:] == h[:-1]
    cross = same & (s[1:] != s[:-1])
    n_cross = int(cross.sum())
    if n_cross:
        bad_h = np.unique(h[1:][cross])
        drop = np.isin(h, bad_h)
        log(f"WARNING: {bad_h.size:,} read hashes occur in more than one sample; "
            f"dropping {int(drop.sum()):,} index rows")
        h, c, u, s = h[~drop], c[~drop], u[~drop], s[~drop]
    else:
        log("no read hash is shared between samples")

    with open(out_tsv, "w") as fh:
        fh.write(f"{cfg['COL_READ']}\t{cfg['COL_CELL']}\t{cfg['COL_UMI']}\n")
    time.sleep(1.1)  # index must be strictly newer than the TSV for open_or_build
    MoleculeIndex(h, c, u, barcodes, "none").save(out_npz)
    man = pd.DataFrame(man)
    man["cross_sample_hash_collisions"] = n_cross
    man.to_csv(os.path.join(cfg["OUTDIR"], f"{cfg['PREFIX']}.umi_index_manifest.tsv"), sep="\t", index=False)
    log(f"wrote {out_npz}: {h.size:,} reads, {len(barcodes):,} barcodes")
    log(f"header TSV {out_tsv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
