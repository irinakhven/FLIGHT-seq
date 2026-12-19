#!/usr/bin/env python3
"""Build FlightCollapse and chainmatch UMI indexes from a tagged dedup BAM.

The PB555 dedup BAMs contain CB/UB tags copied from the external barcode/UMI
table.  Restricting the lookup indexes to the reads that survived deduplication
keeps the biological keys unchanged while avoiding another scan of the 12--14 GB
source TSV and substantially lowering RAM use in downstream jobs.
"""

from __future__ import annotations

import argparse
import json
import os
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from flightcollapse.molecules import encode_umi, hash_read_name


def first_tag(read: pysam.AlignedSegment, names: tuple[str, ...]) -> str | None:
    for name in names:
        if read.has_tag(name):
            value = str(read.get_tag(name))
            if value:
                return value
    return None


def save_npz_atomic(path: Path, **arrays: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        prefix=f".{path.name}.", suffix=".npz", dir=path.parent, delete=False
    ) as handle:
        tmp = Path(handle.name)
    try:
        np.savez(tmp, **arrays)
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--flightcollapse-index", required=True)
    ap.add_argument("--chainmatch-index", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--chunk-size", type=int, default=500_000)
    ap.add_argument("--cell-tags", nargs="+", default=["CB", "XC"])
    ap.add_argument("--umi-tags", nargs="+", default=["UB", "XM"])
    args = ap.parse_args()

    bam_path = Path(args.bam)
    fc_path = Path(args.flightcollapse_index)
    chain_path = Path(args.chainmatch_index)
    meta_path = Path(args.metadata)
    for path in (bam_path, Path(f"{bam_path}.bai")):
        if not path.is_file() or path.stat().st_size == 0:
            raise SystemExit(f"missing or empty input: {path}")

    started = time.time()
    cell_to_code: dict[str, int] = {}
    cell_names: list[str] = []
    fc_names: list[np.ndarray] = []
    chain_names: list[np.ndarray] = []
    cell_codes: list[np.ndarray] = []
    fc_umis: list[np.ndarray] = []
    chain_umis: list[np.ndarray] = []

    name_buf: list[str] = []
    umi_buf: list[str] = []
    cell_buf: list[int] = []
    records = missing_tags = skipped_flags = 0

    def flush() -> None:
        if not name_buf:
            return
        names_obj = np.asarray(name_buf, dtype=object)
        umis_obj = np.asarray(umi_buf, dtype=object)
        fc_names.append(
            np.fromiter((hash_read_name(x) for x in name_buf), np.uint64, len(name_buf))
        )
        chain_names.append(pd.util.hash_array(names_obj).astype(np.uint64, copy=False))
        cell_codes.append(np.asarray(cell_buf, dtype=np.uint32))
        fc_umis.append(
            np.fromiter((encode_umi(x) for x in umi_buf), np.uint64, len(umi_buf))
        )
        chain_umis.append(pd.util.hash_array(umis_obj).astype(np.uint64, copy=False))
        name_buf.clear()
        umi_buf.clear()
        cell_buf.clear()

    print(f"[index] scanning tagged dedup BAM: {bam_path}", flush=True)
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                skipped_flags += 1
                continue
            records += 1
            cell = first_tag(read, tuple(args.cell_tags))
            umi = first_tag(read, tuple(args.umi_tags))
            if cell is None or umi is None:
                missing_tags += 1
                continue
            code = cell_to_code.get(cell)
            if code is None:
                code = len(cell_names)
                cell_to_code[cell] = code
                cell_names.append(cell)
            name_buf.append(read.query_name)
            umi_buf.append(umi)
            cell_buf.append(code)
            if len(name_buf) >= args.chunk_size:
                flush()
                print(
                    f"[index] {records:,} primary reads; {len(cell_names):,} cells",
                    flush=True,
                )
    flush()

    if records == 0:
        raise SystemExit("no primary mapped records found")
    if missing_tags:
        raise SystemExit(
            f"{missing_tags:,}/{records:,} primary reads lacked both requested "
            f"cell or UMI tags; no indexes were written"
        )

    fc_h = np.concatenate(fc_names)
    ch_h = np.concatenate(chain_names)
    cell = np.concatenate(cell_codes)
    fc_u = np.concatenate(fc_umis)
    ch_u = np.concatenate(chain_umis)
    cells = np.asarray(cell_names, dtype=object)

    print(f"[index] sorting {records:,} FlightCollapse keys", flush=True)
    order = np.argsort(fc_h, kind="stable")
    save_npz_atomic(
        fc_path,
        read_hash=fc_h[order],
        cell_id=cell[order],
        umi_code=fc_u[order],
        barcodes=cells,
        normalise=np.asarray(["none"], dtype=object),
    )
    del fc_h, fc_u, order

    print(f"[index] sorting {records:,} chainmatch keys", flush=True)
    order = np.argsort(ch_h, kind="stable")
    save_npz_atomic(
        chain_path,
        name_hash=ch_h[order],
        cell_code=cell[order].astype(np.int32, copy=False),
        umi_hash=ch_u[order],
        cells=cells,
    )

    metadata = {
        "bam": str(bam_path),
        "bam_size": bam_path.stat().st_size,
        "bam_mtime_ns": bam_path.stat().st_mtime_ns,
        "primary_records": records,
        "cells": len(cell_names),
        "missing_tags": missing_tags,
        "skipped_unmapped_secondary_supplementary": skipped_flags,
        "cell_tags": args.cell_tags,
        "umi_tags": args.umi_tags,
        "flightcollapse_index": str(fc_path),
        "chainmatch_index": str(chain_path),
        "elapsed_seconds": round(time.time() - started, 3),
    }
    meta_path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", prefix=f".{meta_path.name}.", suffix=".json",
        dir=meta_path.parent, delete=False
    ) as handle:
        json.dump(metadata, handle, indent=2)
        handle.write("\n")
        tmp_meta = Path(handle.name)
    os.replace(tmp_meta, meta_path)

    print(
        f"[index] done: {records:,} reads, {len(cell_names):,} cells, "
        f"{(time.time() - started) / 60:.1f} min",
        flush=True,
    )
    print(f"[index] FlightCollapse: {fc_path}", flush=True)
    print(f"[index] chainmatch:     {chain_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
