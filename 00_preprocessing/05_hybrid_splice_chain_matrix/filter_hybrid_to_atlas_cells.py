#!/usr/bin/env python3
"""Subset an isoform x cell MatrixMarket matrix to the cells of an AnnData atlas.

The large input is streamed in chunks.  Two outputs are produced from one pass:

* ``<output>`` retains every input isoform row and exactly the atlas cells.
* ``<output>_qc20`` additionally applies the atlas isoform rule: detected in at
  least 20 cells overall and in at least 20 cells of at least one sample.

Cell order follows the atlas.  Sample aliases bridge atlas IDs such as
``BD45:<barcode>`` to pooled IDs such as ``BD45_FS_ctrl:<barcode>``.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import json
import os
from pathlib import Path
import shutil
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd


MATRIX_SUFFIX = "_umi_corrected_isoform_matrix.mtx"
CELLS_SUFFIX = "_cells.txt"
ISOFORMS_SUFFIX = "_isoforms.txt"
ISO_META_SUFFIX = "_isoform_metadata.txt"
CELL_META_SUFFIX = "_cell_metadata.tsv"
REASON_SUFFIX = "_isoform_reason_counts.tsv"


def parse_aliases(values: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for value in values:
        if "=" not in value:
            raise ValueError(f"invalid alias {value!r}; expected ATLAS=POOLED")
        left, right = value.split("=", 1)
        out[left] = right
    return out


def pooled_id(atlas_id: str, aliases: dict[str, str]) -> str:
    if ":" not in atlas_id:
        raise ValueError(f"atlas cell ID has no sample separator: {atlas_id!r}")
    sample, barcode = atlas_id.split(":", 1)
    return f"{aliases.get(sample, sample)}:{barcode}"


def matrix_header(path: Path) -> tuple[int, int, int, int]:
    """Return rows, columns, nnz, and number of lines before coordinate data."""
    with path.open("rb") as fh:
        first = fh.readline()
        if not first.startswith(b"%%MatrixMarket matrix coordinate"):
            raise ValueError(f"not a coordinate MatrixMarket file: {path}")
        n_header = 1
        while True:
            line = fh.readline()
            if not line:
                raise ValueError(f"missing MatrixMarket dimensions in {path}")
            n_header += 1
            if line.startswith(b"%"):
                continue
            fields = line.split()
            if len(fields) != 3:
                raise ValueError(f"bad MatrixMarket dimensions: {line!r}")
            return int(fields[0]), int(fields[1]), int(fields[2]), n_header


def write_matrix_from_body(path: Path, nrow: int, ncol: int, nnz: int,
                           body: Path, note: str) -> None:
    tmp = Path(f"{path}.tmp.{os.getpid()}")
    with tmp.open("wb") as dst:
        dst.write(b"%%MatrixMarket matrix coordinate integer general\n")
        dst.write(f"% {note}\n".encode())
        dst.write(f"{nrow} {ncol} {nnz}\n".encode())
        with body.open("rb") as src:
            shutil.copyfileobj(src, dst, length=16 * 1024 * 1024)
    os.replace(tmp, path)


def copy_atomic(src: Path, dst: Path) -> None:
    tmp = Path(f"{dst}.tmp.{os.getpid()}")
    shutil.copy2(src, tmp)
    os.replace(tmp, dst)


def filter_rows(src: Path, dst: Path, keep: np.ndarray) -> None:
    tmp = Path(f"{dst}.tmp.{os.getpid()}")
    with src.open() as inp, tmp.open("w") as out:
        header = inp.readline()
        if not header:
            raise ValueError(f"empty table: {src}")
        out.write(header)
        n = 0
        for n, (line, yes) in enumerate(zip(inp, keep, strict=False), 1):
            if yes:
                out.write(line)
        if n != len(keep):
            raise ValueError(f"{src} has {n} data rows, expected {len(keep)}")
        if inp.readline():
            raise ValueError(f"{src} has more than {len(keep)} data rows")
    os.replace(tmp, dst)


def filter_reason_table(src: Path, dst: Path, keep_ids: set[str]) -> None:
    tmp = Path(f"{dst}.tmp.{os.getpid()}")
    with src.open(newline="") as inp, tmp.open("w", newline="") as out:
        reader = csv.DictReader(inp, delimiter="\t")
        if not reader.fieldnames or "transcript_id" not in reader.fieldnames:
            raise ValueError(f"no transcript_id column in {src}")
        writer = csv.DictWriter(out, fieldnames=reader.fieldnames, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in reader:
            if row["transcript_id"] in keep_ids:
                writer.writerow(row)
    os.replace(tmp, dst)


def write_lines(path: Path, values) -> None:
    tmp = Path(f"{path}.tmp.{os.getpid()}")
    with tmp.open("w") as fh:
        for value in values:
            fh.write(f"{value}\n")
    os.replace(tmp, path)


def filtered_cell_metadata(src: Path, atlas_obs: pd.DataFrame,
                           atlas_ids: list[str], pooled_ids: list[str],
                           output: Path, chunksize: int) -> None:
    wanted = set(pooled_ids)
    pieces = []
    for chunk in pd.read_csv(src, sep="\t", dtype=str, chunksize=chunksize):
        part = chunk[chunk["cell_id"].isin(wanted)]
        if len(part):
            pieces.append(part)
    base = pd.concat(pieces, ignore_index=True).set_index("cell_id", drop=False)
    if not base.index.is_unique:
        raise ValueError("selected source cell metadata contains duplicate cell IDs")
    base = base.reindex(pooled_ids)
    if base["cell_id"].isna().any():
        bad = [pooled_ids[i] for i in np.flatnonzero(base["cell_id"].isna())[:5]]
        raise ValueError(f"selected cells missing from source metadata: {bad}")
    base["matrix_column"] = np.arange(1, len(base) + 1).astype(str)
    base.insert(2, "atlas_cell_id", atlas_ids)

    obs = atlas_obs.copy()
    obs.index = pooled_ids
    for column in obs.columns:
        name = column if column not in base.columns else f"atlas_{column}"
        base[name] = obs[column].astype(str).to_numpy()
    tmp = Path(f"{output}.tmp.{os.getpid()}")
    base.to_csv(tmp, sep="\t", index=False)
    os.replace(tmp, output)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-prefix", required=True)
    ap.add_argument("--atlas-h5ad", required=True,
                    help="atlas whose obs_names define the biological cells")
    ap.add_argument("--output-prefix", required=True)
    ap.add_argument("--alias", action="append", default=["BD45=BD45_FS_ctrl"],
                    metavar="ATLAS=POOLED")
    ap.add_argument("--min-cells", type=int, default=20)
    ap.add_argument("--min-cells-per-sample", type=int, default=20)
    ap.add_argument("--chunk", type=int, default=2_000_000)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    inp = Path(args.input_prefix)
    out = Path(args.output_prefix)
    qc = Path(f"{out}_qc20")
    out.parent.mkdir(parents=True, exist_ok=True)
    aliases = parse_aliases(args.alias)

    sources = {
        "matrix": Path(f"{inp}{MATRIX_SUFFIX}"),
        "cells": Path(f"{inp}{CELLS_SUFFIX}"),
        "isoforms": Path(f"{inp}{ISOFORMS_SUFFIX}"),
        "iso_meta": Path(f"{inp}{ISO_META_SUFFIX}"),
        "cell_meta": Path(f"{inp}{CELL_META_SUFFIX}"),
        "reason": Path(f"{inp}{REASON_SUFFIX}"),
    }
    missing = [str(p) for p in sources.values() if not p.is_file()]
    if missing:
        raise SystemExit("missing inputs:\n" + "\n".join(missing))
    targets = [Path(f"{out}{MATRIX_SUFFIX}"), Path(f"{qc}{MATRIX_SUFFIX}")]
    if not args.force and any(p.exists() for p in targets):
        raise SystemExit("output exists; use --force to replace it")

    print(f"Loading atlas cells: {args.atlas_h5ad}", flush=True)
    atlas = ad.read_h5ad(args.atlas_h5ad, backed="r")
    atlas_obs = atlas.obs.copy()
    atlas_ids = list(map(str, atlas.obs_names))
    atlas.file.close()
    pooled_ids = [pooled_id(x, aliases) for x in atlas_ids]
    if len(set(pooled_ids)) != len(pooled_ids):
        raise ValueError("atlas-to-pooled mapping produced duplicate cell IDs")
    wanted = {cell: i + 1 for i, cell in enumerate(pooled_ids)}

    nrow, ncol, input_nnz, header_lines = matrix_header(sources["matrix"])
    iso_ids = [x.rstrip("\n") for x in sources["isoforms"].open()]
    if len(iso_ids) != nrow:
        raise ValueError(f"{len(iso_ids)} isoform IDs but matrix has {nrow} rows")

    print(f"Mapping {len(pooled_ids):,} atlas cells onto {ncol:,} matrix columns", flush=True)
    colmap = np.zeros(ncol + 1, dtype=np.int32)
    found: set[str] = set()
    matrix_sample_counts: Counter[str] = Counter()
    with sources["cells"].open() as fh:
        for old_col, line in enumerate(fh, 1):
            cell = line.rstrip("\n")
            matrix_sample_counts[cell.split(":", 1)[0]] += 1
            new_col = wanted.get(cell)
            if new_col is not None:
                if cell in found:
                    raise ValueError(f"duplicate selected cell in matrix: {cell}")
                found.add(cell)
                colmap[old_col] = new_col
    if old_col != ncol:
        raise ValueError(f"cell list has {old_col} rows but matrix has {ncol} columns")
    missing_cells = [x for x in pooled_ids if x not in found]
    if missing_cells:
        raise ValueError(f"{len(missing_cells)} atlas cells absent from matrix, e.g. {missing_cells[:5]}")
    print(f"Matched all {len(found):,} atlas cells", flush=True)

    atlas_samples = atlas_obs["sample"].astype(str).to_numpy()
    sample_names = list(dict.fromkeys(atlas_samples))
    sample_to_code = {s: i for i, s in enumerate(sample_names)}
    sample_code = np.array([sample_to_code[s] for s in atlas_samples], dtype=np.int16)
    detect_total = np.zeros(nrow, dtype=np.uint32)
    detect_sample = np.zeros((len(sample_names), nrow), dtype=np.uint32)
    cell_umis = np.zeros(len(pooled_ids), dtype=np.int64)

    body = Path(f"{out}{MATRIX_SUFFIX}.body.tmp.{os.getpid()}")
    selected_nnz = 0
    selected_umis = 0
    input_seen = 0
    print(f"Streaming {input_nnz:,} matrix entries", flush=True)
    try:
        with body.open("w", buffering=16 * 1024 * 1024) as body_fh:
            reader = pd.read_csv(sources["matrix"], sep=" ", skiprows=header_lines,
                                 names=["row", "col", "value"], header=None,
                                 dtype=np.int64, chunksize=args.chunk)
            for part_no, chunk in enumerate(reader, 1):
                input_seen += len(chunk)
                old_cols = chunk["col"].to_numpy(dtype=np.int64, copy=False)
                new_cols_all = colmap[old_cols]
                take = new_cols_all > 0
                if np.any(take):
                    rows = chunk.loc[take, "row"].to_numpy(dtype=np.int64, copy=False)
                    new_cols = new_cols_all[take].astype(np.int64, copy=False)
                    values = chunk.loc[take, "value"].to_numpy(dtype=np.int64, copy=False)
                    pd.DataFrame({"row": rows, "col": new_cols, "value": values}).to_csv(
                        body_fh, sep=" ", header=False, index=False, lineterminator="\n")
                    zero_rows = rows - 1
                    detect_total += np.bincount(zero_rows, minlength=nrow).astype(np.uint32)
                    codes = sample_code[new_cols - 1]
                    for code in np.unique(codes):
                        r = zero_rows[codes == code]
                        detect_sample[code] += np.bincount(r, minlength=nrow).astype(np.uint32)
                    cell_umis += np.bincount(new_cols - 1, weights=values,
                                             minlength=len(pooled_ids)).astype(np.int64)
                    selected_nnz += len(rows)
                    selected_umis += int(values.sum())
                if part_no % 5 == 0 or input_seen == input_nnz:
                    print(f"  {input_seen:,}/{input_nnz:,} entries; "
                          f"kept {selected_nnz:,}", flush=True)
        if input_seen != input_nnz:
            raise ValueError(f"matrix header says {input_nnz} entries but read {input_seen}")

        write_matrix_from_body(
            Path(f"{out}{MATRIX_SUFFIX}"), nrow, len(pooled_ids), selected_nnz, body,
            f"hybrid joint matrix restricted to {len(pooled_ids)} atlas cells")

        max_per_sample = detect_sample.max(axis=0)
        keep = ((detect_total >= args.min_cells) &
                (max_per_sample >= args.min_cells_per_sample))
        rowmap = np.zeros(nrow + 1, dtype=np.int32)
        rowmap[1:][keep] = np.arange(1, int(keep.sum()) + 1, dtype=np.int32)
        qc_nnz = int(detect_total[keep].sum())
        qc_matrix = Path(f"{qc}{MATRIX_SUFFIX}")
        qc_tmp = Path(f"{qc_matrix}.tmp.{os.getpid()}")
        print(f"Writing QC20 matrix: {int(keep.sum()):,} isoforms, {qc_nnz:,} entries", flush=True)
        with qc_tmp.open("w", buffering=16 * 1024 * 1024) as fh:
            fh.write("%%MatrixMarket matrix coordinate integer general\n")
            fh.write("% atlas cells; isoform detected in >=20 cells overall and of >=1 sample\n")
            fh.write(f"{int(keep.sum())} {len(pooled_ids)} {qc_nnz}\n")
            for chunk in pd.read_csv(body, sep=" ", names=["row", "col", "value"],
                                     header=None, dtype=np.int64, chunksize=args.chunk):
                mapped = rowmap[chunk["row"].to_numpy(dtype=np.int64, copy=False)]
                take = mapped > 0
                if np.any(take):
                    pd.DataFrame({
                        "row": mapped[take],
                        "col": chunk.loc[take, "col"].to_numpy(dtype=np.int64, copy=False),
                        "value": chunk.loc[take, "value"].to_numpy(dtype=np.int64, copy=False),
                    }).to_csv(fh, sep=" ", header=False, index=False, lineterminator="\n")
        os.replace(qc_tmp, qc_matrix)
    finally:
        body.unlink(missing_ok=True)

    print("Writing cell and feature metadata", flush=True)
    for prefix in (out, qc):
        write_lines(Path(f"{prefix}{CELLS_SUFFIX}"), pooled_ids)
        filtered_cell_metadata(sources["cell_meta"], atlas_obs, atlas_ids, pooled_ids,
                               Path(f"{prefix}{CELL_META_SUFFIX}"), args.chunk)

    copy_atomic(sources["isoforms"], Path(f"{out}{ISOFORMS_SUFFIX}"))
    copy_atomic(sources["iso_meta"], Path(f"{out}{ISO_META_SUFFIX}"))
    copy_atomic(sources["reason"], Path(f"{out}{REASON_SUFFIX}"))
    kept_ids = [iso_ids[i] for i in np.flatnonzero(keep)]
    write_lines(Path(f"{qc}{ISOFORMS_SUFFIX}"), kept_ids)
    filter_rows(sources["iso_meta"], Path(f"{qc}{ISO_META_SUFFIX}"), keep)
    filter_reason_table(sources["reason"], Path(f"{qc}{REASON_SUFFIX}"), set(kept_ids))

    atlas_counts = Counter(pooled_id(x, aliases).split(":", 1)[0] for x in atlas_ids)
    audit = {
        "input_prefix": str(inp),
        "atlas_h5ad": args.atlas_h5ad,
        "aliases": aliases,
        "input_shape": [nrow, ncol],
        "input_nnz": input_nnz,
        "atlas_cells": len(pooled_ids),
        "matched_cells": len(found),
        "missing_cells": 0,
        "atlas_cells_per_sample": dict(sorted(atlas_counts.items())),
        "cell_filtered_shape": [nrow, len(pooled_ids)],
        "cell_filtered_nnz": selected_nnz,
        "cell_filtered_umi_sum": selected_umis,
        "cells_with_zero_hybrid_umis": int((cell_umis == 0).sum()),
        "qc_rule": {"min_cells_overall": args.min_cells,
                    "min_cells_in_at_least_one_sample": args.min_cells_per_sample},
        "qc20_shape": [int(keep.sum()), len(pooled_ids)],
        "qc20_nnz": qc_nnz,
        "minutes": round((time.time() - t0) / 60, 2),
    }
    for prefix in (out, qc):
        path = Path(f"{prefix}_filter_audit.json")
        tmp = Path(f"{path}.tmp.{os.getpid()}")
        tmp.write_text(json.dumps(audit, indent=2) + "\n")
        os.replace(tmp, path)
    print(json.dumps(audit, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
