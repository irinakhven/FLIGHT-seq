#!/usr/bin/env python3
"""Checkpointed low-memory pooled-catalogue hybrid matrix workflow."""

from __future__ import annotations

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent


def env(name: str, default: str) -> str:
    return os.environ.get(name, default)


def complete(prefix: Path) -> bool:
    return all(Path(f"{prefix}{suffix}").is_file() for suffix in (
        "_umi_corrected_isoform_matrix.mtx", "_cells.txt", "_isoforms.txt",
        "_isoform_metadata.txt", "_assignment_report.tsv"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", nargs="?", default="preflight",
                    choices=("preflight", "count", "merge", "all"))
    args = ap.parse_args()

    pooled_root = Path(env("POOLED_ROOT", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063"))
    catalogue = env("CATALOGUE", "stagefilt")
    out_root = Path(env("OUT_ROOT", str(pooled_root / f"hybrid_matrix_{catalogue}")))
    samples_tsv = Path(env("SAMPLES_TSV", str(pooled_root / "samples.tsv")))
    fc_dir = pooled_root / "pooled/flightcollapse_063_dedup"
    canonical = Path(env("CELL_UNIVERSE", str(fc_dir / (
        "organoids_pooled.stagefilt_cells.txt" if catalogue == "stagefilt"
        else "organoids_pooled_cells.txt"))))
    merged = Path(env("MERGED_PREFIX", str(out_root / "catalogue" /
        f"organoids_pooled_{catalogue}_gencode_v49_joint")) + ".gtf")
    python = env("PYTHON_BIN", "python")
    counter = HERE / "isoform_matrix_builder_gencode.py"
    source_priority = env("SOURCE_PRIORITY", "").strip()
    mono_max_3p_diff = env("MONO_MAX_3P_DIFF", "").strip()
    allow_ism = env("ALLOW_ISM", "0").strip().lower() in {
        "1", "true", "yes", "on",
    }
    fallback_tiers = env("FALLBACK_TIERS", "bestmatch").split()
    if not fallback_tiers:
        fallback_tiers = ["bestmatch"]

    with samples_tsv.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    required = [samples_tsv, canonical, merged, counter, HERE / "prepare_sample_cells.py",
                HERE / "merge_sample_matrices.py", HERE / "write_cell_metadata.py"]
    for row in rows:
        bam = Path(row["bam_dedup"])
        required += [bam, Path(row["umi_tsv"]), Path(row["umi_index"])]
        if not any(p.is_file() for p in (Path(str(bam) + ".bai"), bam.with_suffix(".bai"),
                                         Path(str(bam) + ".csi"))):
            raise SystemExit(f"missing BAM index for {bam}")
    missing = [str(p) for p in required if not p.is_file()]
    if missing:
        raise SystemExit("missing inputs:\n" + "\n".join(missing))
    subprocess.run([python, "-c", "import numpy,pandas,scipy,pysam,intervaltree"], check=True)
    print(f"Preflight OK: {len(rows)} samples; catalogue={merged}; cells={canonical}", flush=True)
    print(f"Assignment source priority: {source_priority or 'none'}", flush=True)
    print(f"Allow 5' truncated ISM: {allow_ism}", flush=True)
    print(f"Fallback tiers: {' '.join(fallback_tiers)}", flush=True)
    print(f"Monoexon 3' cap: {mono_max_3p_diff or 'counter default'}", flush=True)
    if args.mode == "preflight":
        return 0

    cell_dir = out_root / "sample_cells"
    sample_root = out_root / "samples"
    logs = out_root / "logs/samples"
    cell_dir.mkdir(parents=True, exist_ok=True)
    sample_root.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)
    subprocess.run([python, str(HERE / "prepare_sample_cells.py"), "--cells", str(canonical),
                    "--samples", str(samples_tsv), "--outdir", str(cell_dir)], check=True)

    if args.mode in ("count", "all"):
        for k, row in enumerate(rows, 1):
            sample = row["sample"]
            sample_dir = sample_root / sample
            sample_dir.mkdir(parents=True, exist_ok=True)
            prefix = sample_dir / f"{sample}_joint"
            if complete(prefix):
                print(f"[{k}/{len(rows)}] {sample}: complete, skipping", flush=True)
                continue
            cmd = [python, "-u", str(counter), row["umi_tsv"], row["bam_dedup"], str(merged),
                   "-o", str(prefix), "-t", "1", "--fuzzy", "5", "--fallback-tiers",
                   *fallback_tiers, "--bestmatch-bin-size", "10000", "--umi-index",
                   row["umi_index"], "--cell-universe", str(cell_dir / f"{sample}.cells.txt"),
                   "--primary-chroms", "--isolate-contigs"]
            if source_priority:
                cmd += ["--source-priority", source_priority]
            if allow_ism:
                cmd.append("--allow-ism")
            if mono_max_3p_diff:
                cmd += ["--mono-max-3p-diff", mono_max_3p_diff]
            log = logs / f"{sample}.log"
            print(f"[{k}/{len(rows)}] {sample}: starting; log={log}", flush=True)
            t0 = time.time()
            with log.open("w") as fh:
                proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
            if proc.returncode:
                raise SystemExit(f"{sample} failed with status {proc.returncode}; see {log}")
            print(f"[{k}/{len(rows)}] {sample}: complete in {(time.time()-t0)/60:.1f} min",
                  flush=True)

    if args.mode in ("merge", "all"):
        output = out_root / "matrix" / f"organoids_pooled_{catalogue}_joint"
        output.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([python, "-u", str(HERE / "merge_sample_matrices.py"),
                        "--samples", str(samples_tsv), "--sample-root", str(sample_root),
                        "--canonical-cells", str(canonical), "--merged-gtf", str(merged),
                        "--output-prefix", str(output)], check=True)
        subprocess.run([python, str(HERE / "write_cell_metadata.py"),
                        "--cells", f"{output}_cells.txt", "--samples", str(samples_tsv),
                        "--output", f"{output}_cell_metadata.tsv"], check=True)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except subprocess.CalledProcessError as exc:
        raise SystemExit(exc.returncode)
