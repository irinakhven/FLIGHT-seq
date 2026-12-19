#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# ---------------------------------------------------------------------------
# run_lr_trajectories.sh
#
# Slingshot + Monocle3 on the LONG-READ lineage exports, with the same driver
# and the same R script as the 113-sample short-read run.
#
#   0  assemble  join the files that were split for transfer (md5-checked)
#   then run_r_trajectories_113.sh with EXPORT_DIR pointed at the LR export:
#   2  scanpy    both tools on the exported PCA / UMAP / leiden
#   3  scratch   both tools on an embedding R computes itself (Monocle3 is read
#                from here, as on the short-read page)
#   4  verify
#
# Usage, from the scanpy environment (the driver finds the rtraj Rscript itself):
#   conda activate scanpy
#   HERE=data/BD_SR_analysis/LR_isoform_timecourse_pooled/std13 bash data/BD_SR_analysis/LR_isoform_timecourse_pooled/run_lr_trajectories.sh
#   STAGES="scratch verify" bash .../run_lr_trajectories.sh      # resume
# ---------------------------------------------------------------------------
set -uo pipefail

HERE="${HERE:-${FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled/std13}"   # one grouping
EXPORT_DIR="${EXPORT_DIR:-$HERE/r_export_lr}"
SR_ROOT="${SR_ROOT:-${FLIGHTSEQ_DATA}/BD_SR_analysis}"
CODE_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
DRIVER="${DRIVER:-$CODE_DIR/run_r_trajectories_113.sh}"
STAGES="${STAGES:-scanpy scratch verify}"

echo "== assemble split files in $EXPORT_DIR"
tail -n +2 "$EXPORT_DIR/split_manifest.tsv" | while IFS=$'\t' read -r rel parts md5; do
  [[ -z "$rel" ]] && continue
  f="$EXPORT_DIR/$rel"
  if [[ -f "$f" ]] && [[ "$(md5sum "$f" | cut -d' ' -f1)" == "$md5" ]]; then
    echo "  ok (already assembled)  $rel"; continue
  fi
  n=$(ls "$f".part* 2>/dev/null | wc -l)
  if [[ "$n" -ne "$parts" ]]; then
    echo "  MISSING parts for $rel: found $n of $parts"; exit 1
  fi
  cat $(ls "$f".part* | sort) > "$f"
  got=$(md5sum "$f" | cut -d' ' -f1)
  if [[ "$got" != "$md5" ]]; then echo "  md5 MISMATCH $rel"; exit 1; fi
  echo "  assembled               $rel ($parts parts, md5 ok)"
done || exit 1

echo "== R trajectories via $DRIVER"
cd "$SR_ROOT" || exit 1
STAGES="$STAGES" EXPORT_DIR="$EXPORT_DIR" ROOT="$SR_ROOT" bash "$DRIVER"
