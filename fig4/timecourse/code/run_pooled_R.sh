#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# Slingshot + Monocle3 for every grouping, uncorrected and Harmony exports.
#   conda activate scanpy
#   bash data/BD_SR_analysis/LR_isoform_timecourse_pooled/run_pooled_R.sh
#   LR_GROUPS="std13" bash .../run_pooled_R.sh       # one grouping
# (not GROUPS: that is a bash built-in holding the user's group ids)
set -uo pipefail
ROOT="${ROOT:-${FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled}"
LR_GROUPS="${LR_GROUPS:-std11 std13 std19}"
for g in $LR_GROUPS; do
  [[ -d "$ROOT/$g/r_export_lr" ]] || { echo "MISSING $ROOT/$g/r_export_lr (run unpack_pooled.sh first)"; exit 1; }
  echo "=================== $g · uncorrected"
  HERE="$ROOT/$g" bash "$ROOT/run_lr_trajectories.sh" 2>&1 | tee "$ROOT/$g/R_uncorrected.log"
  echo "=================== $g · harmony"
  HERE="$ROOT/$g" bash "$ROOT/run_lr_trajectories_harmony.sh" 2>&1 | tee "$ROOT/$g/R_harmony.log"
done
