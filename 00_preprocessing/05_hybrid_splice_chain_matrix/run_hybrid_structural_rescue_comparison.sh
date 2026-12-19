#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
# Build two pooled-hybrid assignment matrices on the same 12 atlas samples/cells:
#   1. exact FSM + 5'-truncated suffix ISM
#   2. exact FSM + ISM + contiguous 3'-truncated/internal chain rescue
#
# Both runs reuse the completed pooled FlightCollapse+GENCODE splice-chain GTF.
# No NIC, NNC, exonic-overlap, mono-in-exon, or historical bestmatch rescue is used.
#
# Usage:
#   bash run_hybrid_structural_rescue_comparison.sh check
#   bash run_hybrid_structural_rescue_comparison.sh start
#   bash run_hybrid_structural_rescue_comparison.sh status
#   bash run_hybrid_structural_rescue_comparison.sh all
set -euo pipefail

SELF=$(readlink -f "${BASH_SOURCE[0]}")
HERE=$(dirname "${SELF}")
ROOT=${ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063}
PY_SC=${PY_SC:-python}
PY_ATLAS=${PY_ATLAS:-python}

BEST_ROOT=${ROOT}/hybrid_chain_matrix_3endfilt_stagefilt
SOURCE_SAMPLES=${SOURCE_SAMPLES:-${BEST_ROOT}/samples.build.tsv}
ATLAS_H5AD=${ATLAS_H5AD:-${ROOT}/fc_atlas_pipeline/fc_atlas/fc_n12_b05eb43a_stagefilt_dbcbce/atlas_iso.h5ad}
BEST_STEM=organoids_pooled_3endfilt_stagefilt_splice_chains_joint_atlas_cells
ATLAS_CELLS=${ATLAS_CELLS:-${BEST_ROOT}/matrix_atlas_cells/${BEST_STEM}_cells.txt}
CHAIN_GTF=${CHAIN_GTF:-${BEST_ROOT}/catalogue/organoids_pooled_3endfilt_stagefilt_joint_splice_chains.gtf}

ISM_OUT=${ISM_OUT:-${ROOT}/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism}
PARTIAL_OUT=${PARTIAL_OUT:-${ROOT}/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial}
STATE_ROOT=${STATE_ROOT:-${ROOT}/assignment_mode_structural_rescue_runs}
MANIFEST=${STATE_ROOT}/samples.atlas12.tsv
LOG=${STATE_ROOT}/structural_rescue_driver.log
LOCK=${STATE_ROOT}/structural_rescue_driver.lock
PID_FILE=${STATE_ROOT}/structural_rescue_driver.pid

RUNNER=${HERE}/run_pooled_hybrid_by_sample.py
FILTER=${HERE}/filter_hybrid_to_atlas_cells.py

die() { echo "ERROR: $*" >&2; exit 1; }
need() { local p; for p in "$@"; do [[ -s "${p}" ]] || die "missing/empty input: ${p}"; done; }
log() { echo "[$(date '+%F %T')] $*"; }

make_manifest() {
  mkdir -p "${STATE_ROOT}"
  awk -F'\t' 'BEGIN{OFS="\t"} NR==1 || $1!="BD14"' "${SOURCE_SAMPLES}" > "${MANIFEST}.tmp"
  mv "${MANIFEST}.tmp" "${MANIFEST}"
}

check() {
  need "${SOURCE_SAMPLES}" "${ATLAS_H5AD}" "${ATLAS_CELLS}" "${CHAIN_GTF}" \
       "${RUNNER}" "${FILTER}"
  command -v "${PY_SC}" >/dev/null || die "Python is not executable: ${PY_SC}"
  command -v "${PY_ATLAS}" >/dev/null || die "Python is not executable: ${PY_ATLAS}"
  make_manifest
  "${PY_SC}" -m py_compile "${HERE}/isoform_matrix_builder_gencode.py" "${RUNNER}"
  local ns nc
  ns=$(awk 'END{print NR-1}' "${MANIFEST}")
  nc=$(wc -l < "${ATLAS_CELLS}")
  [[ "${ns}" == 12 ]] || die "expected 12 atlas samples, found ${ns}"
  [[ "${nc}" == 31583 ]] || die "expected 31,583 atlas cells, found ${nc}"
  log "check OK: ${ns} samples; ${nc} fixed atlas cells; hybrid splice-chain catalogue"
  log "run 1: exact FSM + suffix ISM; fallback=none"
  log "run 2: exact FSM + suffix ISM; fallback=3p_trunc internal"
}

run_one() {
  local label=$1 out=$2 catalogue=$3 fallback=$4
  local matrix=${out}/matrix/organoids_pooled_${catalogue}_joint
  local atlas=${out}/matrix_atlas_cells/organoids_pooled_${catalogue}_joint_atlas_cells
  local done=${out}/state/count.done
  mkdir -p "${out}/state" "${out}/logs" "$(dirname "${atlas}")"
  if [[ ! -e "${done}" ]]; then
    log "${label}: counting + merge start"
    env POOLED_ROOT="${ROOT}" OUT_ROOT="${out}" CATALOGUE="${catalogue}" \
      SAMPLES_TSV="${MANIFEST}" CELL_UNIVERSE="${ATLAS_CELLS}" \
      MERGED_PREFIX="${CHAIN_GTF%.gtf}" PYTHON_BIN="${PY_SC}" \
      ALLOW_ISM=1 FALLBACK_TIERS="${fallback}" SOURCE_PRIORITY= \
      MONO_MAX_3P_DIFF=1000000000 PYTHONUNBUFFERED=1 \
      "${PY_SC}" -u "${RUNNER}" all \
      2>&1 | tee -a "${out}/logs/driver.log"
    touch "${done}"
    log "${label}: counting + merge done"
  else
    log "${label}: completed count checkpoint found; skipping count"
  fi
  need "${matrix}_umi_corrected_isoform_matrix.mtx" "${matrix}_cell_metadata.tsv"
  if [[ ! -s "${atlas}_qc20_filter_audit.json" ]]; then
    log "${label}: atlas annotation/QC20 start"
    "${PY_ATLAS}" -u "${FILTER}" --input-prefix "${matrix}" \
      --atlas-h5ad "${ATLAS_H5AD}" --output-prefix "${atlas}" \
      2>&1 | tee -a "${out}/logs/atlas_filter.log"
    log "${label}: atlas annotation/QC20 done"
  else
    log "${label}: completed atlas checkpoint found; skipping atlas filter"
  fi
}

all() {
  mkdir -p "${STATE_ROOT}"
  exec 8>"${LOCK}"
  flock -n 8 || die "another structural-rescue driver is running"
  echo "$$" > "${PID_FILE}"
  trap 'rm -f "${PID_FILE}"' EXIT
  check
  run_one hybrid_fsm_ism "${ISM_OUT}" \
    3endfilt_stagefilt_splice_chains_fsm_ism none
  run_one hybrid_fsm_ism_partial "${PARTIAL_OUT}" \
    3endfilt_stagefilt_splice_chains_fsm_ism_partial "3p_trunc internal"
  log "both hybrid structural-rescue matrices complete"
}

start() {
  mkdir -p "${STATE_ROOT}"
  if ! flock -n "${LOCK}" -c true 2>/dev/null; then
    die "another structural-rescue driver is already running"
  fi
  check
  nohup bash "${SELF}" all >> "${LOG}" 2>&1 &
  echo "$!" > "${PID_FILE}"
  echo "Started hybrid structural-rescue comparison."
  echo "PID: $!"
  echo "Log: ${LOG}"
  echo "Follow with: tail -f ${LOG}"
}

status() {
  echo "hybrid structural-rescue comparison"
  if ! flock -n "${LOCK}" -c true 2>/dev/null; then
    echo "driver: RUNNING"
  else
    echo "driver: not running"
  fi
  local out
  for out in "${ISM_OUT}" "${PARTIAL_OUT}"; do
    printf '%s: ' "${out}"
    [[ -e "${out}/state/count.done" ]] && printf 'count=done ' || printf 'count=pending '
    find "${out}/matrix_atlas_cells" -maxdepth 1 -name '*_qc20_filter_audit.json' \
      -size +0c -print -quit 2>/dev/null | grep -q . && echo 'atlas=done' || echo 'atlas=pending'
  done
  [[ -s "${LOG}" ]] && tail -n 12 "${LOG}"
}

case "${1:-status}" in
  check) check ;;
  start) start ;;
  status) status ;;
  all) all ;;
  *) echo "usage: bash ${SELF} check|start|status|all" >&2; exit 2 ;;
esac
