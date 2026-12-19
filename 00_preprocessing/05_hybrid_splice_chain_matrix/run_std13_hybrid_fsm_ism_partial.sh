#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
# Build a pooled hybrid splice-chain matrix with:
#   exact FSM + 5'-truncated suffix ISM + 3'-truncated/internal contiguous-chain rescue.
# Historical bestmatch, exonic overlap, mono-in-exon, NIC and NNC rescue are disabled.
#
# Usage:
#   bash run_std13_hybrid_fsm_ism_partial.sh check
#   bash run_std13_hybrid_fsm_ism_partial.sh start
#   bash run_std13_hybrid_fsm_ism_partial.sh status
#   bash run_std13_hybrid_fsm_ism_partial.sh all
set -euo pipefail

SELF=$(readlink -f "${BASH_SOURCE[0]}")
HERE=$(dirname "${SELF}")

ROOT=${ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_std13_063}
RUN_LABEL=${RUN_LABEL:-std13}
RUN_SLUG=${RUN_SLUG:-std13}
SOURCE_BUILD=${SOURCE_BUILD:-${ROOT}/hybrid_matrix_3endfilt_stagefilt/samples.build.tsv}
FC_DIR=${FC_DIR:-${ROOT}/pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt}
FC_PREFIX=${FC_PREFIX:-organoids_pooled.3endfilt.stagefilt}
CELL_UNIVERSE=${CELL_UNIVERSE:-${FC_DIR}/${FC_PREFIX}_cells.txt}

OUT_ROOT=${OUT_ROOT:-${ROOT}/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial}
CATALOGUE=3endfilt_stagefilt_splice_chains_fsm_ism_partial
CHAIN_PREFIX=${OUT_ROOT}/catalogue/organoids_pooled_3endfilt_stagefilt_joint_splice_chains
MATRIX_PREFIX=${OUT_ROOT}/matrix/organoids_pooled_${CATALOGUE}_joint

PY_SC=${PY_SC:-python}
CHAIN_DRIVER=${HERE}/run_pooled_splice_chain_matrix.sh
RUNNER=${HERE}/run_pooled_hybrid_by_sample.py

STATE=${OUT_ROOT}/state
LOGS=${OUT_ROOT}/logs
LOG=${LOGS}/driver.log
PID_FILE=${LOGS}/driver.pid
LOCK=${STATE}/${RUN_SLUG}_fsm_ism_partial.lock
CHAIN_OWNER=${OUT_ROOT}/.created_by_run_pooled_splice_chain_matrix
INPUT_FINGERPRINT=${STATE}/input_fingerprint.sha256

EXPECTED_SAMPLES=${EXPECTED_SAMPLES:-'BD174a BD180c BD201c BD14 BD166b BD206a BD45_FS_ctrl BD46 BD117c BD154 BD132 BD176c BD209c'}
EXPECTED_COUNT=${EXPECTED_COUNT:-13}

die() { echo "ERROR: $*" >&2; exit 1; }
need() { local p; for p in "$@"; do [[ -s "${p}" ]] || die "missing/empty input: ${p}"; done; }
log() { echo "[$(date '+%F %T')] $*"; }

prepare_output() {
  mkdir -p "${STATE}" "${LOGS}"
  local fingerprint_tmp=${INPUT_FINGERPRINT}.tmp
  if [[ ! -s "${INPUT_FINGERPRINT}" && ( -e "${STATE}/catalogue.done" || -e "${STATE}/count.done" ) ]]; then
    die "existing checkpoints have no input fingerprint; use a new OUT_ROOT rather than mixing catalogues"
  fi
  sha256sum "${SOURCE_BUILD}" "${FC_DIR}/${FC_PREFIX}.gtf" \
    "${FC_DIR}/${FC_PREFIX}.models.tsv" "${FC_DIR}/${FC_PREFIX}.flnc_count.txt" \
    "${CELL_UNIVERSE}" > "${fingerprint_tmp}"
  if [[ -s "${INPUT_FINGERPRINT}" ]]; then
    cmp -s "${INPUT_FINGERPRINT}" "${fingerprint_tmp}" || \
      die "input fingerprint changed after this output was started; use a new OUT_ROOT"
    rm -f "${fingerprint_tmp}"
  else
    mv "${fingerprint_tmp}" "${INPUT_FINGERPRINT}"
  fi
  if [[ ! -e "${CHAIN_OWNER}" ]]; then
    printf 'created %s by %s using %s\n' "$(date -Is)" "${SELF}" "${CHAIN_DRIVER}" > "${CHAIN_OWNER}"
  fi
}

check() {
  need "${SOURCE_BUILD}" "${FC_DIR}/${FC_PREFIX}.gtf" \
       "${FC_DIR}/${FC_PREFIX}.models.tsv" "${FC_DIR}/${FC_PREFIX}.flnc_count.txt" \
       "${CELL_UNIVERSE}" "${CHAIN_DRIVER}" "${RUNNER}"
  command -v "${PY_SC}" >/dev/null || die "Python is not executable: ${PY_SC}"
  "${PY_SC}" -m py_compile "${HERE}/isoform_matrix_builder_gencode.py" "${RUNNER}"

  local observed n_samples n_cells missing=0 f
  observed=$(awk -F'\t' 'NR>1{printf "%s%s", sep, $1; sep=" "} END{print ""}' "${SOURCE_BUILD}")
  [[ "${observed}" == "${EXPECTED_SAMPLES}" ]] || \
    die "sample list/order mismatch. Expected: ${EXPECTED_SAMPLES}; observed: ${observed}"
  n_samples=$(awk 'END{print NR-1}' "${SOURCE_BUILD}")
  [[ "${n_samples}" == "${EXPECTED_COUNT}" ]] || \
    die "expected ${EXPECTED_COUNT} samples, found ${n_samples}"

  while read -r f; do
    [[ -s "${f}" ]] || { echo "missing per-sample input: ${f}" >&2; missing=1; }
  done < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}
    {print $c["bam_dedup"]; print $c["umi_tsv"]; print $c["umi_index"]}' "${SOURCE_BUILD}")
  (( missing == 0 )) || die "one or more per-sample inputs are missing"

  n_cells=$(wc -l < "${CELL_UNIVERSE}")
  log "check OK (${RUN_LABEL}): ${n_samples} samples; ${n_cells} fixed matrix columns"
  log "FlightCollapse input: ${FC_DIR}/${FC_PREFIX}.gtf"
  log "assignment: exact FSM + suffix ISM + 3p_trunc/internal contiguous-chain rescue"
  log "disabled: historical bestmatch, exonic, mono_in_exon, NIC, NNC"
  log "output: ${OUT_ROOT}"
  log "note: this is the unfiltered barcode universe; true-cell filtering is a later step"
}

catalogue() {
  log "catalogue: hybrid all-model merge + splice-chain collapse start"
  env ROOT="${ROOT}" SOURCE_SAMPLES="${SOURCE_BUILD}" OUT_ROOT="${OUT_ROOT}" \
    FC_DIR="${FC_DIR}" FC_PREFIX="${FC_PREFIX}" CELL_UNIVERSE="${CELL_UNIVERSE}" \
    PY_SC="${PY_SC}" bash "${CHAIN_DRIVER}" catalogue
  need "${CHAIN_PREFIX}.gtf" "${CHAIN_PREFIX}_chain_members.tsv" \
       "${CHAIN_PREFIX}_chain_metadata.tsv" "${CHAIN_PREFIX}_chain_collapse_summary.txt"
  log "catalogue: done"
}

count() {
  need "${CHAIN_PREFIX}.gtf"
  if [[ -e "${STATE}/count.done" ]]; then
    log "count: completed checkpoint found; skipping"
    return
  fi
  log "count: 13-sample structural-rescue matrix start"
  env CATALOGUE="${CATALOGUE}" POOLED_ROOT="${ROOT}" OUT_ROOT="${OUT_ROOT}" \
    SAMPLES_TSV="${SOURCE_BUILD}" CELL_UNIVERSE="${CELL_UNIVERSE}" \
    MERGED_PREFIX="${CHAIN_PREFIX}" PYTHON_BIN="${PY_SC}" \
    ALLOW_ISM=1 FALLBACK_TIERS='3p_trunc internal' SOURCE_PRIORITY= \
    MONO_MAX_3P_DIFF=1000000000 THREADS=1 PYTHONUNBUFFERED=1 \
    "${PY_SC}" -u "${RUNNER}" all
  need "${MATRIX_PREFIX}_umi_corrected_isoform_matrix.mtx" \
       "${MATRIX_PREFIX}_cell_metadata.tsv" "${MATRIX_PREFIX}_assignment_report.tsv"
  touch "${STATE}/count.done"
  log "count: done"
}

all() {
  prepare_output
  exec 8>"${LOCK}"
  flock -n 8 || die "another ${RUN_LABEL} structural-rescue driver is running"
  echo "$$" > "${PID_FILE}"
  trap 'rc=$?; printf "\n===== STD13 STRUCTURAL-RESCUE EXIT: status=%s time=%s =====\n" "$rc" "$(date -Is)"; exit "$rc"' EXIT
  check
  catalogue
  count
}

start() {
  check
  prepare_output
  if ! flock -n "${LOCK}" -c true 2>/dev/null; then
    die "another ${RUN_LABEL} structural-rescue driver is already running"
  fi
  nohup setsid bash "${SELF}" all > "${LOG}" 2>&1 < /dev/null &
  echo "$!" > "${PID_FILE}"
  echo "Started ${RUN_LABEL} hybrid FSM+ISM+3p/internal matrix."
  echo "PID: $!"
  echo "Log: ${LOG}"
  echo "Follow with: tail -f ${LOG}"
}

status() {
  echo "${RUN_LABEL} hybrid FSM+ISM+3p/internal matrix"
  echo "output: ${OUT_ROOT}"
  if [[ -e "${LOCK}" ]] && ! flock -n "${LOCK}" -c true 2>/dev/null; then
    echo "driver: RUNNING"
  else
    echo "driver: not running"
  fi
  [[ -e "${STATE}/catalogue.done" ]] && echo "catalogue: done" || echo "catalogue: pending"
  [[ -e "${STATE}/count.done" ]] && echo "count: done" || echo "count: pending"
  if [[ -d "${OUT_ROOT}/samples" ]]; then
    printf 'completed samples: '
    find "${OUT_ROOT}/samples" -mindepth 2 -maxdepth 2 -name '*_assignment_report.tsv' -size +0c \
      -printf '%h\n' 2>/dev/null | sort -u | wc -l
  fi
  [[ -s "${LOG}" ]] && { echo "--- log tail"; tail -n 12 "${LOG}"; }
}

case "${1:-status}" in
  check) check ;;
  start) start ;;
  status) status ;;
  all) all ;;
  catalogue) check; catalogue ;;
  count) check; count ;;
  *) echo "usage: bash ${SELF} check|start|status|all|catalogue|count" >&2; exit 2 ;;
esac
