#!/usr/bin/env bash
# Build the two pass-1-only matrices needed by the four-way assignment comparison:
#   1. GENCODE v49, exact splice-chain/monoexon matching only
#   2. joint GENCODE + pooled FlightCollapse splice-chain catalogue, same rule
#
# The established atlas has 31,583 cells from 12 samples (BD14 is not in it), so
# this runner fixes the matrix columns to those cells from the outset. It still
# scans each BAM, but avoids materialising another 2.29-million-column matrix.
#
# Usage:
#   bash run_strict_assignment_comparison.sh check
#   bash run_strict_assignment_comparison.sh all
#   bash run_strict_assignment_comparison.sh status
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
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
GENCODE_GTF=${GENCODE_GTF:-${FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf}

CHAIN_OUT=${CHAIN_OUT:-${ROOT}/hybrid_chain_matrix_3endfilt_stagefilt_strict}
GENCODE_OUT=${GENCODE_OUT:-${ROOT}/gencode_matrix_v49_strict}
STATE_ROOT=${STATE_ROOT:-${ROOT}/assignment_mode_strict_runs}
MANIFEST=${STATE_ROOT}/samples.atlas12.tsv
LOG=${STATE_ROOT}/strict_driver.log
LOCK=${STATE_ROOT}/strict_driver.lock

RUNNER=${HERE}/run_pooled_hybrid_by_sample.py
FILTER=${HERE}/filter_hybrid_to_atlas_cells.py

die() { echo "ERROR: $*" >&2; exit 1; }
need() { local p; for p in "$@"; do [[ -s "${p}" ]] || die "missing/empty input: ${p}"; done; }
log() { echo "[$(date '+%F %T')] $*" | tee -a "${LOG}"; }

make_manifest() {
  mkdir -p "${STATE_ROOT}"
  awk -F'\t' 'BEGIN{OFS="\t"} NR==1 || $1!="BD14"' "${SOURCE_SAMPLES}" > "${MANIFEST}.tmp"
  mv "${MANIFEST}.tmp" "${MANIFEST}"
}

check() {
  need "${SOURCE_SAMPLES}" "${ATLAS_H5AD}" "${ATLAS_CELLS}" "${CHAIN_GTF}" \
       "${GENCODE_GTF}" "${RUNNER}" "${FILTER}"
  command -v "${PY_SC}" >/dev/null || die "Python is not executable: ${PY_SC}"
  command -v "${PY_ATLAS}" >/dev/null || die "Python is not executable: ${PY_ATLAS}"
  make_manifest
  "${PY_SC}" -m py_compile "${HERE}/isoform_matrix_builder_gencode.py" "${RUNNER}"
  local ns nc
  ns=$(awk 'END{print NR-1}' "${MANIFEST}")
  nc=$(wc -l < "${ATLAS_CELLS}")
  [[ "${ns}" == 12 ]] || die "expected 12 atlas samples, found ${ns}"
  [[ "${nc}" == 31583 ]] || die "expected 31,583 atlas cells, found ${nc}"
  log "check OK: ${ns} samples; ${nc} fixed atlas cells; strict fallback=none"
}

run_one() {
  local label=$1 out=$2 catalogue=$3 gtf=$4 mono_cap=$5
  local matrix=${out}/matrix/organoids_pooled_${catalogue}_joint
  local atlas=${out}/matrix_atlas_cells/organoids_pooled_${catalogue}_joint_atlas_cells
  local done=${out}/state/strict.done
  mkdir -p "${out}/state" "${out}/logs" "$(dirname "${atlas}")"
  if [[ ! -e "${done}" ]]; then
    log "${label}: strict counting + merge start"
    env POOLED_ROOT="${ROOT}" OUT_ROOT="${out}" CATALOGUE="${catalogue}" \
      SAMPLES_TSV="${MANIFEST}" CELL_UNIVERSE="${ATLAS_CELLS}" \
      MERGED_PREFIX="${gtf%.gtf}" PYTHON_BIN="${PY_SC}" \
      FALLBACK_TIERS=none SOURCE_PRIORITY= MONO_MAX_3P_DIFF="${mono_cap}" \
      PYTHONUNBUFFERED=1 "${PY_SC}" -u "${RUNNER}" all \
      2>&1 | tee -a "${out}/logs/driver.log"
    touch "${done}"
    log "${label}: strict counting + merge done"
  else
    log "${label}: strict matrix already done; skipping count"
  fi
  need "${matrix}_umi_corrected_isoform_matrix.mtx" "${matrix}_cell_metadata.tsv"
  if [[ ! -s "${atlas}_qc20_filter_audit.json" ]]; then
    log "${label}: atlas annotation/QC20 start"
    "${PY_ATLAS}" -u "${FILTER}" --input-prefix "${matrix}" \
      --atlas-h5ad "${ATLAS_H5AD}" --output-prefix "${atlas}" \
      2>&1 | tee -a "${out}/logs/atlas_filter.log"
    log "${label}: atlas annotation/QC20 done"
  fi
}

status() {
  echo "strict comparison runs"
  if ! flock -n "${LOCK}" -c true 2>/dev/null; then echo "driver: RUNNING"; else echo "driver: not running"; fi
  local p
  for p in "${GENCODE_OUT}" "${CHAIN_OUT}"; do
    printf '%s: ' "${p}"
    [[ -e "${p}/state/strict.done" ]] && printf 'count=done ' || printf 'count=pending '
    find "${p}/matrix_atlas_cells" -maxdepth 1 -name '*_qc20_filter_audit.json' -size +0c -print -quit 2>/dev/null | grep -q . \
      && echo 'atlas=done' || echo 'atlas=pending'
  done
  [[ -s "${LOG}" ]] && tail -n 8 "${LOG}"
}

all() {
  mkdir -p "${STATE_ROOT}"
  exec 8>"${LOCK}"
  flock -n 8 || die "another strict-comparison driver is running"
  check
  # The ordinary 100-bp monoexon 3' cap is appropriate for transcript-level
  # GENCODE. Chain catalogue monoexon rows are union intervals, so use the same
  # effectively-unbounded cap as the completed bestmatch chain run.
  run_one gencode_strict "${GENCODE_OUT}" gencode_v49_strict "${GENCODE_GTF}" 100
  run_one hybrid_chain_strict "${CHAIN_OUT}" 3endfilt_stagefilt_splice_chains_strict "${CHAIN_GTF}" 1000000000
  log "all strict comparison matrices complete"
}

case "${1:-status}" in
  check) check ;;
  status) status ;;
  all) all ;;
  *) echo "usage: bash ${SELF} check|all|status" >&2; exit 2 ;;
esac
