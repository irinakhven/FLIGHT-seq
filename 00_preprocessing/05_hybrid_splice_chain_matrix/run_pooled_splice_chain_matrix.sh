#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
# Build one joint GENCODE + pooled-FlightCollapse splice-chain matrix for all 13 samples.
#
# The splice-chain catalogue implementation is deliberately taken from the
# 2026-09-25 organoid_matrix_pipeline requested for this analysis.  The pooled
# by-sample runner is used only for its checkpointing and low-memory execution.
#
# Usage:
#   bash run_pooled_splice_chain_matrix.sh check
#   bash run_pooled_splice_chain_matrix.sh start
#   bash run_pooled_splice_chain_matrix.sh status
#   bash run_pooled_splice_chain_matrix.sh all
#   bash run_pooled_splice_chain_matrix.sh catalogue|count|atlas
set -euo pipefail

SELF=$(readlink -f "${BASH_SOURCE[0]}")
PIPE_DIR=$(dirname "${SELF}")
CHAIN_DIR=${FLIGHTSEQ_ROOT}/00_preprocessing/05_hybrid_splice_chain_matrix

ROOT=${ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063}
GENCODE_GTF=${GENCODE_GTF:-${FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf}
SOURCE_SAMPLES=${SOURCE_SAMPLES:-${ROOT}/samples.tsv}
FC_DIR=${FC_DIR:-${ROOT}/pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt}
FC_PREFIX=${FC_PREFIX:-organoids_pooled.3endfilt.stagefilt}
FC_GTF=${FC_GTF:-${FC_DIR}/${FC_PREFIX}.gtf}
FC_MODELS=${FC_MODELS:-${FC_DIR}/${FC_PREFIX}.models.tsv}
FC_SUPPORT=${FC_SUPPORT:-${FC_DIR}/${FC_PREFIX}.flnc_count.txt}
CELL_UNIVERSE=${CELL_UNIVERSE:-${FC_DIR}/${FC_PREFIX}_cells.txt}
ATLAS_H5AD=${ATLAS_H5AD:-${ROOT}/fc_atlas_pipeline/fc_atlas/fc_n12_b05eb43a_stagefilt_dbcbce/atlas_iso.h5ad}

CATALOGUE=3endfilt_stagefilt_splice_chains
OUT_ROOT=${OUT_ROOT:-${ROOT}/hybrid_chain_matrix_3endfilt_stagefilt}
CAT_DIR=${OUT_ROOT}/catalogue
ALL_MODELS_PREFIX=${CAT_DIR}/organoids_pooled_3endfilt_stagefilt_gencode_v49_all_models
CHAIN_PREFIX=${CAT_DIR}/organoids_pooled_3endfilt_stagefilt_joint_splice_chains
COLLAPSE_SUPPORT=${CAT_DIR}/flightcollapse_support_with_prefixed_ids.tsv
MATRIX_PREFIX=${OUT_ROOT}/matrix/organoids_pooled_${CATALOGUE}_joint
ATLAS_PREFIX=${OUT_ROOT}/matrix_atlas_cells/organoids_pooled_${CATALOGUE}_joint_atlas_cells
STATE=${OUT_ROOT}/state
LOGS=${OUT_ROOT}/logs
OWNER=.created_by_run_pooled_splice_chain_matrix

PY_SC=${PY_SC:-python}
PY_ATLAS=${PY_ATLAS:-python}
MERGER=${CHAIN_DIR}/build_merged_catalogue.py
COLLAPSER=${CHAIN_DIR}/splice_chain_collapser/collapse_gtf_to_splice_chains.py
POOLED_RUNNER=${PIPE_DIR}/run_pooled_hybrid_by_sample.sh
ATLAS_FILTER=${PIPE_DIR}/filter_hybrid_to_atlas_cells.py
STAGES=(catalogue count atlas)
STAMP=$(date +%Y%m%d_%H%M%S)
STAGE_NAME=-

log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }
need() { local f; for f in "$@"; do [[ -s "${f}" ]] || die "missing/empty input: ${f}"; done; }
run() {
  printf '%s  [%s]  ' "$(date -Is)" "${STAGE_NAME}" >> "${LOGS}/commands.txt"
  printf '%q ' "$@" >> "${LOGS}/commands.txt"
  printf '\n' >> "${LOGS}/commands.txt"
  printf '+ '; printf '%q ' "$@"; printf '\n'
  "$@"
}

claim_output() {
  if [[ -e "${OUT_ROOT}" && ! -e "${OUT_ROOT}/${OWNER}" ]]; then
    die "${OUT_ROOT} exists but was not created by this script"
  fi
  mkdir -p "${OUT_ROOT}" "${CAT_DIR}" "${STATE}" "${LOGS}"
  [[ -e "${OUT_ROOT}/${OWNER}" ]] || printf 'created %s by %s\n' "$(date -Is)" "${SELF}" > "${OUT_ROOT}/${OWNER}"
}

write_manifest() {
  local out=${OUT_ROOT}/samples.build.tsv
  local old=${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB556_4_sreads_bcM0002--bcM0002/
  local new=${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB556_4_sreads_bcM0002--bcM0002_BD174a/
  OLD_PREFIX="${old}" NEW_PREFIX="${new}" awk 'BEGIN{FS=OFS="\t"; a=ENVIRON["OLD_PREFIX"]; b=ENVIRON["NEW_PREFIX"]}
    {for(i=1;i<=NF;i++) if(index($i,a)==1) $i=b substr($i,length(a)+1); print}' \
    "${SOURCE_SAMPLES}" > "${out}.tmp"
  mv "${out}.tmp" "${out}"
  local missing=0 f
  while read -r f; do
    [[ -s "${f}" ]] || { echo "missing per-sample input: ${f}" >&2; missing=1; }
  done < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}
    {print $c["bam_dedup"]; print $c["umi_tsv"]; print $c["umi_index"]}' "${out}")
  (( missing == 0 )) || die "one or more per-sample inputs are missing"
  BUILD_SAMPLES=${out}
}

check() {
  command -v "${PY_SC}" >/dev/null || die "Python is not executable: ${PY_SC}"
  command -v "${PY_ATLAS}" >/dev/null || die "Python is not executable: ${PY_ATLAS}"
  need "${GENCODE_GTF}" "${SOURCE_SAMPLES}" "${FC_GTF}" "${FC_MODELS}" "${FC_SUPPORT}" \
       "${CELL_UNIVERSE}" "${ATLAS_H5AD}" "${MERGER}" "${COLLAPSER}" \
       "${POOLED_RUNNER}" "${ATLAS_FILTER}"
  "${PY_SC}" -c 'import numpy,pandas,scipy,pysam,intervaltree'
  "${PY_ATLAS}" -c 'import numpy,anndata' 2>/dev/null || "${PY_ATLAS}" -c 'import numpy,h5py'
  "${PY_SC}" -m py_compile "${MERGER}" "${COLLAPSER}" "${PIPE_DIR}/isoform_matrix_builder_gencode.py"
  claim_output
  write_manifest
  local n_models n_cells n_samples
  n_models=$(awk -F'\t' '$3=="transcript"{n++} END{print n+0}' "${FC_GTF}")
  n_cells=$(wc -l < "${CELL_UNIVERSE}")
  n_samples=$(awk 'END{print NR-1}' "${BUILD_SAMPLES}")
  log "check OK: ${n_samples} samples; ${n_models} pooled FlightCollapse models; ${n_cells} cells"
  log "output: ${OUT_ROOT}"
}

stage_catalogue() {
  if [[ ! -s "${ALL_MODELS_PREFIX}.gtf" ]]; then
    run "${PY_SC}" -u "${MERGER}" "${GENCODE_GTF}" "${FC_GTF}" \
      --db-name flightcollapse --db-classification "${FC_MODELS}" \
      --db-support "${FC_SUPPORT}" --fuzzy 5 --keep-redundant \
      -o "${ALL_MODELS_PREFIX}"
  else
    log "reusing all-model catalogue: ${ALL_MODELS_PREFIX}.gtf"
  fi
  # build_merged_catalogue.py renames a FlightCollapse model to
  # flightcollapse:<id> when the same transcript ID exists in GENCODE. Supply
  # both spellings so representative selection still sees its pooled support.
  if [[ ! -s "${COLLAPSE_SUPPORT}" ]]; then
    awk 'BEGIN{FS=OFS="\t"} NR==1{print; next} {print; print "flightcollapse:" $1,$2}' \
      "${FC_SUPPORT}" > "${COLLAPSE_SUPPORT}.tmp"
    mv "${COLLAPSE_SUPPORT}.tmp" "${COLLAPSE_SUPPORT}"
  fi
  if [[ ! -s "${CHAIN_PREFIX}.gtf" ]]; then
    run "${PY_SC}" -u "${COLLAPSER}" "${ALL_MODELS_PREFIX}.gtf" \
      -o "${CHAIN_PREFIX}" --source-priority flightcollapse,gencode \
      --support "${COLLAPSE_SUPPORT}"
  else
    log "reusing chain catalogue: ${CHAIN_PREFIX}.gtf"
  fi
  need "${CHAIN_PREFIX}.gtf" "${CHAIN_PREFIX}_chain_members.tsv" \
       "${CHAIN_PREFIX}_chain_metadata.tsv" "${CHAIN_PREFIX}_chain_collapse_summary.txt"
}

stage_count() {
  need "${CHAIN_PREFIX}.gtf"
  write_manifest
  export CATALOGUE POOLED_ROOT="${ROOT}" OUT_ROOT MERGED_PREFIX="${CHAIN_PREFIX}"
  export SAMPLES_TSV="${BUILD_SAMPLES}" CELL_UNIVERSE PYTHON_BIN="${PY_SC}"
  # Match the original chain runner: monoexon units are union intervals, so the
  # ordinary 100-bp 3' cap must not reintroduce an end distinction.
  export SOURCE_PRIORITY= MONO_MAX_3P_DIFF=1000000000 THREADS=1 PYTHONUNBUFFERED=1
  run "${POOLED_RUNNER}" all
  need "${MATRIX_PREFIX}_umi_corrected_isoform_matrix.mtx" \
       "${MATRIX_PREFIX}_cell_metadata.tsv" "${MATRIX_PREFIX}_assignment_report.tsv"
}

stage_atlas() {
  need "${MATRIX_PREFIX}_umi_corrected_isoform_matrix.mtx"
  mkdir -p "$(dirname "${ATLAS_PREFIX}")"
  run "${PY_ATLAS}" -u "${ATLAS_FILTER}" --input-prefix "${MATRIX_PREFIX}" \
    --atlas-h5ad "${ATLAS_H5AD}" --output-prefix "${ATLAS_PREFIX}"
  need "${ATLAS_PREFIX}_filter_audit.json" "${ATLAS_PREFIX}_qc20_filter_audit.json"
}

run_stage() {
  local name=$1
  if [[ -e "${STATE}/${name}.done" ]]; then log "${name}: already done"; return; fi
  STAGE_NAME=${name}
  log "===== ${name}: start ====="
  "stage_${name}"
  touch "${STATE}/${name}.done"
  log "===== ${name}: done ====="
}

status() {
  echo "build: ${OUT_ROOT}"
  local p=${LOGS}/driver.pid
  if ! flock -n "${STATE}/driver.lock" -c true 2>/dev/null; then
    echo "driver: RUNNING (pipeline lock held)"
  elif [[ -s "${p}" ]] && kill -0 "$(cat "${p}")" 2>/dev/null; then
    echo "driver: RUNNING (pid $(cat "${p}"))"
  else
    echo "driver: not running"
  fi
  local s
  for s in "${STAGES[@]}"; do
    [[ -e "${STATE}/${s}.done" ]] && echo "  [done] ${s}" || echo "  [    ] ${s}"
  done
  [[ -s "${LOGS}/driver.log" ]] && { echo "--- ${LOGS}/driver.log"; tail -n 8 "${LOGS}/driver.log"; }
}

start() {
  check
  if [[ -s "${LOGS}/driver.pid" ]] && kill -0 "$(cat "${LOGS}/driver.pid")" 2>/dev/null; then
    die "driver already running with PID $(cat "${LOGS}/driver.pid")"
  fi
  nohup setsid bash "${SELF}" all > "${LOGS}/driver.log" 2>&1 < /dev/null &
  printf '%s\n' "$!" > "${LOGS}/driver.pid"
  echo "started PID $!"
  echo "log: ${LOGS}/driver.log"
  echo "follow: tail -f ${LOGS}/driver.log"
  echo "status: bash ${SELF} status"
}

all() {
  printf '%s\n' "$$" > "${LOGS}/driver.pid"
  exec 8> "${STATE}/driver.lock"
  flock -n 8 || die "another chain-matrix driver holds ${STATE}/driver.lock"
  trap 'rc=$?; printf "\n===== CHAIN DRIVER EXIT: status=%s time=%s =====\n" "$rc" "$(date -Is)"' EXIT
  check
  local s
  for s in "${STAGES[@]}"; do run_stage "${s}"; done
}

case "${1:-}" in
  check) check ;;
  start) start ;;
  status) status ;;
  all) all ;;
  catalogue|count|atlas)
    claim_output
    exec 8> "${STATE}/driver.lock"
    flock -n 8 || die "another chain-matrix driver is running"
    run_stage "$1"
    ;;
  *) sed -n '2,14p' "${SELF}"; exit 2 ;;
esac
