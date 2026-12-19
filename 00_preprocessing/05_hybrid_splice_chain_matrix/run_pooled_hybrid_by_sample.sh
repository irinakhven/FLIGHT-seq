#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
MODE=${1:-preflight}
CATALOGUE=${CATALOGUE:-stagefilt}
POOLED_ROOT=${POOLED_ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063}
OUT_ROOT=${OUT_ROOT:-${POOLED_ROOT}/hybrid_matrix_${CATALOGUE}}
PYTHON_BIN=${PYTHON_BIN:-python}
MERGED_PREFIX=${MERGED_PREFIX:-${OUT_ROOT}/catalogue/organoids_pooled_${CATALOGUE}_gencode_v49_joint}

trap 'rc=$?; printf "\n===== BY-SAMPLE PIPELINE EXIT: status=%s time=%s =====\n" "$rc" "$(date -Is)"; exit "$rc"' EXIT

case "${MODE}" in
  preflight|count|merge|all) ;;
  *) echo "Usage: $0 [preflight|count|merge|all]" >&2; exit 2 ;;
esac

# Counting processes write to fixed per-sample paths. Prevent a stale worker
# and a restarted run from writing the same checkpoint concurrently. The lock
# is released automatically if this shell exits or is killed.
if [[ "${MODE}" != preflight ]]; then
  mkdir -p "${OUT_ROOT}/logs"
  exec 9>"${OUT_ROOT}/logs/by_sample_pipeline.lock"
  if ! flock -n 9; then
    echo "Another pooled hybrid pipeline still holds ${OUT_ROOT}/logs/by_sample_pipeline.lock" >&2
    echo "Check its PID/process before restarting." >&2
    exit 1
  fi
fi

if [[ ! -s "${MERGED_PREFIX}.gtf" ]]; then
  if [[ "${MODE}" == preflight ]]; then
    CATALOGUE="${CATALOGUE}" POOLED_ROOT="${POOLED_ROOT}" OUT_ROOT="${OUT_ROOT}" \
      PYTHON_BIN="${PYTHON_BIN}" "${SCRIPT_DIR}/run_pooled_hybrid.sh" preflight
    echo "Merged catalogue will be built before counting."
    exit 0
  else
    echo "Merged catalogue absent; building it first."
    CATALOGUE="${CATALOGUE}" POOLED_ROOT="${POOLED_ROOT}" OUT_ROOT="${OUT_ROOT}" \
      PYTHON_BIN="${PYTHON_BIN}" "${SCRIPT_DIR}/run_pooled_hybrid.sh" merge
    [[ "${MODE}" == merge ]] && exit 0
  fi
fi

env CATALOGUE="${CATALOGUE}" POOLED_ROOT="${POOLED_ROOT}" \
  OUT_ROOT="${OUT_ROOT}" PYTHON_BIN="${PYTHON_BIN}" MERGED_PREFIX="${MERGED_PREFIX}" \
  "${PYTHON_BIN}" -u "${SCRIPT_DIR}/run_pooled_hybrid_by_sample.py" "${MODE}"
