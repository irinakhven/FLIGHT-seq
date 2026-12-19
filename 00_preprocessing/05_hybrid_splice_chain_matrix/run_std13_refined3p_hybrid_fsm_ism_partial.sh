#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -euo pipefail

HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
export ROOT=${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_std13_063
export RUN_LABEL='std13 refined-3p v2'
export RUN_SLUG=std13_refined3p_v2
export EXPECTED_COUNT=13
export EXPECTED_SAMPLES='BD174a BD180c BD201c BD14 BD166b BD206a BD45_FS_ctrl BD46 BD117c BD154 BD132 BD176c BD209c'
export SOURCE_BUILD=${ROOT}/hybrid_matrix_3endfilt_stagefilt/samples.build.tsv
export OUT_ROOT=${ROOT}/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial_refined3p_v2

exec bash "${HERE}/run_std13_hybrid_fsm_ism_partial.sh" "${1:-status}"
