#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -euo pipefail

HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
export ROOT=${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063
export RUN_LABEL=all19
export RUN_SLUG=all19
export EXPECTED_COUNT=19
export EXPECTED_SAMPLES='BD174a BD180c BD180c_ribodepleted BD201c BD67 BD14 BD166b BD206a BD207a BD208a BD70 BD45_FS_ctrl BD46 BD117c BD154 BD132 BD176c BD178b BD209c'
export SOURCE_BUILD=${ROOT}/hybrid_matrix_3endfilt_stagefilt/samples.build.tsv
export OUT_ROOT=${ROOT}/hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial

exec bash "${HERE}/run_std13_hybrid_fsm_ism_partial.sh" "${1:-status}"
