#!/usr/bin/env bash
# Source this from the checkout or from a workflow launcher.
FLIGHTSEQ_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
: "${FLIGHTSEQ_DATA:=$FLIGHTSEQ_ROOT/data}"
case "$FLIGHTSEQ_DATA" in
  /*) ;;
  *) FLIGHTSEQ_DATA="$PWD/$FLIGHTSEQ_DATA" ;;
esac
_flightseq_conda_exe=${CONDA_EXE:-}
: "${FLIGHTSEQ_CONDA_ROOT:=${MAMBA_ROOT_PREFIX:-${_flightseq_conda_exe%/bin/conda}}}"
unset _flightseq_conda_exe
export FLIGHTSEQ_ROOT FLIGHTSEQ_DATA FLIGHTSEQ_CONDA_ROOT
