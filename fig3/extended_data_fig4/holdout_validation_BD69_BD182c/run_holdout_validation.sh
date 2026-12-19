#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# Hold-out validation of the all19 pooled catalogue / atlas with libraries never used to build them
# (default BD69, BD182c). All settings live in hv_config.py.
#
# Usage:  bash run_holdout_validation.sh <stage>
#   check       inputs, python environments, atlas package versions; creates nothing
#   start       run `all` under nohup (survives logout); prints pid + log
#   status      which stages are done, log tail
#   all         count -> libraries -> ends -> project -> timecourse -> figure (skips stages already done)
#   count       hold-out matrices against the all19 splice-chain catalogue, same counter + flags   (~35 min/sample)
#   libraries   same cell QC + pseudobulk + assignment table for all 21 libraries                   (~20 min)
#   ends        re-score all19 3'-end decisions with hold-out molecules                            (~1 h, END_WORKERS)
#   project     map hold-out cells onto the frozen atlas + LOSO comparators                         (~30 min, ~20 GB RAM)
#   timecourse  chain detection vs depth-matched in-sample libraries; maturation placement         (minutes)
#   figure      supplementary figure + panel data + legend                                         (minutes)
#   redo <stage>  move that stage's outputs to superseded_<stamp>/ and run it again
set -euo pipefail

SELF=$(readlink -f "${BASH_SOURCE[0]}")
HERE=$(dirname "${SELF}")
PY_SC=${PY_SC:-python}       # pysam, numpy, pandas, scipy
PY_ATLAS=${PY_ATLAS:-python}  # scanpy, harmonypy (atlas versions)
STAGES=(count libraries ends project timecourse figure)

# accept a conda env folder as well as its python; stop early with a clear message otherwise
resolve_py() {
  local name=$1 p=$2
  [[ -d "${p}" && -x "${p}/bin/python" ]] && p=${p}/bin/python
  command -v "${p}" || { echo "ERROR: ${name}=${p} is not a python executable (unset ${name} or point it to <env>/bin/python)" >&2; exit 1; }
}
PY_SC=$(resolve_py PY_SC "${PY_SC}")
PY_ATLAS=$(resolve_py PY_ATLAS "${PY_ATLAS}")
echo "PY_SC=${PY_SC}"; echo "PY_ATLAS=${PY_ATLAS}"

cfg() { "${PY_SC}" "${HERE}/hv_config.py" get "$1"; }
OUT_ROOT=$(cfg OUT_ROOT)
STATE=${OUT_ROOT}/state
LOGS=${OUT_ROOT}/logs
LOG=${LOGS}/driver.log
OWNER=${OUT_ROOT}/.created_by_run_holdout_validation

log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }
need() { local f; for f in "$@"; do [[ -s "${f}" ]] || die "missing/empty input: ${f}"; done; }
py_for() { case "$1" in project|figure) echo "${PY_ATLAS}" ;; *) echo "${PY_SC}" ;; esac; }

check() {
  [[ -x "${PY_SC}" ]] || die "PY_SC not executable: ${PY_SC}"
  [[ -x "${PY_ATLAS}" ]] || die "PY_ATLAS not executable: ${PY_ATLAS} (set PY_ATLAS=... to the env with scanpy/harmonypy)"
  need "$(cfg IN_SAMPLES_TSV)" "$(cfg CATALOGUE_GTF)" "$(cfg END_DECISIONS)" "$(cfg ATLAS_H5AD)" \
       "$(cfg COUNTER)" "$(cfg FASTA)" "$(cfg END_EVALUATOR)"
  while IFS=$'\t' read -r s umi bam idx cells; do
    need "${umi}" "${bam}" "${idx}" "${cells}"
    [[ -s "${bam}.bai" || -s "${bam%.bam}.bai" ]] || die "no BAM index for ${bam}"
    log "hold-out ${s}: inputs OK ($(wc -l < "${cells}") barcodes in cell universe)"
  done < <("${PY_SC}" "${HERE}/hv_config.py" holdouts)
  local mroot; mroot=$(cfg MATRIX_ROOT)
  local n; n=$(find "${mroot}/samples" -name '*_joint_umi_corrected_isoform_matrix.mtx' | wc -l)
  [[ "${n}" -ge 19 ]] || die "expected 19 in-sample matrices under ${mroot}/samples, found ${n}"
  "${PY_SC}" -c "import numpy, pandas, scipy, pysam, intervaltree" || die "PY_SC lacks numpy/pandas/scipy/pysam/intervaltree"
  "${PY_ATLAS}" - "$(cfg ATLAS_JSON)" <<'PY' || die "PY_ATLAS check failed"
import json, sys
from importlib.metadata import version
want = json.load(open(sys.argv[1]))["software"]
import scanpy, anndata, harmonypy, sklearn, matplotlib  # noqa: F401
bad = {k: (version(k), v) for k, v in want.items() if k in
       ("scanpy", "anndata", "numpy", "scipy", "harmonypy", "scikit-learn", "umap-learn") and version(k) != v}
if bad:
    print("WARNING: versions differ from the atlas build (have, built-with):", bad)
    print("         `project` stops if the rebuilt PCA does not reproduce the atlas X_pca")
else:
    print("PY_ATLAS matches the atlas build versions")
PY
  "${PY_SC}" -m py_compile "${HERE}"/hv_*.py
  log "check OK; output root: ${OUT_ROOT}"
}

claim() {
  if [[ -e "${OUT_ROOT}" && ! -e "${OWNER}" ]]; then die "${OUT_ROOT} exists but was not created by this script"; fi
  mkdir -p "${OUT_ROOT}" "${STATE}" "${LOGS}"
  [[ -e "${OWNER}" ]] || printf 'created %s by %s\n' "$(date -Is)" "${SELF}" > "${OWNER}"
  cp "${HERE}/hv_config.py" "${LOGS}/hv_config.used.$(date +%Y%m%d_%H%M%S).py"
}

stage_count() {
  local counter catalogue args samples
  counter=$(cfg COUNTER); catalogue=$(cfg CATALOGUE_GTF); args=$(cfg COUNT_ARGS); samples=$(cfg samples)
  while IFS=$'\t' read -r s umi bam idx cells; do
    local prefix=${samples}/${s}/${s}_joint
    if [[ -s "${prefix}_assignment_report.tsv" && -s "${prefix}_umi_corrected_isoform_matrix.mtx" ]]; then
      log "count ${s}: complete, skipping"; continue
    fi
    mkdir -p "${samples}/${s}"
    log "count ${s}: start (log ${LOGS}/count_${s}.log)"
    # shellcheck disable=SC2086
    "${PY_SC}" -u "${counter}" "${umi}" "${bam}" "${catalogue}" -o "${prefix}" ${args} \
      --umi-index "${idx}" --cell-universe "${cells}" > "${LOGS}/count_${s}.log" 2>&1 \
      || die "count ${s} failed; see ${LOGS}/count_${s}.log"
    log "count ${s}: done"
  done < <("${PY_SC}" "${HERE}/hv_config.py" holdouts)
}

run_stage() {
  local st=$1
  [[ -e "${STATE}/${st}.done" ]] && { log "${st}: done earlier, skipping"; return; }
  log "===== ${st}: start ====="
  if [[ "${st}" == count ]]; then stage_count
  elif ! "$(py_for "${st}")" -u "${HERE}/hv_${st}.py" 2>&1 | tee "${LOGS}/${st}.log"; then
    die "${st} failed; see ${LOGS}/${st}.log"
  fi
  touch "${STATE}/${st}.done"
  log "===== ${st}: done ====="
}

redo() {
  local st=$1 dir stamp; stamp=$(date +%Y%m%d_%H%M%S)
  case "${st}" in count) dir=$(cfg samples) ;; libraries) dir=$(cfg libs) ;; ends|project|timecourse|figure) dir=$(cfg "${st}") ;;
    *) die "unknown stage ${st}" ;; esac
  mkdir -p "${OUT_ROOT}/superseded_${stamp}"
  [[ -e "${dir}" ]] && mv "${dir}" "${OUT_ROOT}/superseded_${stamp}/"
  rm -f "${STATE}/${st}.done"
  log "${st}: previous outputs moved to superseded_${stamp}/"
  run_stage "${st}"
}

all() {
  claim
  exec 9>"${STATE}/driver.lock"
  flock -n 9 || die "another hold-out validation driver is running"
  check
  for st in "${STAGES[@]}"; do run_stage "${st}"; done
  log "all stages done; figure: $(cfg figure)/SuppFig_holdout_validation.pdf"
}

status() {
  echo "output: ${OUT_ROOT}"
  for st in "${STAGES[@]}"; do [[ -e "${STATE}/${st}.done" ]] && echo "  ${st}: done" || echo "  ${st}: pending"; done
  [[ -s "${LOG}" ]] && { echo "--- ${LOG}"; tail -n 15 "${LOG}"; }
}

case "${1:-status}" in
  check) check ;;
  start) check; claim; nohup setsid bash "${SELF}" all > "${LOG}" 2>&1 < /dev/null & echo "pid $!; log ${LOG}"; echo "follow: tail -f ${LOG}" ;;
  status) status ;;
  all) all ;;
  count|libraries|ends|project|timecourse|figure) claim; check; run_stage "$1" ;;
  redo) claim; redo "${2:?stage}" ;;
  *) echo "usage: bash ${SELF} check|start|status|all|count|libraries|ends|project|timecourse|figure|redo <stage>" >&2; exit 2 ;;
esac
