#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
MODE=${1:-preflight}
CATALOGUE=${CATALOGUE:-stagefilt}
# The pooled catalogue/index already occupy substantial RAM.  Each worker also
# accumulates a chromosome-sized molecule set, so one worker is the safe default
# on this host (the first 4-worker run was OOM-killed at scan startup).
THREADS=${THREADS:-1}
POOLED_ROOT=${POOLED_ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063}
POOLED_DIR=${POOLED_DIR:-${POOLED_ROOT}/pooled}
FC_DIR=${FC_DIR:-${POOLED_DIR}/flightcollapse_063_dedup}
GENCODE_GTF=${GENCODE_GTF:-${FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf}
SAMPLES_TSV=${SAMPLES_TSV:-${POOLED_ROOT}/samples.tsv}
BAM=${BAM:-${POOLED_DIR}/organoids_pooled.dedup.bam}
BARCODE_HEADER=${BARCODE_HEADER:-${POOLED_DIR}/organoids_pooled.dedup.umi_header.tsv}
UMI_INDEX=${UMI_INDEX:-${POOLED_DIR}/organoids_pooled.dedup.umi_index.npz}
FC_MODELS=${FC_MODELS:-${FC_DIR}/organoids_pooled.models.tsv}
# An explicitly empty FC_SUPPORT disables the optional support table.  This is
# useful for FlightCollapse releases whose models.tsv already contains support.
FC_SUPPORT=${FC_SUPPORT-${FC_DIR}/organoids_pooled.flnc_count.txt}
OUT_ROOT=${OUT_ROOT:-${POOLED_ROOT}/hybrid_matrix_${CATALOGUE}}

DEFAULT_PYTHON=python
if command -v "${DEFAULT_PYTHON}" >/dev/null; then
  PYTHON_BIN=${PYTHON_BIN:-${DEFAULT_PYTHON}}
else
  PYTHON_BIN=${PYTHON_BIN:-$(command -v python3)}
fi

case "${CATALOGUE}" in
  stagefilt)
    FC_GTF=${FC_GTF:-${FC_DIR}/organoids_pooled.stagefilt.gtf}
    CELL_UNIVERSE=${CELL_UNIVERSE:-${FC_DIR}/organoids_pooled.stagefilt_cells.txt}
    ;;
  all)
    FC_GTF=${FC_GTF:-${FC_DIR}/organoids_pooled.gtf}
    CELL_UNIVERSE=${CELL_UNIVERSE:-${FC_DIR}/organoids_pooled_cells.txt}
    ;;
  *)
    [[ -n "${FC_GTF:-}" && -n "${CELL_UNIVERSE:-}" ]] || {
      echo "Custom CATALOGUE=${CATALOGUE} requires FC_GTF and CELL_UNIVERSE" >&2
      exit 2
    }
    ;;
esac

MERGED_PREFIX=${MERGED_PREFIX:-${OUT_ROOT}/catalogue/organoids_pooled_${CATALOGUE}_gencode_v49_joint}
OUTPUT_PREFIX=${OUTPUT_PREFIX:-${OUT_ROOT}/matrix/organoids_pooled_${CATALOGUE}_joint}
LOG_DIR=${LOG_DIR:-${OUT_ROOT}/logs}

case "${MODE}" in
  preflight|merge|count|all) ;;
  *) echo "Usage: $0 [preflight|merge|count|all]" >&2; exit 2 ;;
esac

trap 'rc=$?; printf "\n===== PIPELINE EXIT: status=%s time=%s =====\n" "$rc" "$(date -Is)"; exit "$rc"' EXIT

require_file() {
  [[ -f "$1" ]] || { echo "Missing input: $1" >&2; exit 1; }
}

for input in "${GENCODE_GTF}" "${SAMPLES_TSV}" "${BAM}" "${BARCODE_HEADER}" \
             "${UMI_INDEX}" "${FC_GTF}" "${FC_MODELS}" \
             "${CELL_UNIVERSE}"; do
  require_file "${input}"
done
[[ -z "${FC_SUPPORT}" ]] || require_file "${FC_SUPPORT}"
[[ -f "${BAM}.bai" || -f "${BAM%.bam}.bai" || -f "${BAM}.csi" ]] || {
  echo "Missing BAM index for ${BAM}" >&2
  exit 1
}
command -v "${PYTHON_BIN}" >/dev/null || { echo "Python is not executable: ${PYTHON_BIN}" >&2; exit 1; }
"${PYTHON_BIN}" -c 'import numpy, pandas, scipy, pysam, intervaltree'
"${PYTHON_BIN}" -m py_compile \
  "${SCRIPT_DIR}/build_merged_catalogue.py" \
  "${SCRIPT_DIR}/isoform_matrix_builder_gencode.py" \
  "${SCRIPT_DIR}/isoform_matrix_builder_joint.py" \
  "${SCRIPT_DIR}/write_cell_metadata.py"
if command -v samtools >/dev/null; then
  samtools quickcheck -v "${BAM}"
fi

N_SAMPLES=$(awk 'END {print NR-1}' "${SAMPLES_TSV}")
N_CELLS=$(wc -l < "${CELL_UNIVERSE}")
echo "Preflight OK: ${N_SAMPLES} samples; ${N_CELLS} fixed matrix columns"
echo "Catalogue: ${CATALOGUE} (${FC_GTF})"
echo "Reference: ${GENCODE_GTF}"
echo "Output root: ${OUT_ROOT}"
echo "Python: ${PYTHON_BIN} ($(${PYTHON_BIN} -V 2>&1))"

if [[ "${MODE}" == preflight ]]; then
  exit 0
fi

mkdir -p "${OUT_ROOT}/catalogue" "${OUT_ROOT}/matrix" "${LOG_DIR}"

COMMON=(
  "${BARCODE_HEADER}" "${BAM}" "${FC_GTF}" "${GENCODE_GTF}"
  --flightcollapse-models "${FC_MODELS}"
  --merged-prefix "${MERGED_PREFIX}"
  -o "${OUTPUT_PREFIX}"
  -t "${THREADS}"
  --umi-index "${UMI_INDEX}"
  --cell-universe "${CELL_UNIVERSE}"
)
[[ -z "${FC_SUPPORT}" ]] || COMMON+=(--flightcollapse-support "${FC_SUPPORT}")
[[ "${KEEP_REDUNDANT:-0}" == 1 ]] && COMMON+=(--keep-redundant)
[[ -z "${SOURCE_PRIORITY:-}" ]] || COMMON+=(--source-priority "${SOURCE_PRIORITY}")

if [[ "${MODE}" == merge ]]; then
  "${PYTHON_BIN}" -u "${SCRIPT_DIR}/isoform_matrix_builder_joint.py" \
    "${COMMON[@]}" --merge-only
  exit 0
fi

if [[ "${MODE}" == count ]]; then
  "${PYTHON_BIN}" -u "${SCRIPT_DIR}/isoform_matrix_builder_joint.py" \
    "${COMMON[@]}" --count-only
else
  "${PYTHON_BIN}" -u "${SCRIPT_DIR}/isoform_matrix_builder_joint.py" \
    "${COMMON[@]}"
fi

"${PYTHON_BIN}" "${SCRIPT_DIR}/write_cell_metadata.py" \
  --cells "${OUTPUT_PREFIX}_cells.txt" \
  --samples "${SAMPLES_TSV}" \
  --output "${OUTPUT_PREFIX}_cell_metadata.tsv"

cp -p "${SAMPLES_TSV}" "${OUT_ROOT}/samples.tsv"
echo "Completed: ${OUTPUT_PREFIX}_*"
