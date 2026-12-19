#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# Build splice-chain × cell matrices without changing the existing model pipeline.
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
MODE=${1:-all}
OUT_ROOT=${2:-"${SCRIPT_DIR}/chain_results"}
MANIFEST=${MANIFEST:-"${SCRIPT_DIR}/samples.tsv"}
GENCODE_GTF=${GENCODE_GTF:-${FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf}
THREADS=${THREADS:-8}
SAMPLE=${SAMPLE:-}
DRY_RUN=${DRY_RUN:-0}
REUSE_CATALOGUES=${REUSE_CATALOGUES:-1}
PREFLIGHT_ONLY=${PREFLIGHT_ONLY:-0}
# Optional root of a completed pipeline whose samples/<sample>/cache directory
# contains <sample>.chainidx.npz. Reusing it avoids rebuilding a 0.8–1.4 GB
# barcode/UMI index for each sample.
EXISTING_CACHE_ROOT=${EXISTING_CACHE_ROOT:-}
DEFAULT_PYTHON=python
if command -v "${DEFAULT_PYTHON}" >/dev/null; then
  PYTHON_BIN=${PYTHON_BIN:-${DEFAULT_PYTHON}}
else
  PYTHON_BIN=${PYTHON_BIN:-$(command -v python3)}
fi

COLLAPSER="${SCRIPT_DIR}/collapse_gtf_to_splice_chains.py"
MERGER="${SCRIPT_DIR}/../build_merged_catalogue.py"
COUNTER="${SCRIPT_DIR}/../isoform_matrix_builder_gencode.py"

case "${MODE}" in
  all|gencode|joint) ;;
  *) echo "Usage: $0 [all|gencode|joint] [output_directory]" >&2; exit 2 ;;
esac

run_cmd() {
  printf '+ '
  printf '%q ' "$@"
  printf '\n'
  if [[ "${DRY_RUN}" != 1 ]]; then
    "$@"
  fi
}

valid_matrix() {
  local prefix=$1
  [[ -s "${prefix}_umi_corrected_isoform_matrix.mtx" &&
     -s "${prefix}_cells.txt" &&
     -s "${prefix}_isoforms.txt" &&
     -s "${prefix}_assignment_report.tsv" &&
     -s "${prefix}_isoform_reason_counts.tsv" &&
     -s "${prefix}_umi_correction_summary.txt" ]]
}

preflight_manifest() {
  local n=0 sample barcode_tsv bam fc_gtf fc_models fc_support manifest_umi_cache
  local -A seen=()
  echo "Preflighting all selected samples before starting work..."
  while IFS=$'\t' read -r sample barcode_tsv bam fc_gtf fc_models fc_support manifest_umi_cache; do
    [[ "${sample}" == sample ]] && continue
    [[ -z "${sample}" ]] && continue
    [[ -n "${SAMPLE}" && "${sample}" != "${SAMPLE}" ]] && continue
    [[ -z "${seen[${sample}]:-}" ]] || {
      echo "Duplicate sample in manifest: ${sample}" >&2
      return 1
    }
    seen[${sample}]=1
    n=$((n + 1))

    for input in "${barcode_tsv}" "${bam}" "${fc_gtf}" "${fc_models}" "${fc_support}"; do
      [[ -s "${input}" ]] || {
        echo "Missing or empty input for ${sample}: ${input}" >&2
        return 1
      }
    done
    if [[ ! -s "${bam}.bai" && ! -s "${bam}.csi" &&
          ! -s "${bam%.bam}.bai" && ! -s "${bam%.bam}.csi" ]]; then
      echo "Missing or empty BAM index for ${sample}: ${bam}" >&2
      return 1
    fi
    if [[ -n "${manifest_umi_cache:-}" && ! -s "${manifest_umi_cache}" ]]; then
      echo "Manifest cache is missing or empty for ${sample}: ${manifest_umi_cache}" >&2
      return 1
    fi
    if command -v samtools >/dev/null 2>&1; then
      samtools quickcheck "${bam}" || {
        echo "BAM quickcheck failed for ${sample}: ${bam}" >&2
        return 1
      }
    fi
  done < "${MANIFEST}"
  [[ "${n}" -gt 0 ]] || {
    echo "No manifest rows selected${SAMPLE:+ for SAMPLE=${SAMPLE}}" >&2
    return 1
  }
  echo "Preflight passed: ${n} sample(s) selected."
}

for required in "${COLLAPSER}" "${MERGER}" "${COUNTER}" "${GENCODE_GTF}" "${MANIFEST}"; do
  [[ -f "${required}" ]] || { echo "Missing required file: ${required}" >&2; exit 1; }
done
command -v "${PYTHON_BIN}" >/dev/null || { echo "Python is not executable: ${PYTHON_BIN}" >&2; exit 1; }
"${PYTHON_BIN}" -c 'import pandas, numpy, scipy, pysam, intervaltree' || {
  echo "Python environment lacks a required package: ${PYTHON_BIN}" >&2
  exit 1
}

preflight_manifest
if [[ "${PREFLIGHT_ONLY}" == 1 ]]; then
  echo "Preflight-only run complete."
  exit 0
fi

mkdir -p "${OUT_ROOT}/catalogues"
GENCODE_CHAIN_PREFIX="${OUT_ROOT}/catalogues/gencode_v49_splice_chains"
GENCODE_CHAIN_GTF="${GENCODE_CHAIN_PREFIX}.gtf"

echo "===== SPLICE-CHAIN MATRIX PIPELINE: $(date -Is) ====="
echo "Mode: ${MODE}"
echo "Manifest: ${MANIFEST}"
echo "Output: ${OUT_ROOT}"
echo "Python: ${PYTHON_BIN}"

# The GENCODE chain catalogue is sample-independent and is built once.
if [[ "${MODE}" == all || "${MODE}" == gencode ]]; then
  if [[ "${REUSE_CATALOGUES}" != 1 || ! -s "${GENCODE_CHAIN_GTF}" ]]; then
    run_cmd "${PYTHON_BIN}" -u "${COLLAPSER}" "${GENCODE_GTF}" \
      -o "${GENCODE_CHAIN_PREFIX}" --source-priority gencode
  else
    echo "Reusing GENCODE chain catalogue: ${GENCODE_CHAIN_GTF}"
  fi
fi

while IFS=$'\t' read -r sample barcode_tsv bam fc_gtf fc_models fc_support manifest_umi_cache; do
  [[ "${sample}" == sample ]] && continue
  [[ -n "${SAMPLE}" && "${sample}" != "${SAMPLE}" ]] && continue

  for input in "${barcode_tsv}" "${bam}" "${fc_gtf}" "${fc_models}" "${fc_support}"; do
    [[ -f "${input}" ]] || { echo "Missing input for ${sample}: ${input}" >&2; exit 1; }
  done
  if [[ ! -f "${bam}.bai" && ! -f "${bam}.csi" &&
        ! -f "${bam%.bam}.bai" && ! -f "${bam%.bam}.csi" ]]; then
    echo "Missing BAM index for ${sample}: ${bam}" >&2
    exit 1
  fi

  sample_dir="${OUT_ROOT}/${sample}"
  mkdir -p "${sample_dir}/gencode_chains" "${sample_dir}/joint_chains" "${sample_dir}/cache"
  umi_cache="${sample_dir}/cache/${sample}_barcode_umi_index.npz"
  existing_cache="${EXISTING_CACHE_ROOT}/samples/${sample}/cache/${sample}.chainidx.npz"
  if [[ -n "${manifest_umi_cache:-}" ]]; then
    [[ -s "${manifest_umi_cache}" ]] || {
      echo "Manifest cache is missing or empty for ${sample}: ${manifest_umi_cache}" >&2
      exit 1
    }
    umi_cache="${manifest_umi_cache}"
    echo "Reusing manifest barcode/UMI cache: ${umi_cache}"
  elif [[ -n "${EXISTING_CACHE_ROOT}" && -s "${existing_cache}" ]]; then
    umi_cache="${existing_cache}"
    echo "Reusing barcode/UMI cache: ${umi_cache}"
  fi
  echo
  echo "===== ${sample} (${MODE}) ====="

  if [[ "${MODE}" == all || "${MODE}" == gencode ]]; then
    gencode_out="${sample_dir}/gencode_chains/${sample}_gencode_chain"
    if valid_matrix "${gencode_out}"; then
      echo "[have] ${sample} GENCODE chain matrix"
    else
      run_cmd "${PYTHON_BIN}" -u "${COUNTER}" \
        "${barcode_tsv}" "${bam}" "${GENCODE_CHAIN_GTF}" \
        -o "${gencode_out}" \
        -t "${THREADS}" --fallback-tiers bestmatch \
        --mono-max-3p-diff 1000000000 --umi-index "${umi_cache}"
      if [[ "${DRY_RUN}" != 1 ]]; then
        valid_matrix "${gencode_out}" || {
          echo "Incomplete GENCODE chain output for ${sample}" >&2
          exit 1
        }
      fi
    fi
  fi

  if [[ "${MODE}" == all || "${MODE}" == joint ]]; then
    merged_prefix="${sample_dir}/joint_chains/${sample}_joint_all_models"
    merged_gtf="${merged_prefix}.gtf"
    chain_prefix="${sample_dir}/joint_chains/${sample}_joint_splice_chains"
    chain_gtf="${chain_prefix}.gtf"

    # --keep-redundant is essential here: a same-chain FC model must be present
    # so the chain representative can genuinely follow FC-first priority.
    if [[ "${REUSE_CATALOGUES}" != 1 || ! -s "${merged_gtf}" ]]; then
      run_cmd "${PYTHON_BIN}" -u "${MERGER}" \
        "${GENCODE_GTF}" "${fc_gtf}" --db-name flightcollapse \
        --db-classification "${fc_models}" --db-support "${fc_support}" \
        --fuzzy 5 --keep-redundant -o "${merged_prefix}"
    else
      echo "Reusing all-model joint catalogue: ${merged_gtf}"
    fi

    if [[ "${REUSE_CATALOGUES}" != 1 || ! -s "${chain_gtf}" ]]; then
      run_cmd "${PYTHON_BIN}" -u "${COLLAPSER}" "${merged_gtf}" \
        -o "${chain_prefix}" --source-priority flightcollapse,gencode \
        --support "${fc_support}"
    else
      echo "Reusing joint chain catalogue: ${chain_gtf}"
    fi

    joint_out="${sample_dir}/joint_chains/${sample}_joint_chain"
    if valid_matrix "${joint_out}"; then
      echo "[have] ${sample} joint chain matrix"
    else
      run_cmd "${PYTHON_BIN}" -u "${COUNTER}" \
        "${barcode_tsv}" "${bam}" "${chain_gtf}" \
        -o "${joint_out}" \
        -t "${THREADS}" --fallback-tiers bestmatch \
        --mono-max-3p-diff 1000000000 --umi-index "${umi_cache}"
      if [[ "${DRY_RUN}" != 1 ]]; then
        valid_matrix "${joint_out}" || {
          echo "Incomplete joint chain output for ${sample}" >&2
          exit 1
        }
      fi
    fi
  fi
done < "${MANIFEST}"

echo "===== SPLICE-CHAIN MATRIX PIPELINE COMPLETE: $(date -Is) ====="
