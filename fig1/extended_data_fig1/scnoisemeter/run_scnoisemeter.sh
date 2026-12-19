#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MANIFEST="${SCNOISE_MANIFEST:-${ROOT_DIR}/sample_manifest.tsv}"
RESULTS_DIR="${SCNOISE_OUT:-${ROOT_DIR}/outputs}/scnoisemeter_results"
LOG_DIR="${SCNOISE_OUT:-${ROOT_DIR}/outputs}/logs"
SCNM="${SCNOISE_BIN:-scnoisemeter}"
GTF="${SCNOISE_GTF:?Set SCNOISE_GTF to the original GENCODE v44 GTF}"
REFERENCE="${FLIGHTSEQ_DATA}/references/GRCh38.primary_assembly.genome.fa"
POLYA="${SCNOISE_POLYA:?Set SCNOISE_POLYA to the original PolyASite BED}"
TSS="${FLIGHTSEQ_DATA}/references/cage/hg38_fair+new_CAGE_peaks_phase1and2.bed.gz"
THREADS_PER_SAMPLE="${THREADS_PER_SAMPLE:-12}"
MAX_PARALLEL="${MAX_PARALLEL:-3}"

mkdir -p "${RESULTS_DIR}" "${LOG_DIR}"

run_sample() {
    local sample="$1" bam="$2" platform="$3" library_strand="$4" tso="$5"
    local out_dir="${RESULTS_DIR}/${sample}"
    local log="${LOG_DIR}/${sample}.scnoisemeter.log"

    if [[ -s "${out_dir}/${sample}.read_metrics.tsv" && -s "${out_dir}/${sample}.qc.json" ]]; then
        echo "[skip] ${sample}: completed outputs already exist"
        return 0
    fi

    mkdir -p "${out_dir}"
    echo "[start] ${sample}: $(date -Is)"
    /usr/bin/time -v "${SCNM}" run \
        --bam "${bam}" \
        --sample-name "${sample}" \
        --gtf "${GTF}" \
        --reference "${REFERENCE}" \
        --polya-sites "${POLYA}" \
        --polya-min-support 25 \
        --tss-sites "${TSS}" \
        --platform "${platform}" \
        --library-strand "${library_strand}" \
        --pipeline-stage post_filter \
        --tso "${tso}" \
        --no-polyg-tso \
        --priming-criterion perc_a \
        --threads "${THREADS_PER_SAMPLE}" \
        --seed 42 \
        --no-umi-tracking \
        --offline \
        --output-dir "${out_dir}" >"${log}" 2>&1
    echo "[done] ${sample}: $(date -Is)"
}

declare -a pids=()
declare -a names=()

wait_batch() {
    local failed=0
    local i
    for i in "${!pids[@]}"; do
        if ! wait "${pids[$i]}"; then
            echo "[failed] ${names[$i]} (see ${LOG_DIR}/${names[$i]}.scnoisemeter.log)" >&2
            failed=1
        fi
    done
    pids=()
    names=()
    return "${failed}"
}

while IFS=$'\t' read -r sample group bam bam_stage platform library_strand tso; do
    [[ "${sample}" == "sample" ]] && continue
    case "$bam" in data/*) bam="$FLIGHTSEQ_DATA/${bam#data/}" ;; esac
    run_sample "${sample}" "${bam}" "${platform}" "${library_strand}" "${tso}" &
    pids+=("$!")
    names+=("${sample}")
    if (( ${#pids[@]} >= MAX_PARALLEL )); then
        wait_batch
    fi
done < "${MANIFEST}"

if (( ${#pids[@]} > 0 )); then
    wait_batch
fi

echo "All scNoiseMeter sample runs completed."
