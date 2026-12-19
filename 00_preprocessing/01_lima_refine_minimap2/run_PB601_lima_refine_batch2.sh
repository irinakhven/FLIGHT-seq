#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -Eeuo pipefail

ROOT="${FLIGHTSEQ_DATA}/analysis/Read_Segmentation"
MONITOR_DIR="${FLIGHTSEQ_DATA}/analysis/PB601_lima_refine_batch2_monitor"

FLASHBD_PRIMERS="${FLIGHTSEQ_DATA}/references/primers_FlashBD.fasta"
TENX_PRIMERS="${FLIGHTSEQ_DATA}/references/primers_10x.fasta"

ENV_BIN="${FLIGHTSEQ_CONDA_ROOT}/envs/isoseq-analysis/bin"
LIMA="${ENV_BIN}/lima"
ISOSEQ="${ENV_BIN}/isoseq"
SAMTOOLS="${ENV_BIN}/samtools"

mkdir -p "$MONITOR_DIR"
HISTORY="${MONITOR_DIR}/status_history.tsv"
CURRENT="${MONITOR_DIR}/current_status.tsv"
MASTER_LOG="${MONITOR_DIR}/pipeline.log"
PID_FILE="${MONITOR_DIR}/pipeline.pid"

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

for executable in "$LIMA" "$ISOSEQ" "$SAMTOOLS"; do
    command -v "$executable" >/dev/null || die "missing executable: $executable"
done
for primers in "$FLASHBD_PRIMERS" "$TENX_PRIMERS"; do
    [[ -s "$primers" ]] || die "missing primer FASTA: $primers"
done

# Prevent an accidental duplicate launch of this batch.
exec 9>"${MONITOR_DIR}/pipeline.lock"
flock -n 9 || die "another PB601 batch-2 lima/refine workflow is already running"

printf '%s\n' "$$" > "$PID_FILE"
exec > >(tee -a "$MASTER_LOG") 2>&1

CURRENT_SAMPLE="workflow"
CURRENT_STAGE="startup"

record_status() {
    local sample="$1"
    local stage="$2"
    local state="$3"
    local detail="${4:-}"
    local timestamp
    local temporary

    timestamp="$(date --iso-8601=seconds)"
    temporary="${CURRENT}.tmp.$$"
    printf 'timestamp\tsample\tstage\tstate\tdetail\n%s\t%s\t%s\t%s\t%s\n' \
        "$timestamp" "$sample" "$stage" "$state" "$detail" > "$temporary"
    mv "$temporary" "$CURRENT"

    if [[ ! -e "$HISTORY" ]]; then
        printf 'timestamp\tsample\tstage\tstate\tdetail\n' > "$HISTORY"
    fi
    printf '%s\t%s\t%s\t%s\t%s\n' \
        "$timestamp" "$sample" "$stage" "$state" "$detail" >> "$HISTORY"
}

on_exit() {
    local status=$?
    set +e
    if (( status == 0 )); then
        record_status "workflow" "all" "COMPLETE" "all three samples validated"
        touch "${MONITOR_DIR}/COMPLETED"
        printf '[%s] Workflow completed successfully.\n' "$(date --iso-8601=seconds)"
    else
        record_status "$CURRENT_SAMPLE" "$CURRENT_STAGE" "FAILED" \
            "exit=${status}; inspect ${MASTER_LOG}"
        printf '[%s] Workflow failed during %s/%s (exit %d).\n' \
            "$(date --iso-8601=seconds)" "$CURRENT_SAMPLE" "$CURRENT_STAGE" "$status" >&2
    fi
    rm -f "$PID_FILE"
}
trap on_exit EXIT

run_sample() {
    local directory="$1"
    local sample="$2"
    local primers="$3"
    local primer_pair="$4"
    local protocol="$5"
    local input="segmented-0.bam"
    local lima_bam="${sample}.lima.${primer_pair}.bam"
    local flnc_bam="${sample}.fltnc.bam"
    local sample_log="${MONITOR_DIR}/${sample}.log"

    CURRENT_SAMPLE="$sample"
    CURRENT_STAGE="preflight"
    record_status "$sample" "$CURRENT_STAGE" "RUNNING" \
        "checking inputs; protocol=${protocol}; primers=${primers}"

    [[ -d "$directory" ]] || die "missing sample directory: $directory"
    cd "$directory"
    [[ -s "$input" ]] || die "missing or empty input: ${directory}/${input}"

    if [[ -s "$flnc_bam" && -s "${flnc_bam}.pbi" && \
          -s "${sample}.fltnc.filter_summary.report.json" ]]; then
        "$SAMTOOLS" quickcheck -u "$flnc_bam" || \
            die "existing FLNC BAM is invalid: ${directory}/${flnc_bam}"
        record_status "$sample" "complete" "SKIPPED" \
            "validated FLNC output already exists"
        printf '[%s] %s already has a complete validated FLNC output; skipping.\n' \
            "$(date --iso-8601=seconds)" "$sample"
        return 0
    fi

    if [[ -e "$flnc_bam" || -e "${flnc_bam}.pbi" ]]; then
        die "partial refine output exists for ${sample}; inspect it before restarting"
    fi

    if [[ -s "$lima_bam" && -s "${lima_bam}.pbi" ]]; then
        "$SAMTOOLS" quickcheck -u "$lima_bam" || \
            die "existing lima BAM is invalid: ${directory}/${lima_bam}"
        record_status "$sample" "lima" "SKIPPED" "validated lima output already exists"
    else
        if compgen -G "${sample}.lima*" >/dev/null; then
            die "partial or unexpected lima output exists for ${sample}; inspect it before restarting"
        fi

        CURRENT_STAGE="lima"
        record_status "$sample" "$CURRENT_STAGE" "RUNNING" \
            "input=${directory}/${input}; protocol=${protocol}; primers=${primers}"
        printf '\n[%s] Starting lima for %s (%s primers)\n' \
            "$(date --iso-8601=seconds)" "$sample" "$protocol"
        "$LIMA" \
            --isoseq \
            --peek-guess \
            --log-level INFO \
            "$input" \
            "$primers" \
            "${sample}.lima.bam" 2>&1 | tee -a "$sample_log"

        [[ -s "$lima_bam" ]] || die "lima did not create ${lima_bam}"
        [[ -s "${lima_bam}.pbi" ]] || die "lima did not create ${lima_bam}.pbi"
        "$SAMTOOLS" quickcheck -u "$lima_bam" || \
            die "lima BAM failed quickcheck: ${directory}/${lima_bam}"
        record_status "$sample" "$CURRENT_STAGE" "COMPLETE" "validated ${lima_bam}"
    fi

    CURRENT_STAGE="refine"
    record_status "$sample" "$CURRENT_STAGE" "RUNNING" \
        "input=${directory}/${lima_bam}; primers=${primers}"
    printf '\n[%s] Starting isoseq refine for %s\n' \
        "$(date --iso-8601=seconds)" "$sample"
    "$ISOSEQ" refine \
        "$lima_bam" \
        "$primers" \
        "$flnc_bam" 2>&1 | tee -a "$sample_log"

    [[ -s "$flnc_bam" ]] || die "refine did not create ${flnc_bam}"
    [[ -s "${flnc_bam}.pbi" ]] || die "refine did not create ${flnc_bam}.pbi"
    [[ -s "${sample}.fltnc.filter_summary.report.json" ]] || \
        die "refine summary report is missing for ${sample}"
    "$SAMTOOLS" quickcheck -u "$flnc_bam" || \
        die "FLNC BAM failed quickcheck: ${directory}/${flnc_bam}"
    record_status "$sample" "$CURRENT_STAGE" "COMPLETE" "validated ${flnc_bam}"
    printf '[%s] Completed and validated %s.\n' \
        "$(date --iso-8601=seconds)" "$sample"
}

rm -f "${MONITOR_DIR}/COMPLETED"
record_status "workflow" "startup" "RUNNING" \
    "lima=$($LIMA --version | head -n 1); isoseq=$($ISOSEQ --version | head -n 1)"

printf '[%s] PB601 batch-2 lima/refine workflow started.\n' "$(date --iso-8601=seconds)"
printf 'Master log: %s\nStatus: %s\n' "$MASTER_LOG" "$CURRENT"

run_sample \
    "${ROOT}/PB601_8_Sreads_bcM0003--bcM0003_Lib1472" \
    "Lib1472" \
    "$FLASHBD_PRIMERS" \
    "FlashBD_5p--FlashBD_3p" \
    "FlashBD"

run_sample \
    "${ROOT}/PB601_9_Sreads_bcM0004--bcM0004_BD180c_ribo" \
    "BD180c_ribo" \
    "$TENX_PRIMERS" \
    "10x_5p--10x_3p" \
    "10x"

run_sample \
    "${ROOT}/PB601_4_r1010_sreads_bcM0004--bcM0004_BD208a" \
    "BD208a" \
    "$TENX_PRIMERS" \
    "10x_5p--10x_3p" \
    "10x"
