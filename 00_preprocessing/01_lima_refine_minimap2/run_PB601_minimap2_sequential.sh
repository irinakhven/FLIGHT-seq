#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -Eeuo pipefail

SOURCE_ROOT="${FLIGHTSEQ_DATA}/analysis/Read_Segmentation"
ALIGN_ROOT="${FLIGHTSEQ_DATA}/retinal_organoid_minimap2"
REFERENCE="${FLIGHTSEQ_DATA}/references/GRCh38.mmi"
JUNCTIONS="${ALIGN_ROOT}/junctions/retinal_allweeks.shared_junctions.GRCh38_ucsc.bed12"
OUTDIR="${ALIGN_ROOT}/aligned"
LOGDIR="${ALIGN_ROOT}/logs/PB601"
MONITOR_DIR="${ALIGN_ROOT}/PB601_minimap2_monitor"

ENV_BIN="${FLIGHTSEQ_CONDA_ROOT}/envs/isoseq-analysis/bin"
MINIMAP2="${ENV_BIN}/minimap2"
SAMTOOLS="${ENV_BIN}/samtools"

# Matches the conservative settings used successfully in the earlier paired
# workflows. This runner processes only one sample at a time.
FASTQ_THREADS=2
MM_THREADS=24
SORT_THREADS=4
SORT_MEM="2G"

mkdir -p "$OUTDIR" "$LOGDIR" "$MONITOR_DIR"
HISTORY="${MONITOR_DIR}/status_history.tsv"
CURRENT="${MONITOR_DIR}/current_status.tsv"
MASTER_LOG="${MONITOR_DIR}/pipeline.log"
PID_FILE="${MONITOR_DIR}/pipeline.pid"

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

for executable in "$MINIMAP2" "$SAMTOOLS"; do
    command -v "$executable" >/dev/null || die "missing executable: $executable"
done
[[ -s "$REFERENCE" ]] || die "missing minimap2 index: $REFERENCE"
[[ -s "$JUNCTIONS" ]] || die "missing short-read junction BED: $JUNCTIONS"

# Prevent duplicate PB601 alignment workflows.
exec 9>"${MONITOR_DIR}/pipeline.lock"
flock -n 9 || die "another PB601 minimap2 workflow is already running"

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
        record_status "workflow" "all" "COMPLETE" "all three alignments validated and indexed"
        touch "${MONITOR_DIR}/COMPLETED"
        printf '[%s] All PB601 alignments completed successfully.\n' \
            "$(date --iso-8601=seconds)"
    else
        record_status "$CURRENT_SAMPLE" "$CURRENT_STAGE" "FAILED" \
            "exit=${status}; inspect ${MASTER_LOG}"
        printf '[%s] Alignment workflow failed during %s/%s (exit %d).\n' \
            "$(date --iso-8601=seconds)" "$CURRENT_SAMPLE" "$CURRENT_STAGE" "$status" >&2
    fi
    rm -f "$PID_FILE"
}
trap on_exit EXIT

run_sample() {
    local sample="$1"
    local input="$2"
    local output="${OUTDIR}/${sample}.fltnc.minimap2_allweeks_junc.aligned.bam"
    local index="${output}.bai"
    local partial="${output}.partial"
    local sort_prefix="${OUTDIR}/.${sample}.sorttmp"
    local sample_log="${LOGDIR}/${sample}.minimap2_allweeks_junc.log"

    CURRENT_SAMPLE="$sample"
    CURRENT_STAGE="preflight"
    record_status "$sample" "$CURRENT_STAGE" "RUNNING" "checking input and existing outputs"

    [[ -s "$input" ]] || die "missing or empty FLNC input: $input"
    "$SAMTOOLS" quickcheck -u "$input" || die "FLNC input failed quickcheck: $input"

    if [[ -s "$output" ]]; then
        "$SAMTOOLS" quickcheck -q "$output" || die "existing alignment BAM is invalid: $output"
        if [[ ! -s "$index" ]]; then
            CURRENT_STAGE="index"
            record_status "$sample" "$CURRENT_STAGE" "RUNNING" "valid BAM exists; creating missing index"
            "$SAMTOOLS" index -@ "$SORT_THREADS" "$output"
        fi
        "$SAMTOOLS" idxstats "$output" >/dev/null || die "alignment index validation failed: $index"
        record_status "$sample" "complete" "SKIPPED" "validated alignment and index already exist"
        printf '[%s] %s already has a valid alignment and index; skipping.\n' \
            "$(date --iso-8601=seconds)" "$sample"
        return 0
    fi

    [[ ! -e "$index" ]] || die "orphan BAM index exists: $index"
    [[ ! -e "$partial" ]] || die "partial BAM exists; inspect before restarting: $partial"
    if compgen -G "${sort_prefix}*" >/dev/null; then
        die "sort temporary files exist for ${sample}; inspect before restarting"
    fi

    CURRENT_STAGE="align"
    record_status "$sample" "$CURRENT_STAGE" "RUNNING" \
        "input=${input}; threads=fastq:${FASTQ_THREADS},minimap2:${MM_THREADS},sort:${SORT_THREADS}"
    printf '\n[%s] Starting minimap2 alignment for %s\n' \
        "$(date --iso-8601=seconds)" "$sample"

    (
        set -Eeuo pipefail
        "$SAMTOOLS" fastq -@ "$FASTQ_THREADS" -n "$input" \
          | "$MINIMAP2" \
                -t "$MM_THREADS" \
                -2 \
                -ax splice:hq \
                -uf \
                --secondary=no \
                --MD \
                --junc-bed "$JUNCTIONS" \
                -R "@RG\tID:${sample}.minimap2_allweeks\tSM:${sample}\tPL:PACBIO" \
                "$REFERENCE" - \
          | "$SAMTOOLS" sort \
                -@ "$SORT_THREADS" \
                -m "$SORT_MEM" \
                -T "$sort_prefix" \
                -o "$partial" -
    ) 2>&1 | tee -a "$sample_log"

    # The move occurs only after the full pipe succeeds and the partial BAM
    # passes structural validation, preventing truncated BAMs from becoming
    # final outputs.
    "$SAMTOOLS" quickcheck -v "$partial"
    mv "$partial" "$output"
    record_status "$sample" "$CURRENT_STAGE" "COMPLETE" "validated ${output}"

    CURRENT_STAGE="index"
    record_status "$sample" "$CURRENT_STAGE" "RUNNING" "creating ${index}"
    "$SAMTOOLS" index -@ "$SORT_THREADS" "$output"
    "$SAMTOOLS" quickcheck -v "$output"
    "$SAMTOOLS" idxstats "$output" >/dev/null
    record_status "$sample" "$CURRENT_STAGE" "COMPLETE" "validated ${index}"
    printf '[%s] Completed and validated alignment for %s.\n' \
        "$(date --iso-8601=seconds)" "$sample"
}

rm -f "${MONITOR_DIR}/COMPLETED"
record_status "workflow" "startup" "RUNNING" \
    "minimap2=$($MINIMAP2 --version); samtools=$($SAMTOOLS --version | head -n 1); mode=sequential"

printf '[%s] Sequential PB601 minimap2 workflow started.\n' "$(date --iso-8601=seconds)"
printf 'Reference: %s\nJunction guide: %s\n' "$REFERENCE" "$JUNCTIONS"
printf 'Output directory: %s\nMaster log: %s\n' "$OUTDIR" "$MASTER_LOG"

run_sample \
    "BD209c" \
    "${SOURCE_ROOT}/PB601_5_r1011_sreads_bcM0001--bcM0001_BD209c/BD209c.fltnc.bam"

run_sample \
    "Lib1450" \
    "${SOURCE_ROOT}/PB601_6_Sreads_bcM0001--bcM0001_Lib1450/Lib1450.fltnc.bam"

run_sample \
    "Lib1471" \
    "${SOURCE_ROOT}/PB601_7_Sreads_bcM0002--bcM0002_Lib1471/Lib1471.fltnc.bam"

