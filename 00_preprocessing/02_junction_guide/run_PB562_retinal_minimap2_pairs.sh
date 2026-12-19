#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -Eeuo pipefail

# Align four PB562 retinal-organoid FLNC BAMs using the shared all-weeks
# short-read junction guide. Two samples run concurrently in each batch.

ROOT="${ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2}"
REFERENCE="${REFERENCE:-${FLIGHTSEQ_DATA}/references/GRCh38.mmi}"
JUNCTIONS="${JUNCTIONS:-${ROOT}/junctions/retinal_allweeks.shared_junctions.GRCh38_ucsc.bed12}"
OUTDIR="${OUTDIR:-${ROOT}/aligned}"
LOGDIR="${LOGDIR:-${ROOT}/logs/PB562}"

MM_THREADS="${MM_THREADS:-24}"
FASTQ_THREADS="${FASTQ_THREADS:-2}"
SORT_THREADS="${SORT_THREADS:-4}"
SORT_MEM="${SORT_MEM:-2G}"

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

for tool in minimap2 samtools flock; do
    command -v "$tool" >/dev/null || die "$tool is not available on PATH"
done

[[ -s "$REFERENCE" ]] || die "missing minimap2 index: $REFERENCE"
[[ -s "$JUNCTIONS" ]] || die "missing retinal junction BED: $JUNCTIONS"

mkdir -p "$OUTDIR" "$LOGDIR"

# Prevent accidental duplicate launches of this four-sample workflow.
exec 9>"${ROOT}/PB562_minimap2.workflow.lock"
flock -n 9 || die "another PB562 workflow holds ${ROOT}/PB562_minimap2.workflow.lock"
printf 'pid=%s started=%s\n' "$$" "$(date --iso-8601=seconds)" >&9

WORKFLOW_LOG="${LOGDIR}/workflow.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$WORKFLOW_LOG") 2>&1

run_sample() (
    set -Eeuo pipefail

    local sample=$1
    local input=$2
    local output="${OUTDIR}/${sample}.fltnc.minimap2_allweeks_junc.aligned.bam"
    local partial="${output}.partial"
    local index="${output}.bai"
    local sort_prefix="${OUTDIR}/.${sample}.sorttmp.${BASHPID}"
    local log="${LOGDIR}/${sample}.minimap2_allweeks_junc.log"

    exec > >(tee -a "$log") 2>&1

    printf '\n===== %s =====\n' "$sample"
    printf 'Started: %s\n' "$(date --iso-8601=seconds)"
    printf 'Input: %s\nOutput: %s\n' "$input" "$output"

    [[ -s "$input" ]] || die "missing input BAM: $input"
    samtools view -H "$input" >/dev/null || die "cannot read input BAM: $input"

    if [[ -s "$output" ]]; then
        samtools quickcheck -q "$output" || die "existing output is invalid: $output"
        if [[ ! -s "$index" ]]; then
            printf 'Validated BAM exists without an index; indexing it now.\n'
            samtools index -@ "$SORT_THREADS" "$output"
        fi
        printf 'SKIP: completed output already exists: %s\n' "$output"
        return 0
    fi

    [[ ! -e "$index" ]] || die "orphan BAM index exists: $index"
    [[ ! -e "$partial" ]] || die "partial BAM already exists; inspect before rerunning: $partial"

    trap 'status=$?; if (( status != 0 )); then printf "FAILED: %s (exit %d); partial BAM is retained if present: %s\n" "$sample" "$status" "$partial" >&2; fi' EXIT

    samtools fastq -@ "$FASTQ_THREADS" -n "$input" \
      | minimap2 \
          -t "$MM_THREADS" \
          -2 \
          -ax splice:hq \
          -uf \
          --secondary=no \
          --MD \
          --junc-bed "$JUNCTIONS" \
          -R "@RG\tID:${sample}.minimap2_allweeks\tSM:${sample}\tPL:PACBIO" \
          "$REFERENCE" - \
      | samtools sort \
          -@ "$SORT_THREADS" \
          -m "$SORT_MEM" \
          -T "$sort_prefix" \
          -o "$partial" -

    samtools quickcheck -v "$partial"
    mv "$partial" "$output"
    samtools index -@ "$SORT_THREADS" "$output"
    samtools quickcheck -v "$output"

    trap - EXIT
    printf 'Finished: %s\n' "$(date --iso-8601=seconds)"
    printf 'BAM: %s\nBAI: %s\nLog: %s\n' "$output" "$index" "$log"
)

run_pair() {
    local label=$1
    local sample_a=$2
    local input_a=$3
    local sample_b=$4
    local input_b=$5

    printf '\n######## Starting %s ########\n' "$label"
    run_sample "$sample_a" "$input_a" &
    local pid_a=$!
    run_sample "$sample_b" "$input_b" &
    local pid_b=$!

    local status_a=0
    local status_b=0
    wait "$pid_a" || status_a=$?
    wait "$pid_b" || status_b=$?

    if (( status_a != 0 || status_b != 0 )); then
        die "$label failed (${sample_a}=${status_a}, ${sample_b}=${status_b}); the next batch was not started"
    fi
    printf '######## Completed %s ########\n' "$label"
}

printf 'Workflow started: %s\n' "$(date --iso-8601=seconds)"
printf 'minimap2: %s\n' "$(minimap2 --version)"
printf 'samtools: %s\n' "$(samtools --version | head -n 1)"
printf 'Reference: %s\nJunctions: %s\n' "$REFERENCE" "$JUNCTIONS"
printf 'Threads per sample: fastq=%s minimap2=%s sort=%s; sort memory=%s/thread\n' \
    "$FASTQ_THREADS" "$MM_THREADS" "$SORT_THREADS" "$SORT_MEM"
printf 'Workflow log: %s\n' "$WORKFLOW_LOG"

run_pair "batch 1/2: BD117c + BD132" \
    "BD117c" "${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB562_1_Sreads_bcM0001--bcM0001/BD117c.fltnc.bam" \
    "BD132"  "${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB562_2_Sreads_bcM0002--bcM0002/BD132.fltnc.bam"

run_pair "batch 2/2: BD154 + BD180c" \
    "BD154"  "${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB562_3_r0958_sreads_bcM0003--bcM0003/BD154.fltnc.bam" \
    "BD180c" "${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB562_4_r0959_sreads_bcM0004--bcM0004/BD180c.fltnc.bam"

printf '\nAll four PB562 alignments completed successfully: %s\n' "$(date --iso-8601=seconds)"
