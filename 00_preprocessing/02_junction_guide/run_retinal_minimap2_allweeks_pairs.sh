#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -Eeuo pipefail

# Junction-guided minimap2 alignment of six retinal-organoid FLNC BAMs.
# Two samples run concurrently; the next pair begins only after both finish.

ROOT="${ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2}"
REFERENCE_MMI="${REFERENCE_MMI:-${FLIGHTSEQ_DATA}/references/GRCh38.mmi}"
JUNCTION_BED="${JUNCTION_BED:-${ROOT}/junctions/retinal_allweeks.shared_junctions.GRCh38_ucsc.bed12}"
OUTPUT_DIR="${OUTPUT_DIR:-${ROOT}/aligned}"
LOG_DIR="${LOG_DIR:-${ROOT}/logs}"

# Two simultaneous jobs use about 60 worker threads on this 64-CPU VM.
MM_THREADS="${MM_THREADS:-24}"
FASTQ_THREADS="${FASTQ_THREADS:-2}"
SORT_THREADS="${SORT_THREADS:-4}"
SORT_MEM="${SORT_MEM:-2G}"

die() {
  printf 'ERROR: %s\n' "$*" >&2
  exit 1
}

for command_name in minimap2 samtools flock; do
  command -v "$command_name" >/dev/null || die "$command_name is not on PATH"
done
[[ -s "$REFERENCE_MMI" ]] || die "missing minimap2 index: $REFERENCE_MMI"
[[ -s "$JUNCTION_BED" ]] || die "missing shared junction BED12: $JUNCTION_BED"

mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

# Prevent two copies of the overnight workflow from writing the same outputs.
exec 9>"${ROOT}/workflow.lock"
flock -n 9 || die "another workflow holds ${ROOT}/workflow.lock"
printf 'pid=%s started=%s\n' "$$" "$(date --iso-8601=seconds)" >&9

WORKFLOW_LOG="${LOG_DIR}/workflow.$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$WORKFLOW_LOG") 2>&1

run_sample() (
  set -Eeuo pipefail
  local sample_id=$1
  local sample_sm=$2
  local input_bam=$3
  local output_bam="${OUTPUT_DIR}/${sample_id}.fltnc.minimap2_allweeks_junc.aligned.bam"
  local output_bai="${output_bam}.bai"
  local partial_bam="${output_bam}.partial.${BASHPID}"
  local sort_prefix="${OUTPUT_DIR}/.${sample_id}.sorttmp.${BASHPID}"
  local sample_log="${LOG_DIR}/${sample_id}.minimap2_allweeks_junc.log"

  exec > >(tee -a "$sample_log") 2>&1
  printf '\n===== %s =====\n' "$sample_id"
  printf 'Started: %s\n' "$(date --iso-8601=seconds)"

  [[ -s "$input_bam" ]] || die "missing input BAM: $input_bam"
  samtools view -H "$input_bam" >/dev/null || die "cannot read input BAM: $input_bam"

  if [[ -s "$output_bam" ]]; then
    samtools quickcheck -q "$output_bam" || \
      die "existing output fails samtools quickcheck: $output_bam"
    if [[ ! -s "$output_bai" ]]; then
      printf 'Validated BAM exists but index is absent; creating index.\n'
      samtools index -@ "$SORT_THREADS" "$output_bam"
    fi
    printf 'SKIP: completed output already exists: %s\n' "$output_bam"
    return 0
  fi
  [[ ! -e "$output_bai" ]] || die "orphan BAM index exists: $output_bai"

  printf 'Input: %s\n' "$input_bam"
  printf 'Reference: %s\n' "$REFERENCE_MMI"
  printf 'Junction guide: %s\n' "$JUNCTION_BED"
  printf 'Output: %s\n' "$output_bam"
  printf 'Threads: fastq=%s minimap2=%s sort=%s; sort memory=%s/thread\n' \
    "$FASTQ_THREADS" "$MM_THREADS" "$SORT_THREADS" "$SORT_MEM"

  # Keep the same splice:hq/-uf/--secondary=no settings used for the HEK
  # comparison. Read names are preserved (-n), so downstream barcode/UMI TSV
  # lookup remains compatible.
  samtools fastq -@ "$FASTQ_THREADS" -n "$input_bam" \
    | minimap2 \
        -t "$MM_THREADS" \
        -2 \
        -ax splice:hq \
        -uf \
        --secondary=no \
        --MD \
        --junc-bed "$JUNCTION_BED" \
        -R "@RG\tID:${sample_id}.minimap2_allweeks\tSM:${sample_sm}\tPL:PACBIO" \
        "$REFERENCE_MMI" - \
    | samtools sort \
        -@ "$SORT_THREADS" \
        -m "$SORT_MEM" \
        -T "$sort_prefix" \
        -o "$partial_bam" -

  samtools quickcheck -v "$partial_bam"
  mv "$partial_bam" "$output_bam"
  samtools index -@ "$SORT_THREADS" "$output_bam"
  samtools quickcheck -v "$output_bam"

  printf 'Finished: %s\n' "$(date --iso-8601=seconds)"
  printf 'BAM: %s\nBAI: %s\nLog: %s\n' "$output_bam" "$output_bai" "$sample_log"
)

run_pair() {
  local label=$1
  shift
  printf '\n######## Starting %s ########\n' "$label"
  run_sample "$1" "$2" "$3" &
  local pid_a=$!
  run_sample "$4" "$5" "$6" &
  local pid_b=$!

  local status_a=0
  local status_b=0
  wait "$pid_a" || status_a=$?
  wait "$pid_b" || status_b=$?
  if (( status_a != 0 || status_b != 0 )); then
    die "$label failed (job A=$status_a, job B=$status_b); later pairs were not started"
  fi
  printf '######## Completed %s ########\n' "$label"
}

printf 'Workflow started: %s\n' "$(date --iso-8601=seconds)"
printf 'minimap2: %s\n' "$(minimap2 --version)"
printf 'samtools: %s\n' "$(samtools --version | head -n 1)"
printf 'Workflow log: %s\n' "$WORKFLOW_LOG"

run_pair "pair 1/3: BD174a + BD176c" \
  "BD174a" "BD174a" "${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB556_4_sreads_bcM0002--bcM0002/BD174a.fltnc.bam" \
  "BD176c" "BD176c" "${FLIGHTSEQ_DATA}/PB556_1_r0938/analysis/Read_Segmentation/PB556_read_segmentation_-_BD176c/BD176c.fltnc.bam"

# The source file is named BC178b, while the established biological sample
# label in the previous analyses/figures is BD178b. Output and SM use BD178b.
run_pair "pair 2/3: BD178b + BD166b" \
  "BD178b" "BD178b" "${FLIGHTSEQ_DATA}/PB556_2_r0939/analysis/Read_Segmentation/PB556_read_segmentation_-_BC178b/BC178b.fltnc.bam" \
  "BD166b" "BD166b" "${FLIGHTSEQ_DATA}/PB556_3_r0940/analysis/Read_Segmentation/PB556_read_segmentation_-_BD166b/BD166b.fltnc.bam"

run_pair "pair 3/3: BD70 + BD67" \
  "BD70" "BD70" "${FLIGHTSEQ_DATA}/analysis_BD70/BD70.fltnc.bam" \
  "BD67" "BD67" "${FLIGHTSEQ_DATA}/PB457_hifi_reads_BD67/BD67_2x_RT.fltnc.bam"

printf '\nAll six alignments completed successfully: %s\n' "$(date --iso-8601=seconds)"
