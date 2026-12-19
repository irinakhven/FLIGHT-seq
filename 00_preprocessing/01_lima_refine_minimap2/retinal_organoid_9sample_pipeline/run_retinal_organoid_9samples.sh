#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# Full six-stage post-processing for the nine PB601 retinal-organoid samples.
#
# FLIGHT-seq: BD201c BD206a BD207a BD208a BD209c BD180c_ribodepleted
# 10x:        Lib1450 Lib1471 Lib1472
#
# Stages per sample:
#   1. barcode/UMI identification (BD Rhapsody or 16 nt 10x)
#   2. soft-clip trimming, exact-UMI deduplication, founder recovery
#   3. GENCODE v49 gene matrix
#   4. GENCODE v49 strict splice-chain then best-match isoform matrix
#   5. FlightCollapse 0.6.3
#   6. joint GENCODE v49 + FlightCollapse matrix
#
# Usage:
#   bash run_retinal_organoid_9samples.sh check
#   bash run_retinal_organoid_9samples.sh run
#   bash run_retinal_organoid_9samples.sh status
#   bash run_retinal_organoid_9samples.sh health
#   bash run_retinal_organoid_9samples.sh monitor
#   bash run_retinal_organoid_9samples.sh recover
#   bash run_retinal_organoid_9samples.sh run BD201c Lib1450
set -Eeuo pipefail

THIS_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
BASE_RUNNER="${FLIGHTSEQ_ROOT}/00_preprocessing/01_lima_refine_minimap2/retinal_organoid_9sample_pipeline/run_late_organoid_pipeline.sh"
REQUESTED_OUT_ROOT=${OUT_ROOT:-}

# Reuse the validated preprocessing, matrix, FlightCollapse, checkpoint, and
# concurrency functions.  The original command dispatcher is intentionally
# excluded; sample/input/barcode handling is overridden below.
# shellcheck disable=SC1090
source <(sed '/^usage()/,$d' "$BASE_RUNNER")

SAMPLES_ALL=(BD201c BD206a BD207a BD208a BD209c BD180c_ribodepleted Lib1450 Lib1471 Lib1472)
ALIGNED_ROOT="${ALIGNED_ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/aligned}"
if [ -n "$REQUESTED_OUT_ROOT" ]; then
  OUT_ROOT=$REQUESTED_OUT_ROOT
else
  OUT_ROOT=${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_PB601_9samples_20261121
fi

TENX_AUTO_PY="${TENX_AUTO_PY:-$THIS_DIR/extract_10x_auto_terminal_barcode_umi.py}"
TENX_BASE_PY="${TENX_BASE_PY:-${FLIGHTSEQ_ROOT}/00_preprocessing/01_lima_refine_minimap2/retinal_organoid_9sample_pipeline/extract_10x_terminal_barcode_umi.py}"
TENX_CHEMISTRY_WHITELIST="${TENX_CHEMISTRY_WHITELIST:-${FLIGHTSEQ_DATA}/software/cellranger-9.0.1/lib/python/cellranger/barcodes/3M-3pgex-may-2023_TRU.txt.gz}"

SAMPLE_JOBS="${SAMPLE_JOBS:-2}"
TENX_THREADS="${TENX_THREADS:-4}"
HEARTBEAT_SECONDS="${HEARTBEAT_SECONDS:-60}"
STALE_SECONDS="${STALE_SECONDS:-300}"
MONITOR_SECONDS="${MONITOR_SECONDS:-60}"
PIPELINE_HEARTBEAT_PID=""

say()  { printf '[PB601-organoid %s] %s\n' "$(date +%H:%M:%S)" "$*"; }
warn() { printf '[PB601-organoid] WARNING: %s\n' "$*" >&2; }
die()  { printf '[PB601-organoid] ERROR: %s\n' "$*" >&2; exit 1; }

is_tenx() {
  case "$1" in Lib1450|Lib1471|Lib1472) return 0 ;; *) return 1 ;; esac
}

input_bam() {
  local sample=$1 stem=$1
  [ "$sample" != BD180c_ribodepleted ] || stem=BD180c_ribo
  printf '%s/%s.fltnc.minimap2_allweeks_junc.aligned.bam\n' "$ALIGNED_ROOT" "$stem"
}

tenx_raw_bam() {
  case "$1" in
    Lib1450) printf '%s\n' ${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB601_6_Sreads_bcM0001--bcM0001_Lib1450/Lib1450.fltnc.bam ;;
    Lib1471) printf '%s\n' ${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB601_7_Sreads_bcM0002--bcM0002_Lib1471/Lib1471.fltnc.bam ;;
    Lib1472) printf '%s\n' ${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB601_8_Sreads_bcM0003--bcM0003_Lib1472/Lib1472.fltnc.bam ;;
    *) die "$1 is not a configured 10x sample" ;;
  esac
}

barcode_bam() {
  if is_tenx "$1"; then tenx_raw_bam "$1"; else input_bam "$1"; fi
}

preflight() {
  local rc=0 sample bam source order got mpl_tmp available_kb
  local -a required=(
    "$BASE_RUNNER" "$BD_BARCODE_PY" "$CLS_SETS" "$TENX_AUTO_PY" "$TENX_BASE_PY"
    "$TENX_CHEMISTRY_WHITELIST" "$TRIM_PY" "$DEDUP_PY" "$DEDUP_BASE"
    "$GENE_PY" "$GENCODE_PY" "$JOINT_PY" "$MERGER_PY"
    "$GENCODE_V49" "$FC_GTF" "$GENOME" "$GENOME.fai"
    "$POLYA_BED" "$CAGE_BED" "$ORG_LIBS"
  )
  for path in "${required[@]}"; do require_file "$path" || rc=1; done
  for tool in "$BARCODE_PYTHON" "$MATRIX_PYTHON" "$FC" "$SAMTOOLS"; do
    command -v "$tool" >/dev/null || { warn "executable not found: $tool"; rc=1; }
  done

  got=$("$FC" --version 2>/dev/null | awk 'NR==1 {print $2}')
  [ "$got" = 0.6.3 ] \
    || { warn "FlightCollapse reports '${got:-unknown}', expected 0.6.3"; rc=1; }
  mpl_tmp="${TMPDIR:-/tmp}/pb601_organoid_mplconfig"
  mkdir -p "$mpl_tmp"
  MPLCONFIGDIR="$mpl_tmp" "$BARCODE_PYTHON" -c 'import matplotlib, numpy, pysam' \
    || { warn "barcode/preprocessing Python dependencies are incomplete"; rc=1; }
  "$MATRIX_PYTHON" -c 'import intervaltree, numpy, pandas, pysam, scipy' \
    || { warn "matrix Python dependencies are incomplete"; rc=1; }

  while IFS=$'\t' read -r unit sj; do
    [ "$unit" = library_unit ] && continue
    [ -z "${sj:-}" ] || require_file "$sj" || rc=1
  done < "$ORG_LIBS"

  for sample in "${SELECTED[@]}"; do
    bam=$(input_bam "$sample")
    source=$(barcode_bam "$sample")
    require_file "$bam" || { rc=1; continue; }
    require_file "$bam.bai" || rc=1
    require_file "$source" || rc=1
    "$SAMTOOLS" quickcheck -v "$bam" \
      || { warn "$sample: aligned BAM quickcheck failed"; rc=1; }
    if is_tenx "$sample"; then
      "$SAMTOOLS" quickcheck -u -v "$source" \
        || { warn "$sample: raw FLNC barcode-source BAM quickcheck failed"; rc=1; }
    fi
    order=$("$SAMTOOLS" view -H "$bam" | awk -F '\t' '$1=="@HD" {for(i=1;i<=NF;i++) if($i~/^SO:/) print substr($i,4)}')
    [ "$order" = coordinate ] \
      || { warn "$sample: expected coordinate sort, got '${order:-unknown}'"; rc=1; }
  done

  is_uint "$SAMPLE_JOBS" || { warn "SAMPLE_JOBS must be positive"; rc=1; }
  for value in "$BARCODE_THREADS" "$TENX_THREADS" "$TRIM_THREADS" \
               "$DEDUP_THREADS" "$DEDUP_IO_THREADS" "$MATRIX_THREADS" "$FC_WORKERS"; do
    is_uint "$value" || { warn "all thread/worker values must be positive"; rc=1; }
  done
  [ "$OUT_ROOT" != / ] && [[ "$OUT_ROOT" = /* ]] \
    || { warn "OUT_ROOT must be an absolute path other than /"; rc=1; }

  if [ "$DRY_RUN" != 1 ]; then
    available_kb=$(df -Pk "$(dirname "$OUT_ROOT")" | awk 'NR==2 {print $4}')
    [ "${available_kb:-0}" -ge 800000000 ] \
      || { warn "less than 800 GB is available beneath $OUT_ROOT"; rc=1; }
  fi

  [ "$rc" -eq 0 ] || return 1
  say "preflight OK for ${#SELECTED[@]} sample(s): 6 FLIGHT-seq, 3 10x"
  say "two sample pipelines will run concurrently (SAMPLE_JOBS=$SAMPLE_JOBS)"
  say "10x chemistry: 16 nt barcode + 12 nt UMI; automatic full-read knee calling"
  say "reference matrices: $GENCODE_V49"
  say "FlightCollapse: $FC (0.6.3; established organoid configuration)"
  say "output root: $OUT_ROOT"
}

stage_barcode() {
  local sample=$1 bam out dir log tmp knee_tmp stats_tmp
  bam=$(barcode_bam "$sample")
  out=$(barcode_tsv "$sample")
  dir=$(dirname "$out")
  log=$(log_dir "$sample")/01_barcode_umi.log
  if [ -f "$(done_flag "$sample" 01_barcode)" ] && validate_barcode "$out"; then
    if ! is_tenx "$sample" || validate_10x_barcode "$out"; then
      say "$sample: [have] barcode/UMI table"
      return
    fi
  fi
  mkdir -p "$dir" "$(log_dir "$sample")" "$(state_dir "$sample")" "$OUT_ROOT/.mplconfig"
  tmp="$out.partial.$BASHPID"
  rm -f -- "$tmp"

  if is_tenx "$sample"; then
    stats_tmp="$dir/${sample}_barcode_stats.json.partial.$BASHPID"
    rm -f -- "$stats_tmp"
    say "$sample: 1/6 10x terminal barcode/UMI identification and cell calling"
    if ! MPLCONFIGDIR="$OUT_ROOT/.mplconfig" run_logged "$log" \
        "$BARCODE_PYTHON" -u "$TENX_AUTO_PY" "$bam" "$TENX_CHEMISTRY_WHITELIST" \
        -o "$tmp" --stats "$stats_tmp" \
        --counts-cache "$dir/${sample}_exact_barcode_counts.tsv.gz" \
        --called-cells-out "$dir/${sample}_called_cells.txt" \
        --knee-data "$dir/${sample}_knee_data.tsv.gz" \
        --knee-plot "$dir/${sample}_knee.png" \
        --threads "$TENX_THREADS" --max-errors 1 \
        --source-name "$(basename "$bam")"; then
      rm -f -- "$tmp" "$stats_tmp"
      die "$sample: 10x barcode/UMI stage failed; see $log"
    fi
    if [ "$DRY_RUN" = 1 ]; then return; fi
    validate_10x_barcode "$tmp" || die "$sample: invalid 10x barcode output: $tmp"
    require_file "$stats_tmp" || die "$sample: missing 10x barcode statistics"
    require_file "$dir/${sample}_called_cells.txt" || die "$sample: missing called-cell list"
    mv -- "$tmp" "$out"
    mv -- "$stats_tmp" "$dir/${sample}_barcode_stats.json"
  else
    knee_tmp="$dir/.${sample}.partial.$BASHPID"
    rm -f -- "${knee_tmp}_knee.png" "${knee_tmp}_knee_data.tsv"
    say "$sample: 1/6 BD Rhapsody barcode/UMI identification (${BARCODE_THREADS} workers)"
    if ! MPLCONFIGDIR="$OUT_ROOT/.mplconfig" run_logged "$log" \
        "$BARCODE_PYTHON" -u "$BD_BARCODE_PY" "$bam" "$CLS_SETS" \
        -o "$tmp" -t "$BARCODE_THREADS" --knee-prefix "$knee_tmp" \
        --source-name "$(basename "$bam")"; then
      rm -f -- "$tmp"
      die "$sample: BD barcode/UMI stage failed; see $log"
    fi
    if [ "$DRY_RUN" = 1 ]; then return; fi
    validate_barcode "$tmp" || die "$sample: invalid BD barcode output: $tmp"
    mv -- "$tmp" "$out"
    [ ! -f "${knee_tmp}_knee.png" ] \
      || mv -- "${knee_tmp}_knee.png" "$dir/${sample}_knee.png"
    [ ! -f "${knee_tmp}_knee_data.tsv" ] \
      || mv -- "${knee_tmp}_knee_data.tsv" "$dir/${sample}_knee_data.tsv"
  fi
  touch "$(done_flag "$sample" 01_barcode)"
}

pipeline_lock_held() {
  [ -e "$OUT_ROOT/pipeline.lock" ] || return 1
  ! flock -n "$OUT_ROOT/pipeline.lock" true
}

heartbeat_age() {
  local now modified
  [ -s "$OUT_ROOT/pipeline.heartbeat" ] || { printf '%s\n' 999999999; return; }
  now=$(date +%s)
  modified=$(stat -c %Y "$OUT_ROOT/pipeline.heartbeat")
  printf '%s\n' "$((now - modified))"
}

heartbeat_loop() {
  while :; do
    printf '%s\tpid=%s\n' "$(date -Is)" "$BASHPID" > "$OUT_ROOT/pipeline.heartbeat"
    sleep "$HEARTBEAT_SECONDS"
  done
}

cleanup_heartbeat() {
  if [ -n "${PIPELINE_HEARTBEAT_PID:-}" ]; then
    kill "$PIPELINE_HEARTBEAT_PID" 2>/dev/null || true
    wait "$PIPELINE_HEARTBEAT_PID" 2>/dev/null || true
  fi
}

repair_trim_checkpoint() {
  local sample=$1 trim log partial
  local -a partials=()
  trim=$(trimmed_bam "$sample")
  log=$(log_dir "$sample")/02a_trim_softclips.log

  if [ -f "$(done_flag "$sample" 02_trim)" ] && validate_bam "$trim"; then
    return
  fi

  if [ -s "$trim" ]; then
    if "$SAMTOOLS" quickcheck -v "$trim" \
       && grep -q '^total_records' "$log" 2>/dev/null; then
      if [ ! -s "$trim.bai" ] && [ ! -s "${trim%.bam}.bai" ]; then
        say "$sample: recovering completed trimmed BAM by building its missing index"
        "$SAMTOOLS" index -@ "$DEDUP_THREADS" "$trim"
      fi
      validate_bam "$trim" || die "$sample: recovered trim BAM/index validation failed"
      touch "$(done_flag "$sample" 02_trim)"
      say "$sample: recovered completed trim checkpoint"
      return
    fi
    die "$sample: uncheckpointed final trimmed BAM is not safely recoverable: $trim"
  fi

  shopt -s nullglob
  partials=("$trim".partial.*)
  shopt -u nullglob
  for partial in "${partials[@]}"; do
    if "$SAMTOOLS" quickcheck -v "$partial" >/dev/null 2>&1 \
       && grep -q '^total_records' "$log" 2>/dev/null; then
      say "$sample: promoting complete interrupted trim output: $partial"
      mv -- "$partial" "$trim"
      "$SAMTOOLS" index -@ "$DEDUP_THREADS" "$trim"
      validate_bam "$trim" || die "$sample: promoted trim BAM/index validation failed"
      touch "$(done_flag "$sample" 02_trim)"
      return
    fi
    say "$sample: removing truncated interrupted trim output: $partial"
    rm -f -- "$partial"
  done
}

recover_selected() {
  local sample
  mkdir -p "$OUT_ROOT"
  exec 9>"$OUT_ROOT/pipeline.lock"
  flock -n 9 || die "cannot recover while another pipeline process holds $OUT_ROOT/pipeline.lock"
  for sample in "${SELECTED[@]}"; do repair_trim_checkpoint "$sample"; done
  say "interrupted-output recovery complete"
}

run_selected() {
  local rc=0 running=0 sample
  mkdir -p "$OUT_ROOT"
  exec 9>"$OUT_ROOT/pipeline.lock"
  flock -n 9 || die "another pipeline process holds $OUT_ROOT/pipeline.lock"
  printf '%s\n' "$BASHPID" > "$OUT_ROOT/pipeline.pid"
  printf '%s\n' "${SELECTED[@]}" > "$OUT_ROOT/selected_samples.txt"

  for sample in "${SELECTED[@]}"; do repair_trim_checkpoint "$sample"; done

  (exec 9>&-; heartbeat_loop) &
  PIPELINE_HEARTBEAT_PID=$!
  trap cleanup_heartbeat EXIT
  trap 'exit 130' INT
  trap 'exit 143' TERM
  say "running ${#SELECTED[@]} sample(s), at most $SAMPLE_JOBS concurrently"
  for sample in "${SELECTED[@]}"; do
    one_sample "$sample" &
    running=$((running+1))
    if [ "$running" -ge "$SAMPLE_JOBS" ]; then
      wait -n || rc=1
      running=$((running-1))
    fi
  done
  while [ "$running" -gt 0 ]; do
    wait -n || rc=1
    running=$((running-1))
  done
  show_status
  [ "$rc" -eq 0 ] || die "one or more sample pipelines failed"
  say "all selected sample pipelines complete"
}

show_status() {
  local sample state last n step active=0 age
  pipeline_lock_held && active=1
  age=$(heartbeat_age)
  printf '%-22s %-12s %-7s %s\n' SAMPLE STATE STAGES DETAIL
  for sample in "${SAMPLES_ALL[@]}"; do
    last=""; n=0
    for step in 01_barcode 02_trim 02_dedup 02_untrimmed 03_gene 04_gencode 05_flightcollapse 06_joint; do
      [ -f "$(done_flag "$sample" "$step")" ] && n=$((n+1))
    done
    if [ -s "$(sample_root "$sample")/status.txt" ]; then
      last=$(tail -1 "$(sample_root "$sample")/status.txt")
      state=$(printf '%s' "$last" | cut -f2)
      if [ "$state" = RUNNING ] && [ "$active" -eq 0 ]; then
        state=STALE
        last="$last (pipeline lock is free)"
      elif [ "$state" = RUNNING ] && [ "$age" -gt "$STALE_SECONDS" ]; then
        state=STALLED
        last="$last (heartbeat ${age}s old)"
      fi
    elif [ "$n" -gt 0 ]; then state=PARTIAL
    else state=PENDING
    fi
    printf '%-22s %-12s %d/8    %s\n' "$sample" "$state" "$n" "${last:-}"
  done
}

pipeline_health() {
  local sample step completed=0 failed=0 running_markers=0 age
  for sample in "${SAMPLES_ALL[@]}"; do
    [ -f "$(done_flag "$sample" 06_joint)" ] && completed=$((completed+1))
    if [ -s "$(sample_root "$sample")/status.txt" ]; then
      case "$(tail -1 "$(sample_root "$sample")/status.txt" | cut -f2)" in
        FAILED) failed=$((failed+1)) ;;
        RUNNING) running_markers=$((running_markers+1)) ;;
      esac
    fi
  done

  if pipeline_lock_held; then
    age=$(heartbeat_age)
    if [ "$age" -gt "$STALE_SECONDS" ]; then
      printf '[PB601-organoid] ERROR: pipeline lock is held but heartbeat is %ss old (limit %ss)\n' \
        "$age" "$STALE_SECONDS" >&2
      return 2
    fi
    printf '[PB601-organoid] HEALTHY: pipeline active; heartbeat %ss old; %d/9 samples complete\n' \
      "$age" "$completed"
    return 0
  fi

  if [ "$completed" -eq "${#SAMPLES_ALL[@]}" ]; then
    printf '[PB601-organoid] HEALTHY: pipeline complete; 9/9 samples succeeded\n'
    return 0
  fi
  printf '[PB601-organoid] ERROR: pipeline is not running; lock is free; %d/9 complete, %d failed, %d stale RUNNING marker(s)\n' \
    "$completed" "$failed" "$running_markers" >&2
  printf '[PB601-organoid] ERROR: run the recovery command and inspect the logs\n' >&2
  return 3
}

monitor_pipeline() {
  while :; do
    printf '\n===== %s =====\n' "$(date -Is)"
    show_status
    pipeline_health || true
    printf '\nRecent master log:\n'
    tail -n 12 "$OUT_ROOT/pipeline.master.log" 2>/dev/null || true
    sleep "$MONITOR_SECONDS"
  done
}

usage() {
  sed -n '2,/^set -Eeuo pipefail$/p' "$0" | sed '$d; s/^# \{0,1\}//'
}

command=${1:-run}
case "$command" in
  run|check|recover) shift || true ;;
  status) show_status; pipeline_health; exit $? ;;
  health) pipeline_health; exit $? ;;
  monitor) monitor_pipeline; exit 0 ;;
  help|-h|--help) usage; exit 0 ;;
  *) die "unknown command '$command' (use run, check, status, or help)" ;;
esac

if [ "$#" -eq 0 ]; then SELECTED=("${SAMPLES_ALL[@]}"); else SELECTED=("$@"); fi
for sample in "${SELECTED[@]}"; do
  known_sample "$sample" \
    || die "unknown sample '$sample'; choose from: ${SAMPLES_ALL[*]}"
done

preflight
case "$command" in
  check) ;;
  recover) recover_selected ;;
  run) run_selected ;;
esac
