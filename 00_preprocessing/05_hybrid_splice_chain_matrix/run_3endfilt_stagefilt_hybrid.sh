#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
# Shared isoform catalogue + hybrid matrices for a pooled organoid run, with 3' ends handled by the pooled 3'-end
# filter (flightcollapse 0.6.3 native 3' handling OFF) and everything else as in hybrid_matrix_stagefilt.
# Default ROOT is the 13-sample pool (organoid_shared_063); run_pooled_3endfilt_pool.sh calls it with ROOT=<new pool>.
# See HANDOFF_3endfilt_hybrid_catalogue.md.
#
#   bash run_3endfilt_stagefilt_hybrid.sh check    # inputs, native-3'-off config, disk; creates the two output folders
#   bash run_3endfilt_stagefilt_hybrid.sh start    # check, then `all` in the background (nohup; log + pid printed)
#   bash run_3endfilt_stagefilt_hybrid.sh status   # progress of a running / finished build
#   bash run_3endfilt_stagefilt_hybrid.sh all      # every stage in the foreground
#   bash run_3endfilt_stagefilt_hybrid.sh <stage>  # one stage: stagefilt prep catalogue count atlas summary
#
# Reused as is (not recomputed):
#   pooled/flightcollapse_063_dedup_no3p          flightcollapse 0.6.3, native 3' off (537,604 models)
#   pooled/flightcollapse_063_dedup_no3p_3endfilt 3'-end filter + re-assigned matrix (276,349 models)
# Stages:
#   stagefilt  pooled_stage_filter.py (production rule) on the post-re-assignment 3endfilt matrix
#              -> pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt/organoids_pooled.3endfilt.stagefilt.*
#   prep       filtered .models.tsv + .flnc_count.txt (post-filter molecules) for the merge
#   catalogue  GENCODE v49 merge, production settings (fuzzy 5, end-tol 50, redundant dropped)   ~5 min
#   count      production by-sample wrapper, 13 samples, no source priority, pooled merge         ~17 h
#   atlas      31,583 atlas cells + qc20 (filter_hybrid_to_atlas_cells.py)  [RUN_ATLAS=1]           ~6 min
#   summary    acceptance checks -> hybrid_matrix_3endfilt_stagefilt/SUMMARY.md                   ~15 min
#
# Finished stages leave $OUT_ROOT/state/<stage>.done and are skipped next time (delete a marker to redo a stage).
# `count` also resumes on its own: the by-sample wrapper skips samples already complete. So after a crash or reboot,
# `start` again picks up where it stopped. Existing folders are never written to: both output folders must be absent
# on the first run, and are tagged with $OWNER so later runs can resume in them.
set -euo pipefail

# ============================== CONFIG ===================================== #
SELF="$(readlink -f "${BASH_SOURCE[0]}")"
PIPE_DIR="$(dirname "$SELF")"            # organoid_pooled_hybrid_matrix_pipeline (wrapper, merger, builder)
ROOT="${ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063}"
POOLED="$ROOT/pooled"
SAMPLES_TSV="${SAMPLES_TSV:-$ROOT/samples.tsv}"
GENCODE_GTF="${GENCODE_GTF:-${FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf}"
ATLAS_H5AD="${ATLAS_H5AD:-$ROOT/fc_atlas_pipeline/fc_atlas/fc_n12_b05eb43a_stagefilt_dbcbce/atlas_iso.h5ad}"

NO3P_DIR="$POOLED/flightcollapse_063_dedup_no3p"                  # reused
FILT_DIR="$POOLED/flightcollapse_063_dedup_no3p_3endfilt"         # reused
FILT_PREFIX="organoids_pooled.3endfilt"
STAGE_DIR="${STAGE_DIR:-$POOLED/flightcollapse_063_dedup_no3p_3endfilt_stagefilt}"   # new
STAGE_PREFIX="$FILT_PREFIX.stagefilt"                             # pooled_stage_filter.py names it <PREFIX>.stagefilt
CATALOGUE="3endfilt_stagefilt"
OUT_ROOT="${OUT_ROOT:-$ROOT/hybrid_matrix_$CATALOGUE}"            # new
PROD_ROOT="${PROD_ROOT:-$ROOT/hybrid_matrix_stagefilt}"           # read only, reference build for the summary
PROD_FC_DIR="${PROD_FC_DIR:-$POOLED/flightcollapse_063_dedup}"    # read only, its native-3'-ON flightcollapse run
REF_NAME="${REF_NAME:-production}"
RUN_COUNT="${RUN_COUNT:-1}"                                       # 0: catalogue only (no by-sample count, no atlas)
RUN_ATLAS="${RUN_ATLAS:-1}"                                       # 0: skip the atlas subset (atlas = old 12 samples)
EXPECT_NO3P="${EXPECT_NO3P:-537604}"                              # expected model counts of the reused runs
EXPECT_KEEP="${EXPECT_KEEP:-276349}"                              #   (0 = new pool: report only)
SUMMARY_NOTE="${SUMMARY_NOTE:-}"
CELL_UNIVERSE="$FILT_DIR/${FILT_PREFIX}_cells.txt"                # 2,292,575 columns (decision 3)

# stage filter: identical to production (pooled/logs/filter.log)
MIN_UMI=2
STAGE_FRAC=2/3
RULE=any

PY_FC=${PY_FC:-python}          # stage filter
PY_SC=${PY_SC:-python}          # merge, builder, helpers
PY_ATLAS=${PY_ATLAS:-python}    # atlas filter
STAGE_FILTER="${STAGE_FILTER:-${PIPE_DIR}/../04_pooled_catalogue_3end_stage_filter/pooled_stage_filter.py}"
MIN_FREE_GB="${MIN_FREE_GB:-30}"
# Per-sample inputs that moved after samples.tsv was written. The count stage reads a corrected copy,
# $OUT_ROOT/samples.build.tsv (prefix FROM=TO rewrite of every field); the shared samples.tsv is not touched.
PATH_FIXES=(
  # BD174a Read_Segmentation folder renamed (same files, unchanged since Sept): umi_tsv + umi_index
  "${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB556_4_sreads_bcM0002--bcM0002/=${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB556_4_sreads_bcM0002--bcM0002_BD174a/"
)
# =========================================================================== #

OWNER=".created_by_run_3endfilt_stagefilt_hybrid"
MERGED_PREFIX="$OUT_ROOT/catalogue/organoids_pooled_${CATALOGUE}_gencode_v49_joint"
MATRIX_PREFIX="$OUT_ROOT/matrix/organoids_pooled_${CATALOGUE}_joint"
ATLAS_PREFIX="$OUT_ROOT/matrix_atlas_cells/organoids_pooled_${CATALOGUE}_joint_atlas_cells"
STATE="$OUT_ROOT/state"
LOGS="$OUT_ROOT/logs"
CMDS="$LOGS/commands.txt"
STAMP="$(date +%Y%m%d_%H%M%S)"
STAGES=(stagefilt prep catalogue)
[[ "$RUN_COUNT" == 1 ]] && STAGES+=(count)
[[ "$RUN_COUNT" == 1 && "$RUN_ATLAS" == 1 ]] && STAGES+=(atlas)
STAGES+=(summary)
STAGE_NAME=-

log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }
run() {  # record the exact command, then run it
  printf '%s  [%s]  %s\n' "$(date -Is)" "$STAGE_NAME" "$(printf '%q ' "$@")" >> "$CMDS"
  "$@"
}
need() { for f in "$@"; do [[ -e "$f" ]] || die "missing input: $f"; done; }

claim_dir() {  # never write into a folder this script did not create
  local d=$1
  if [[ -e "$d" && ! -e "$d/$OWNER" ]]; then
    die "$d exists and was not created by this script; refusing to write into it (move it or set another path)"
  fi
  mkdir -p "$d"
  [[ -e "$d/$OWNER" ]] || echo "created $(date -Is) by $SELF" > "$d/$OWNER"
}

require_claimed() {
  for d in "$STAGE_DIR" "$OUT_ROOT"; do
    [[ -e "$d/$OWNER" ]] || die "$d not set up; run: bash $SELF check"
  done
  mkdir -p "$STATE" "$LOGS"
}

write_build_samples() {  # corrected copy of samples.tsv for the by-sample count; every per-sample input must exist
  local out="$OUT_ROOT/samples.build.tsv" fix from to f missing=0
  cp "$SAMPLES_TSV" "$out.tmp"
  for fix in "${PATH_FIXES[@]}"; do
    from=${fix%%=*}; to=${fix#*=}
    FROM="$from" TO="$to" awk 'BEGIN{FS=OFS="\t"; f=ENVIRON["FROM"]; t=ENVIRON["TO"]}
      {for (i = 1; i <= NF; i++) if (index($i, f) == 1) $i = t substr($i, length(f) + 1); print}' \
      "$out.tmp" > "$out.tmp2"
    mv "$out.tmp2" "$out.tmp"
  done
  mv "$out.tmp" "$out"
  while read -r f; do
    [[ -e "$f" ]] || { echo "missing per-sample input: $f" >&2; missing=1; }
  done < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} {print $c["bam_dedup"]; print $c["umi_tsv"]; print $c["umi_index"]}' "$out")
  (( missing == 0 )) || die "per-sample inputs missing (fix the path in samples.tsv or add a PATH_FIXES entry)"
  if ! cmp -s "$SAMPLES_TSV" "$out"; then
    log "per-sample paths rewritten in $out:"; diff <(tr '\t' '\n' < "$SAMPLES_TSV") <(tr '\t' '\n' < "$out") | grep '^>' || true
  fi
  BUILD_SAMPLES_TSV=$out
}

export_build_env() {  # the variables run_pooled_hybrid.sh / run_pooled_hybrid_by_sample.{sh,py} read
  export CATALOGUE POOLED_ROOT="$ROOT" SAMPLES_TSV GENCODE_GTF OUT_ROOT MERGED_PREFIX CELL_UNIVERSE
  export FC_DIR="$STAGE_DIR"
  export FC_GTF="$STAGE_DIR/$STAGE_PREFIX.gtf"
  export FC_MODELS="$STAGE_DIR/$STAGE_PREFIX.models.tsv"
  export FC_SUPPORT="$STAGE_DIR/$STAGE_PREFIX.flnc_count.txt"
  export KEEP_REDUNDANT=0          # decision 2: production merge, redundant models dropped
  export SOURCE_PRIORITY=          # decision 2: no flightcollapse priority
  export PYTHON_BIN="$PY_SC" THREADS=1 PYTHONUNBUFFERED=1
}

run_stage() {  # run_stage <name>
  local name=$1 t0=$SECONDS
  if [[ -e "$STATE/$name.done" ]]; then log "$name: already done ($STATE/$name.done)"; return 0; fi
  STAGE_NAME=$name
  log "===== $name: start ====="
  "stage_$name"
  touch "$STATE/$name.done"
  log "===== $name: done in $(( (SECONDS - t0) / 60 )) min ====="
}

# --------------------------------------------------------------------------- #
stage_check() {
  [[ "$OUT_ROOT" != "$PROD_ROOT" && "$STAGE_DIR" != "$FILT_DIR" && "$STAGE_DIR" != "$NO3P_DIR" ]] \
    || die "output paths point at an existing production folder"
  for x in "$PY_FC" "$PY_SC" "$PY_ATLAS"; do command -v "$x" >/dev/null || die "python not executable: $x"; done
  [[ "$RUN_ATLAS" == 1 ]] && need "$ATLAS_H5AD"
  need "$STAGE_FILTER" "$SAMPLES_TSV" "$GENCODE_GTF" \
       "$PIPE_DIR/run_pooled_hybrid.sh" "$PIPE_DIR/run_pooled_hybrid_by_sample.sh" \
       "$PIPE_DIR/run_pooled_hybrid_by_sample.py" "$PIPE_DIR/build_merged_catalogue.py" \
       "$PIPE_DIR/isoform_matrix_builder_gencode.py" "$PIPE_DIR/merge_sample_matrices.py" \
       "$PIPE_DIR/filter_hybrid_to_atlas_cells.py" "$PIPE_DIR/prep_3endfilt_stagefilt_inputs.py" \
       "$PIPE_DIR/summarize_3endfilt_stagefilt_build.py" \
       "$NO3P_DIR/organoids_pooled.config.json" "$NO3P_DIR/organoids_pooled_isoforms.txt" \
       "$FILT_DIR/end_decisions.tsv.gz" "$FILT_DIR/$FILT_PREFIX.gtf" "$FILT_DIR/$FILT_PREFIX.models.tsv" \
       "$FILT_DIR/${FILT_PREFIX}_isoforms.txt" "$FILT_DIR/${FILT_PREFIX}_isoform_metadata.txt" \
       "$CELL_UNIVERSE" "$FILT_DIR/${FILT_PREFIX}_umi_corrected_isoform_matrix.mtx"
  "$PY_FC" -c "import numpy, pandas"
  "$PY_SC" -c "import numpy, pandas, scipy, pysam, intervaltree"
  if [[ "$RUN_ATLAS" == 1 ]]; then
    "$PY_ATLAS" -c "import numpy, anndata" 2>/dev/null || "$PY_ATLAS" -c "import numpy, h5py"
  fi

  # decision 1 premise: the flightcollapse run used had native 3' handling off
  "$PY_SC" - "$NO3P_DIR/organoids_pooled.config.json" <<'PY'
import json, sys
c = json.load(open(sys.argv[1]))
f, t = c["secondpass"]["end3_filter"], c["posthoc"]["end3_tolerance"]
print(f"flightcollapse config: secondpass.end3_filter={f} posthoc.end3_tolerance={t}")
sys.exit(0 if (f is False and t == -1) else "native 3' handling was ON in this config")
PY

  # step 2 checks: same model set, and the matrix the stage filter will read is the post-re-assignment one
  local n_keep n_iso n_cells hdr
  n_keep=$(zcat "$FILT_DIR/end_decisions.tsv.gz" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="decision") d=i; next} $d=="keep"{n++} END{print n+0}')
  n_iso=$(wc -l < "$FILT_DIR/${FILT_PREFIX}_isoforms.txt")
  n_cells=$(wc -l < "$CELL_UNIVERSE")
  hdr=$(grep -m1 -v '^%' "$FILT_DIR/${FILT_PREFIX}_umi_corrected_isoform_matrix.mtx")
  log "3endfilt: keep rows $n_keep, matrix isoforms $n_iso, cells $n_cells, mtx header '$hdr'"
  [[ "$n_keep" == "$n_iso" ]] || die "end_decisions keep ($n_keep) != 3endfilt isoforms ($n_iso)"
  read -r h_r h_c _ <<< "$hdr"
  [[ "$h_r" == "$n_cells" && "$h_c" == "$n_iso" ]] \
    || die "3endfilt matrix is ${h_r}x${h_c}; pooled_stage_filter.py needs cells x models (${n_cells}x${n_iso})"

  local free_gb
  free_gb=$(df -BG --output=avail "$ROOT" | tail -1 | tr -dc 0-9)
  log "free on $ROOT: ${free_gb} GB (need ${MIN_FREE_GB}); MemAvailable: $(awk '/MemAvailable/{printf "%.0f GB", $2/1048576}' /proc/meminfo)"
  (( free_gb >= MIN_FREE_GB )) || die "less than ${MIN_FREE_GB} GB free on $ROOT"

  claim_dir "$STAGE_DIR"
  claim_dir "$OUT_ROOT"
  mkdir -p "$STATE" "$LOGS"
  write_build_samples
  log "check OK -> stage filter in $STAGE_DIR, build in $OUT_ROOT"
}

stage_stagefilt() {
  # pooled_stage_filter.py reads <RUN_DIR>/<PREFIX>{.gtf,_cells.txt,_isoforms.txt,_isoform_metadata.txt,
  # _umi_corrected_isoform_matrix.mtx} and writes <RUN_DIR>/<PREFIX>.stagefilt.*; link the 3endfilt inputs into the
  # new folder so nothing is written into flightcollapse_063_dedup_no3p_3endfilt
  local suf
  for suf in .gtf _cells.txt _isoforms.txt _isoform_metadata.txt _umi_corrected_isoform_matrix.mtx; do
    ln -sfn "$FILT_DIR/$FILT_PREFIX$suf" "$STAGE_DIR/$FILT_PREFIX$suf"
  done
  run "$PY_FC" "$STAGE_FILTER" --set SAMPLES_TSV="$SAMPLES_TSV" --set RUN_DIR="$STAGE_DIR" \
      --set PREFIX="$FILT_PREFIX" --set MIN_UMI="$MIN_UMI" --set STAGE_FRAC="$STAGE_FRAC" --set RULE="$RULE" \
      --set BARCODE_SEP=: --set WRITE_MATRIX=True 2>&1 | tee "$STAGE_DIR/stagefilt.log"
  need "$STAGE_DIR/$STAGE_PREFIX.gtf" "$STAGE_DIR/$STAGE_PREFIX.keep.txt" "$STAGE_DIR/$STAGE_PREFIX.presence.tsv.gz"
}

stage_prep() {
  run "$PY_SC" "$PIPE_DIR/prep_3endfilt_stagefilt_inputs.py" \
      --set FILT_MODELS="$FILT_DIR/$FILT_PREFIX.models.tsv" --set STAGE_DIR="$STAGE_DIR" \
      --set STAGE_PREFIX="$STAGE_PREFIX" 2>&1 | tee "$STAGE_DIR/prep.log"
}

stage_catalogue() {
  export_build_env
  # -> build_merged_catalogue.py GENCODE FC_GTF --db-name flightcollapse --fuzzy 5 --end-tol 50
  #    -o MERGED_PREFIX --db-classification FC_MODELS --db-support FC_SUPPORT   (no --keep-redundant)
  run "$PIPE_DIR/run_pooled_hybrid.sh" merge 2>&1 | tee "$LOGS/catalogue_$STAMP.log"
  need "$MERGED_PREFIX.gtf" "${MERGED_PREFIX}_merge_verdicts.tsv"
}

stage_count() {
  export_build_env
  write_build_samples
  export SAMPLES_TSV="$BUILD_SAMPLES_TSV"   # corrected per-sample paths (PATH_FIXES)
  # production by-sample wrapper: 13 per-sample scans against the joint catalogue, then the pooled merge.
  # Resumable: samples already complete are skipped.
  run "$PIPE_DIR/run_pooled_hybrid_by_sample.sh" all 2>&1 | tee "$LOGS/run_$STAMP.log"
  need "${MATRIX_PREFIX}_umi_corrected_isoform_matrix.mtx" "${MATRIX_PREFIX}_cell_metadata.tsv"
}

stage_atlas() {
  mkdir -p "$(dirname "$ATLAS_PREFIX")"
  local timer=()
  [[ -x /usr/bin/time ]] && timer=(/usr/bin/time -v)
  run "${timer[@]}" "$PY_ATLAS" -u "$PIPE_DIR/filter_hybrid_to_atlas_cells.py" \
      --input-prefix "$MATRIX_PREFIX" --atlas-h5ad "$ATLAS_H5AD" --output-prefix "$ATLAS_PREFIX" \
      2>&1 | tee "$(dirname "$ATLAS_PREFIX")/filter.log"
  need "${ATLAS_PREFIX}_filter_audit.json" "${ATLAS_PREFIX}_qc20_filter_audit.json"
}

stage_summary() {
  run "$PY_SC" "$PIPE_DIR/summarize_3endfilt_stagefilt_build.py" \
      --set NO3P_DIR="$NO3P_DIR" --set FILT_DIR="$FILT_DIR" --set FILT_PREFIX="$FILT_PREFIX" \
      --set STAGE_DIR="$STAGE_DIR" --set STAGE_PREFIX="$STAGE_PREFIX" --set OUT_ROOT="$OUT_ROOT" \
      --set CATALOGUE="$CATALOGUE" --set PROD_ROOT="$PROD_ROOT" --set PROD_FC_DIR="$PROD_FC_DIR" \
      --set NO3P_LOG="$POOLED/logs/fc_dedup_no3p.log" --set SAMPLES_TSV="$SAMPLES_TSV" \
      --set EXPECT_NO3P="$EXPECT_NO3P" --set EXPECT_KEEP="$EXPECT_KEEP" --set RUN_ATLAS="$( [[ $RUN_COUNT == 1 ]] && echo "$RUN_ATLAS" || echo 0 )" --set RUN_COUNT="$RUN_COUNT" \
      --set REF_NAME="$REF_NAME" --set NOTE="$SUMMARY_NOTE" 2>&1 | tee "$LOGS/summary.log"
}

# --------------------------------------------------------------------------- #
status() {
  echo "build: $OUT_ROOT"
  local pidf
  pidf=$(ls -t "$LOGS"/driver_*.pid 2>/dev/null | head -1 || true)
  if [[ -n "$pidf" ]] && kill -0 "$(cat "$pidf")" 2>/dev/null; then
    echo "driver: RUNNING (pid $(cat "$pidf"))"
  else
    echo "driver: not running"
  fi
  for s in "${STAGES[@]}"; do
    [[ -e "$STATE/$s.done" ]] && echo "  [done] $s" || echo "  [    ] $s"
  done
  local dl rl sl
  dl=$(ls -t "$LOGS"/driver_*.log 2>/dev/null | head -1 || true)
  [[ -n "$dl" ]] && { echo "--- $dl"; grep -E '=====|ERROR' "$dl" | tail -n 4 || true; }
  rl=$(ls -t "$LOGS"/run_*.log 2>/dev/null | head -1 || true)
  if [[ -n "$rl" ]]; then
    echo "--- samples ($(grep -cE ': complete' "$rl" || true)/$(( $(wc -l < "$SAMPLES_TSV") - 1 )) complete) $rl"
    grep -E 'starting|complete|EXIT|failed' "$rl" | tail -n 3 || true
  fi
  sl=$(ls -t "$LOGS"/samples/*.log 2>/dev/null | head -1 || true)
  [[ -n "$sl" ]] && { echo "--- $sl"; tail -n 2 "$sl"; }
  [[ -e "$OUT_ROOT/SUMMARY.md" ]] && { echo "--- SUMMARY.md"; grep -E '^Checks:|^- FAIL' "$OUT_ROOT/SUMMARY.md" || true; }
  echo "free on $ROOT: $(df -h --output=avail "$ROOT" | tail -1 | tr -d ' ')"
}

start() {
  stage_check
  local pidf
  pidf=$(ls -t "$LOGS"/driver_*.pid 2>/dev/null | head -1 || true)
  if [[ -n "$pidf" ]] && kill -0 "$(cat "$pidf")" 2>/dev/null; then
    die "a build is already running (pid $(cat "$pidf")); see: bash $SELF status"
  fi
  local lg="$LOGS/driver_$STAMP.log"
  nohup setsid bash "$SELF" all > "$lg" 2>&1 < /dev/null &
  echo $! > "$LOGS/driver_$STAMP.pid"
  echo "started: pid $!"
  echo "log:     $lg"
  echo "follow:  tail -f $lg"
  echo "status:  bash $SELF status"
}

all() {
  trap 'rc=$?; printf "\n===== DRIVER EXIT: status=%s time=%s =====\n" "$rc" "$(date -Is)"' EXIT
  log "driver: $SELF ($(hostname)), pid $$"
  stage_check                     # creates / verifies the output folders (incl. $STATE)
  exec 8> "$STATE/driver.lock"
  flock -n 8 || die "another driver holds $STATE/driver.lock"
  for s in "${STAGES[@]}"; do run_stage "$s"; done
  log "finished -> $OUT_ROOT/SUMMARY.md"
}

case "${1:-}" in
  check)  stage_check ;;
  start)  start ;;
  status) status ;;
  all)    all ;;
  stagefilt|prep|catalogue|count|atlas|summary)
          require_claimed; exec 8> "$STATE/driver.lock"; flock -n 8 || die "a driver is running"
          run_stage "$1" ;;
  *) sed -n '2,32p' "$SELF"; exit 1 ;;
esac
