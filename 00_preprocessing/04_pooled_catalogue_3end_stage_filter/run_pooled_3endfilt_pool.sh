#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
# One pooled organoid catalogue, end to end, for a sample manifest in pools/:
#   pool the dedup reads -> flightcollapse 0.6.3 with native 3' handling OFF -> 3'-end scoring + filter
#   -> stage filter (present >= 2 UMIs; >= ceil(2/3 n) samples of a stage; any stage) -> GENCODE v49 merge
#   -> per-sample hybrid matrices + pooled merge -> SUMMARY.md
#
#   bash run_pooled_3endfilt_pool.sh <pool> check    # manifest, inputs, thresholds, disk; creates the pool root
#   bash run_pooled_3endfilt_pool.sh <pool> start    # check, then `all` under nohup (pid + log printed)
#   bash run_pooled_3endfilt_pool.sh <pool> status   # progress
#   bash run_pooled_3endfilt_pool.sh <pool> all      # everything in the foreground
#   bash run_pooled_3endfilt_pool.sh <pool> <stage>  # one stage: index merge fc eval filter3 hybrid
#   bash run_pooled_3endfilt_pool.sh <pool> redo-fc  # move fc..hybrid outputs to <root>/superseded_<stamp>/, keep index+merge
#   pools: std13 (STD + STD/Takara RI, 13 samples), all19 (every chemistry, 19 samples),
#          tc11 (timecourse selection 2026-11-25, 3 early / 5 intermediate / 3 adult) -> pools/samples_pooled_<pool>.tsv
#          pools/samples_metadata_<pool>.csv, if present, is copied to <root>/samples_metadata.csv by `check`
#
# Stages (each leaves $POOL_ROOT/state/<stage>.done and is skipped next time; delete a marker to redo it):
#   index    build_pooled_umi_index.py: per-sample cached indices -> one index, cells "<sample>:<barcode>",
#            restricted to each sample's dedup selected reads                                        ~1.5 h
#   merge    samtools merge of the per-sample dedup.untrimmed BAMs + index                           ~2 h
#   fc       flightcollapse 0.6.3 with the November no-3' config (organoid_shared_063 no3p run), only its
#            four input/output paths changed                                                        ~10 h
#   eval     evaluate_fc_terminal_ends.py (pooled preset) on the no3p run alone (eval_no3p_only.py)  ~3-5 h
#   filter3  pooled_3end_filter.py all (decide / apply / report), published analysis rule              ~1 h
#   hybrid   run_3endfilt_stagefilt_hybrid.sh all with ROOT=<pool root>: stage filter, prep, GENCODE merge,
#            summary (~15 min). MATRIX=1 adds the by-sample count + pooled matrix (~25 h); atlas subset off.
#            Catalogue: <pool root>/hybrid_matrix_3endfilt_stagefilt/catalogue/
#                       organoids_pooled_3endfilt_stagefilt_gencode_v49_joint.gtf
# Layout of the pool root mirrors organoid_shared_063 (pooled/organoids_pooled.dedup.bam, pooled/flightcollapse_063_
# dedup_no3p, pooled/evaluation_no3p, pooled/flightcollapse_063_dedup_no3p_3endfilt, hybrid_matrix_3endfilt_stagefilt),
# so the hybrid driver runs on it unchanged. Nothing outside the pool root is written.
set -euo pipefail

POOL="${1:-}"; MODE="${2:-}"
# ============================== CONFIG ===================================== #
SELF="$(readlink -f "${BASH_SOURCE[0]}")"
PIPE_DIR="$(dirname "$SELF")"
HYBRID_DIR="$PIPE_DIR/../05_hybrid_splice_chain_matrix"
POOL_CONFIG_DIR="${POOL_CONFIG_DIR:-$HYBRID_DIR/pools}"
MANIFEST="$POOL_CONFIG_DIR/samples_pooled_${POOL}.tsv"
POOL_ROOT="${POOL_ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_${POOL}_063}"
OLD_ROOT=${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_shared_063   # 13-sample pool, read only: reference build for the summary
# Local copies of the pooled-catalogue code and production settings.
TEMPLATE_CFG="$PIPE_DIR/config/organoids_pooled.no3p.template.config.json"   # = the November no-3' run's config
INDEX_BUILDER="$PIPE_DIR/build_pooled_umi_index.py"
FILTER3="$PIPE_DIR/pooled_3end_filter.py"
FC_ENV="${FC_ENV:-}"
FC="${FC:-${FC_ENV:+$FC_ENV/bin/}flightcollapse}"
PY_FC="${PY_FC:-${FC_ENV:+$FC_ENV/bin/}python}"
SAMTOOLS="${SAMTOOLS:-samtools}"
THREADS="${THREADS:-16}"          # samtools merge / index
FC_WORKERS="${FC_WORKERS:-4}"     # as the November run (flightcollapse clamps to free RAM, 8 GB/worker)
EVAL_WORKERS="${EVAL_WORKERS:-6}"
MIN_FREE_GB="${MIN_FREE_GB:-400}"
MATRIX="${MATRIX:-0}"             # 0: stop after the GENCODE merge (catalogue); 1: also by-sample matrices (~25 h)
# The November no-3' run passed these on the command line (run_no3p_pooled.sh). They are in the template config too,
# but flightcollapse re-applies its CLI default for terminal.prune_terminal_variants when only -c is given (std13
# run of 2026-11-23 came out with pruning ON), so they are always passed explicitly and verified afterwards.
FC_3P_OVERRIDES=(
  --set ends.snap_to_gene_level_3p_ends=false
  --set ends.min_end_share=0
  --set ends.require_polya_evidence_for_utr_variant=false
  --set ends.max_utr_variants_per_parent=1000
  --set ends.emit_unresolved_3p=true
  --set terminal.prune_terminal_variants=false
  --set terminal.promote_terminal_ends=false
  --set secondpass.end3_filter=false
)
STAGE_FRAC_NUM=2; STAGE_FRAC_DEN=3   # only for the threshold printout; the filter itself uses STAGE_FRAC=2/3
# =========================================================================== #

PREFIX=organoids_pooled
POOLED="$POOL_ROOT/pooled"
BAM="$POOLED/$PREFIX.dedup.bam"
UMI_NPZ="$POOLED/$PREFIX.dedup.umi_index.npz"
UMI_TSV="$POOLED/$PREFIX.dedup.umi_header.tsv"
FC_OUT="$POOLED/flightcollapse_063_dedup_no3p"
FC_CFG="$POOLED/$PREFIX.no3p.config.json"
EVAL_OUT="$POOLED/evaluation_no3p"
FILT_OUT="$POOLED/flightcollapse_063_dedup_no3p_3endfilt"
PLOGS="$POOLED/logs"
STATE="$POOL_ROOT/state"
LOGS="$POOL_ROOT/logs"
CMDS="$LOGS/commands.txt"
SAMPLES="$POOL_ROOT/samples.tsv"
OWNER=".created_by_run_pooled_3endfilt_pool"
HYBRID="$HYBRID_DIR/run_3endfilt_stagefilt_hybrid.sh"
STAMP="$(date +%Y%m%d_%H%M%S)"
STAGES=(index merge fc eval filter3 hybrid)
STAGE_NAME=-

log() { echo "[$(date '+%F %T')] [$POOL] $*"; }
die() { echo "ERROR [$POOL]: $*" >&2; exit 1; }
need() { for f in "$@"; do [[ -e "$f" ]] || die "missing input: $f"; done; }
run() {
  printf '%s  [%s]  %s\n' "$(date -Is)" "$STAGE_NAME" "$(printf '%q ' "$@")" >> "$CMDS"
  "$@"
}
col() { awk -F'\t' -v c="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next} {print $k}' "$2"; }

hybrid_env() {  # how the hybrid driver is pointed at this pool
  env ROOT="$POOL_ROOT" SAMPLES_TSV="$SAMPLES" \
      PROD_ROOT="$OLD_ROOT/hybrid_matrix_stagefilt" PROD_FC_DIR="$OLD_ROOT/pooled/flightcollapse_063_dedup" \
      REF_NAME="old 13-sample production" RUN_COUNT="$MATRIX" RUN_ATLAS=0 EXPECT_NO3P=0 EXPECT_KEEP=0 \
      SUMMARY_NOTE="Pool \`$POOL\`: $(( $(wc -l < "$SAMPLES") - 1 )) samples ($(col sample "$SAMPLES" | tr '\n' ' '))." \
      "$@"
}

run_stage() {
  local name=$1 t0=$SECONDS
  if [[ -e "$STATE/$name.done" ]]; then log "$name: already done"; return 0; fi
  STAGE_NAME=$name
  log "===== $name: start ====="
  "stage_$name"
  touch "$STATE/$name.done"
  log "===== $name: done in $(( (SECONDS - t0) / 60 )) min ====="
}

# --------------------------------------------------------------------------- #
stage_check() (
  [[ -n "$POOL" && -f "$MANIFEST" ]] || die "no manifest $MANIFEST (pools: $(ls "$POOL_CONFIG_DIR"/ 2>/dev/null | sed -n 's/^samples_pooled_\(.*\)\.tsv$/\1/p' | tr '\n' ' '))"
  [[ "$POOL_ROOT" != "$OLD_ROOT" ]] || die "POOL_ROOT must not be $OLD_ROOT"
  command -v "$FC" >/dev/null || die "FlightCollapse not found: $FC"
  command -v "$PY_FC" >/dev/null || die "Python not found: $PY_FC"
  "$FC" --version | grep -q "flightcollapse 0\.6\.3" || die "expected flightcollapse 0.6.3: $("$FC" --version)"
  command -v "$SAMTOOLS" >/dev/null || die "samtools not on PATH"
  need "$TEMPLATE_CFG" "$INDEX_BUILDER" "$FILTER3" "$PIPE_DIR/evaluate_fc_terminal_ends.py" "$HYBRID" \
       "$PIPE_DIR/eval_no3p_only.py"

  # the template is the November no-3' config: native 3' handling must be off in it
  "$PY_FC" - "$TEMPLATE_CFG" <<'PY'
import json, sys
c = json.load(open(sys.argv[1]))
want = {("secondpass", "end3_filter"): False, ("posthoc", "end3_tolerance"): -1,
        ("terminal", "prune_terminal_variants"): False, ("terminal", "promote_terminal_ends"): False,
        ("ends", "snap_to_gene_level_3p_ends"): False, ("ends", "require_polya_evidence_for_utr_variant"): False,
        ("ends", "min_end_share"): 0.0, ("ends", "max_utr_variants_per_parent"): 1000, ("ends", "emit_unresolved_3p"): True}
bad = {f"{a}.{b}": c[a][b] for (a, b), v in want.items() if c[a][b] != v}
sys.exit(f"template config has native 3' settings ON: {bad}" if bad else 0)
PY

  # manifest: unique samples, known stages, every per-sample input present
  local dup bad=0 f resolved_manifest
  resolved_manifest=$(mktemp)
  trap 'rm -f -- "$resolved_manifest"' EXIT
  "$PY_FC" "$PIPE_DIR/../materialize_inputs.py" "$MANIFEST" > "$resolved_manifest"
  dup=$(col sample "$MANIFEST" | sort | uniq -d)
  [[ -z "$dup" ]] || die "duplicate sample names: $dup"
  col stage "$MANIFEST" | grep -vqxE 'early|intermediate|adult' && die "unknown stage in $MANIFEST"
  for c in bam_dedup selected_names umi_tsv umi_index; do
    while IFS= read -r f; do [[ -e "$f" ]] || { echo "missing ($c) $f" >&2; bad=1; }; done < <(col "$c" "$resolved_manifest")
  done
  while IFS= read -r f; do [[ -e "$f.bai" || -e "${f%.bam}.bai" ]] || { echo "missing BAM index $f.bai" >&2; bad=1; }; done < <(col bam_dedup "$resolved_manifest")
  while IFS= read -r f; do [[ -e "$f.fcidx.none.npz" ]] || { echo "no cached UMI index for $f (index stage would rebuild it: slow)" >&2; }; done < <(col umi_tsv "$resolved_manifest")
  [[ $bad == 0 ]] || die "per-sample inputs missing"

  log "pool $POOL: $(( $(wc -l < "$MANIFEST") - 1 )) samples -> $POOL_ROOT"
  awk -F'\t' -v N="$STAGE_FRAC_NUM" -v D="$STAGE_FRAC_DEN" '
    NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}
    {s=$c["stage"]; n[s]++; m[s]=m[s] " " $c["sample"]; if(!(s in o)) o[s]=++k}
    END{for(s in o) ord[o[s]]=s
        for(i=1;i<=k;i++){s=ord[i]; need=int((N*n[s]+D-1)/D); printf "  %-12s %2d samples, present in >= %d:%s\n", s, n[s], need, m[s]}}' "$MANIFEST"

  local free_gb gb=0 disk_path
  disk_path=$(realpath -m "$POOL_ROOT")
  while [[ ! -d "$disk_path" ]]; do disk_path=$(dirname "$disk_path"); done
  while IFS= read -r f; do gb=$(( gb + $(stat -c %s "$f") / 1000000000 )); done < <(col bam_dedup "$resolved_manifest")
  free_gb=$(df -BG --output=avail "$disk_path" | tail -1 | tr -dc 0-9)
  log "dedup BAMs ${gb} GB; free ${free_gb} GB (need ${MIN_FREE_GB}); MemAvailable $(awk '/MemAvailable/{printf "%.0f GB", $2/1048576}' /proc/meminfo)"
  (( free_gb >= MIN_FREE_GB )) || die "less than ${MIN_FREE_GB} GB free"

  if [[ -e "$POOL_ROOT" && ! -e "$POOL_ROOT/$OWNER" ]]; then
    die "$POOL_ROOT exists and was not created by this script; refusing to write into it"
  fi
  mkdir -p "$POOL_ROOT" "$POOLED" "$PLOGS" "$STATE" "$LOGS"
  [[ -e "$POOL_ROOT/$OWNER" ]] || echo "created $(date -Is) by $SELF" > "$POOL_ROOT/$OWNER"
  if [[ -e "$SAMPLES" ]]; then
    cmp -s "$resolved_manifest" "$SAMPLES" || die "$SAMPLES differs from $MANIFEST; this pool was started with another sample list or data root"
  else
    cp "$resolved_manifest" "$SAMPLES"
  fi
  local meta="$POOL_CONFIG_DIR/samples_metadata_${POOL}.csv"
  if [[ -e "$meta" ]]; then
    if [[ -e "$POOL_ROOT/samples_metadata.csv" ]]; then
      cmp -s "$meta" "$POOL_ROOT/samples_metadata.csv" || log "WARNING: $meta differs from the copy in $POOL_ROOT (kept the copy)"
    else
      cp "$meta" "$POOL_ROOT/samples_metadata.csv"
    fi
    local a b
    a=$(col sample "$SAMPLES" | sort | tr '\n' ' ')
    b=$(awk -F, 'NR>1{print $1}' "$meta" | sort | tr '\n' ' ')
    [[ "$a" == "$b" ]] || die "samples in $meta do not match the manifest"
  fi
  log "check OK"
)

stage_index() {
  run "$PY_FC" "$INDEX_BUILDER" --set SAMPLES_TSV="$SAMPLES" --set OUTDIR="$POOLED" \
      --set PREFIX="$PREFIX.dedup" --set FILTER_TO_SELECTED=True 2>&1 | tee "$PLOGS/index_dedup.log"
  need "$UMI_NPZ" "$UMI_TSV"
  grep -q "no read hash is shared between samples" "$PLOGS/index_dedup.log" \
    || log "WARNING: cross-sample read-hash collisions were dropped; see $PLOGS/index_dedup.log"
}

stage_merge() {
  local bams
  mapfile -t bams < <(col bam_dedup "$SAMPLES")
  {
    log "merging ${#bams[@]} BAMs -> $BAM"
    run "$SAMTOOLS" merge -@ "$THREADS" -c -p -f -o "$BAM" "${bams[@]}"
    run "$SAMTOOLS" index -@ "$THREADS" "$BAM"
    "$SAMTOOLS" idxstats "$BAM" | awk '{m+=$3; u+=$4} END{printf "mapped %d, unmapped %d\n", m, u}'
  } 2>&1 | tee "$PLOGS/merge_dedup.log"
}

stage_fc() {
  # November no-3' config with only bam / barcode TSV / UMI index / outdir changed; the diff is printed and any
  # other difference stops the stage before flightcollapse starts
  local resolved_template="$POOLED/$PREFIX.no3p.resolved.template.json"
  "$PY_FC" "$PIPE_DIR/../materialize_inputs.py" "$TEMPLATE_CFG" > "$resolved_template"
  "$PY_FC" - "$resolved_template" "$FC_CFG" "$BAM" "$UMI_TSV" "$UMI_NPZ" "$FC_OUT" <<'PY'
import json, sys
src, dst, bam, tsv, npz, out = sys.argv[1:]
c = json.load(open(src))
old = json.load(open(src))
c["bam"] = bam
c["molecules"]["barcode_umi_tsv"] = tsv
c["molecules"]["index_path"] = npz
c["output"]["outdir"] = out
json.dump(c, open(dst, "w"), indent=2)
def flat(d, p=""):
    o = {}
    for k, v in d.items():
        o.update(flat(v, p + k + ".") if isinstance(v, dict) else {p + k: v})
    return o
a, b = flat(old), flat(c)
diff = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
for k in diff:
    print(f"config: {k}: {a.get(k)} -> {b.get(k)}")
allowed = {"bam", "molecules.barcode_umi_tsv", "molecules.index_path", "output.outdir"}
sys.exit(f"unexpected config differences: {set(diff) - allowed}" if set(diff) - allowed else 0)
PY
  mkdir -p "$FC_OUT"
  "$FC" --version
  run "$FC" run -c "$FC_CFG" -o "$FC_OUT" -p "$PREFIX" -j "$FC_WORKERS" --end3-tolerance -1 \
      "${FC_3P_OVERRIDES[@]}" 2>&1 | tee "$PLOGS/fc_dedup_no3p.log"
  grep -qF "loading cached index $UMI_NPZ" "$PLOGS/fc_dedup_no3p.log" \
    || die "flightcollapse log does not show the pool's UMI index $UMI_NPZ"
  need "$FC_OUT/$PREFIX.models.tsv" "$FC_OUT/$PREFIX.gtf" "$FC_OUT/${PREFIX}_umi_corrected_isoform_matrix.mtx" \
       "$FC_OUT/$PREFIX.config.json"
  # the config flightcollapse wrote is what it ran with: every native-3' key must be at its OFF value
  "$PY_FC" - "$FC_OUT/$PREFIX.config.json" "$BAM" "$resolved_template" <<'PY'
import json, sys
c, bam, tpl = json.load(open(sys.argv[1])), sys.argv[2], json.load(open(sys.argv[3]))
want = {("secondpass", "end3_filter"): False, ("posthoc", "end3_tolerance"): -1,
        ("terminal", "prune_terminal_variants"): False, ("terminal", "promote_terminal_ends"): False,
        ("ends", "snap_to_gene_level_3p_ends"): False, ("ends", "require_polya_evidence_for_utr_variant"): False,
        ("ends", "min_end_share"): 0.0, ("ends", "max_utr_variants_per_parent"): 1000, ("ends", "emit_unresolved_3p"): True}
bad = {f"{a}.{b}": c[a][b] for (a, b), v in want.items() if c[a][b] != v}
if c["bam"] != bam:
    sys.exit(f"run used {c['bam']}, expected {bam}")
if bad:
    sys.exit(f"native 3' handling was ON in the run: {bad}")
def flat(d, p=""):
    o = {}
    for k, v in d.items():
        o.update(flat(v, p + k + ".") if isinstance(v, dict) else {p + k: v})
    return o
a, b = flat(tpl), flat(c)
paths = {"bam", "molecules.barcode_umi_tsv", "molecules.index_path", "output.outdir"}
other = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k) and k not in paths)
if other:
    sys.exit("run config differs from the November no-3' config: "
             + "; ".join(f"{k}: {a.get(k)} -> {b.get(k)}" for k in other))
print(f"run config OK: bam={c['bam']}; all 9 native-3' keys OFF; identical to the November no-3' config apart from paths")
PY
  touch "$FC_OUT/.done"
}

stage_eval() {
  run "$PY_FC" "$PIPE_DIR/eval_no3p_only.py" all --set NO3P_DIR="$FC_OUT" --set BAM="$BAM" \
      --set OUT_DIR="$EVAL_OUT" --set WORKERS="$EVAL_WORKERS" 2>&1 | tee "$PLOGS/eval_no3p.log"
  need "$EVAL_OUT/models_eval_no3p.tsv.gz"
}

stage_filter3() {
  run "$PY_FC" "$FILTER3" all --prefix "$PREFIX" --run-dir "$FC_OUT" --default-dir "$FC_OUT" \
      --eval-dir "$EVAL_OUT" --out-dir "$FILT_OUT" 2>&1 | tee "$PLOGS/3endfilt.log"
  need "$FILT_OUT/end_decisions.tsv.gz" "$FILT_OUT/$PREFIX.3endfilt.gtf" \
       "$FILT_OUT/${PREFIX}.3endfilt_umi_corrected_isoform_matrix.mtx" "$FILT_OUT/SUMMARY.md"
}

stage_hybrid() {
  # the hybrid driver keeps its own state in <pool root>/hybrid_matrix_3endfilt_stagefilt/state and resumes there
  run hybrid_env bash "$HYBRID" all
}

# --------------------------------------------------------------------------- #
status() {
  echo "pool $POOL: $POOL_ROOT"
  local pidf
  pidf=$(ls -t "$LOGS"/driver_*.pid 2>/dev/null | head -1 || true)
  if [[ -n "$pidf" ]] && kill -0 "$(cat "$pidf")" 2>/dev/null; then echo "driver: RUNNING (pid $(cat "$pidf"))"
  else echo "driver: not running"; fi
  for s in "${STAGES[@]}"; do [[ -e "$STATE/$s.done" ]] && echo "  [done] $s" || echo "  [    ] $s"; done
  local dl
  dl=$(ls -t "$LOGS"/driver_*.log 2>/dev/null | head -1 || true)
  [[ -n "$dl" ]] && { echo "--- $dl"; grep -E '=====|ERROR' "$dl" | tail -n 4 || true; echo "--- last lines"; tail -n 3 "$dl"; }
  if [[ -d "$POOL_ROOT/hybrid_matrix_3endfilt_stagefilt" ]]; then
    echo "--- hybrid build"; hybrid_env bash "$HYBRID" status | sed 's/^/  /'
  fi
}

redo_fc() {  # move fc -> hybrid outputs of a finished/failed run aside and clear their markers (index + merge kept)
  [[ -e "$POOL_ROOT/$OWNER" ]] || die "$POOL_ROOT is not a pool root of this script"
  exec 8> "$STATE/driver.lock"; flock -n 8 || die "a driver is running"
  local dest="$POOL_ROOT/superseded_$STAMP" d
  mkdir -p "$dest/pooled" "$dest/logs"
  for d in "$FC_OUT" "$EVAL_OUT" "$FILT_OUT" "$POOLED/flightcollapse_063_dedup_no3p_3endfilt_stagefilt"; do
    [[ -e "$d" ]] && mv "$d" "$dest/pooled/"
  done
  [[ -e "$POOL_ROOT/hybrid_matrix_3endfilt_stagefilt" ]] && mv "$POOL_ROOT/hybrid_matrix_3endfilt_stagefilt" "$dest/"
  for f in fc_dedup_no3p.log eval_no3p.log 3endfilt.log; do [[ -e "$PLOGS/$f" ]] && mv "$PLOGS/$f" "$dest/logs/"; done
  [[ -e "$FC_CFG" ]] && mv "$FC_CFG" "$dest/pooled/"
  rm -f "$STATE"/{fc,eval,filter3,hybrid}.done
  echo "$(date -Is) moved fc..hybrid outputs here; reason: ${REASON:-redo-fc}" > "$dest/README.txt"
  log "moved previous fc -> hybrid outputs to $dest; index + merge kept. Next: bash $SELF $POOL start"
}

start() {
  stage_check
  local pidf
  pidf=$(ls -t "$LOGS"/driver_*.pid 2>/dev/null | head -1 || true)
  if [[ -n "$pidf" ]] && kill -0 "$(cat "$pidf")" 2>/dev/null; then
    die "already running (pid $(cat "$pidf")); see: bash $SELF $POOL status"
  fi
  local lg="$LOGS/driver_$STAMP.log"
  nohup setsid bash "$SELF" "$POOL" all > "$lg" 2>&1 < /dev/null &
  echo $! > "$LOGS/driver_$STAMP.pid"
  echo "started $POOL: pid $!"
  echo "log:    $lg"
  echo "follow: tail -f $lg"
  echo "status: bash $SELF $POOL status"
}

all() {
  trap 'rc=$?; printf "\n===== POOL DRIVER EXIT [%s]: status=%s time=%s =====\n" "$POOL" "$rc" "$(date -Is)"' EXIT
  log "driver $SELF ($(hostname)), pid $$"
  stage_check                     # creates / verifies the pool root (incl. $STATE)
  exec 8> "$STATE/driver.lock"
  flock -n 8 || die "another driver holds $STATE/driver.lock"
  for s in "${STAGES[@]}"; do run_stage "$s"; done
  log "finished -> $POOL_ROOT/hybrid_matrix_3endfilt_stagefilt/SUMMARY.md"
  log "catalogue -> $POOL_ROOT/hybrid_matrix_3endfilt_stagefilt/catalogue/organoids_pooled_3endfilt_stagefilt_gencode_v49_joint.gtf"
}

case "$MODE" in
  check)  stage_check ;;
  start)  start ;;
  status) status ;;
  redo-fc) redo_fc ;;
  all)    all ;;
  index|merge|fc|eval|filter3|hybrid)
          stage_check; exec 8> "$STATE/driver.lock"; flock -n 8 || die "a driver is running"; run_stage "$MODE" ;;
  *) sed -n '2,28p' "$SELF"; exit 1 ;;
esac
