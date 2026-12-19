#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# COPY OF wg_models/run_wg.sh, byte-identical below this header.
#
# It is a copy and not a symlink because the scheduler resolves its own
# directory and sources `config.wg.sh` from beside itself -- which is how the
# same file drives two trees with two sample tables and no edits. If you change
# the scheduler, change it in wg_models and copy it here again; the two must
# not drift, because "the runs differ" would then have two possible causes.
# ---------------------------------------------------------------------------
# =============================================================================
# Whole-genome model calling for five callers x three samples, in parallel.
#
#   bash run_wg.sh check      what is installed, what inputs exist, disk
#   bash run_wg.sh start      launch detached
#   bash run_wg.sh status
#   bash run_wg.sh tail
#   bash run_wg.sh stop
#
#   TOOLS=isoquant SAMPLES=kin bash run_wg.sh start
#   TOTAL_CORES=12 bash run_wg.sh start
#
# HOW THE PARALLELISM WORKS
#
# The five callers want very different amounts of CPU -- isoseq just normalizes
# a GFF that already exists, IsoQuant will run for the better part of a day --
# so "N jobs at a time" is the wrong control. Instead each job declares how many
# cores it wants (cores_for in config.wg.sh) and the scheduler spends a budget
# of TOTAL_CORES against those declarations, using a token FIFO as a weighted
# semaphore. Tokens are taken in the PARENT before the job forks, so the machine
# is never oversubscribed by a race between two launches.
#
# Jobs are ordered cheapest-first. IsoQuant last is deliberate: everything else
# finishes and hands its cores back, so IsoQuant ends up running three samples
# against a nearly empty machine rather than fighting four other tools.
#
# NO MASKING HERE. Every annotation-aware caller gets the full GENCODE GTF, and
# the output is the GTF each caller produces for the whole genome -- which is
# what the isoform x cell matrices need. Nothing is scored; use chr1_bench for
# that.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"

JOBDIR=$BENCH/logs
PIDFILE=$JOBDIR/run.pid
QLOG=$JOBDIR/run.log
mkdir -p "$JOBDIR"
alive() { [[ -s "$PIDFILE" ]] && kill -0 "$(cat "$PIDFILE")" 2>/dev/null; }

joblist() {   # cost \t tool \t sample, cheapest first, skipping finished work
  local t s
  for t in $TOOLS; do for s in $SAMPLES; do
    [[ -s "$RUNS/$s/$t/$ARM/models.gtf" ]] && continue
    printf '%d\t%s\t%s\n' "$(cost_of "$t")" "$t" "$s"
  done; done
}

# ---------------------------------------------------------------- the worker
if [[ "${1:-}" == "__worker" ]]; then
  echo "whole-genome run started $(date -Is)"
  echo "  tools='$TOOLS'  samples='$SAMPLES'  budget=${TOTAL_CORES} cores"
  echo "  annotation: $C_GTF"
  echo "  genome:     $C_FASTA"

  # weighted semaphore: TOTAL_CORES tokens in a FIFO
  fifo=$(mktemp -u); mkfifo "$fifo"; exec 9<>"$fifo"; rm -f "$fifo"
  for ((i = 0; i < TOTAL_CORES; i++)); do printf '.' >&9; done
  acquire() { local n=$1 i; for ((i = 0; i < n; i++)); do read -r -N1 -u9; done; }
  release() { local n=$1 i; for ((i = 0; i < n; i++)); do printf '.' >&9; done; }

  # A SECOND semaphore, per tool, because cores are not the only scarce thing.
  # bambu is memory-bound: two whole-genome instances fit the core budget and
  # then one gets OOM-killed two hours in. Each tool gets its own token FIFO
  # holding max_par_for tokens; a job takes a tool token first, then cores.
  declare -A TOOLFD
  tool_sem() {
    local t=$1 f fd i n
    [[ -n "${TOOLFD[$t]:-}" ]] && return 0
    n=$(max_par_for "$t")
    f=$(mktemp -u); mkfifo "$f"; exec {fd}<>"$f"; rm -f "$f"
    TOOLFD[$t]=$fd
    for ((i = 0; i < n; i++)); do printf '.' >&"$fd"; done
  }
  tool_take() { tool_sem "$1"; read -r -N1 -u "${TOOLFD[$1]}"; }
  tool_give() { printf '.' >&"${TOOLFD[$1]}"; }

  # the shared runner from chr1_bench; HERE must point there so it finds
  # tools.d/ and lib/ -- this is the whole reason the adapters are not copied
  HERE=$SRC
  . "$SRC/lib/run_one.sh"

  while IFS=$'\t' read -r _ t s; do
    n=$(cores_for "$t")
    (( n > TOTAL_CORES )) && n=$TOTAL_CORES
    # tool slot BEFORE cores: taking cores first and then blocking on the tool
    # slot would hold cores idle while waiting, which is a deadlock in slow motion
    tool_take "$t"
    acquire "$n"
    log=$JOBDIR/${t}.${s}.log
    echo "[$(date +%H:%M)] START $t $s  (${n} cores)  -> $(basename "$log")"
    (
      start=$SECONDS
      # THREADS is what every adapter passes to its tool
      if THREADS="$n" FLAMES_CONFIRMED=1 ISOSCELES_CONFIRMED=1 bash -c '
          set -uo pipefail
          . "$1/config.wg.sh"
          HERE=$SRC
          . "$SRC/lib/run_one.sh"
          THREADS=$4
          run_tool "$2" "$3" "$ARM" "$C_GTF"
        ' _ "$HERE_WG" "$t" "$s" "$n" > "$log" 2>&1; then
        g=$RUNS/$s/$t/$ARM/models.gtf
        echo "[$(date +%H:%M)] DONE  $t $s  ($(( (SECONDS-start)/60 ))m, $(ntx "$g") models)"
      else
        echo "[$(date +%H:%M)] FAIL  $t $s  ($(( (SECONDS-start)/60 ))m) -- see $log"
      fi
      release "$n"
      tool_give "$t"
    ) &
    sleep 1
  done < <(joblist)

  wait
  echo "whole-genome run finished $(date -Is)"
  rm -f "$PIDFILE"
  exit 0
fi

# ---------------------------------------------------------------- front end
case "${1:-status}" in

check)
  say "inputs"
  printf '   %-14s %s\n' annotation "$C_GTF"
  printf '   %-14s %s\n' genome "$C_FASTA"
  [[ -s "$C_GTF"   ]] || warn "annotation missing"
  [[ -s "$C_FASTA" ]] || warn "genome FASTA missing"
  for s in $SAMPLES; do
    for f in bam umi iso isocnt; do
      p=$(sample_field "$s" "$f")
      if [[ -s "$p" ]]; then printf '   %-6s %-7s ok   %s\n' "$s" "$f" "$p"
      else printf '   %-6s %-7s MISSING %s\n' "$s" "$f" "$p"; fi
    done
  done
  say "short-read SJ tables"
  mapfile -t sj < <(sj_tables)
  if (( ${#sj[@]} )); then printf '   %s\n' "${sj[@]}"
  else warn "none found under $SJ_ROOT -- flightcollapse would run WITHOUT short
  reads, which is a different tool. Fix SJ_ROOT/SJ_LIBS or set FC_SHORT_READS=0
  deliberately."; fi
  say "tools"
  HERE=$SRC; . "$SRC/lib/run_one.sh"
  for t in $TOOLS; do
    [[ -f "$SRC/tools.d/$t.sh" ]] || { printf '   %-16s no adapter\n' "$t"; continue; }
    ( unset -f tool_available tool_run 2>/dev/null
      . "$SRC/tools.d/$t.sh"
      SAMPLE=${SAMPLES%% *}; CONTIG=""
      if v=$(tool_available 2>/dev/null); then printf '   %-16s %s\n' "$t" "$v"
      else printf '   %-16s NOT AVAILABLE (env %s)\n' "$t" "${TOOL_ENV:-none}"; fi )
  done
  say "plan"
  n=$(joblist | wc -l)
  joblist | while IFS=$'\t' read -r _ t s; do
    printf '   %-16s %-5s %2s cores\n' "$t" "$s" "$(cores_for "$t")"; done
  printf '   %d job(s), budget %d cores\n' "$n" "$TOTAL_CORES"
  say "disk"
  df -h "$BENCH" | tail -1 | awk '{printf "   %s free of %s on %s\n",$4,$2,$6}'
  avail=$(df -BG --output=avail "$BENCH" 2>/dev/null | tail -1 | tr -dc '0-9')
  (( ${avail:-999} >= 300 )) || warn "only ${avail}G free. Whole-genome isoseq and
  IsoQuant outputs run to tens of GB per sample; 300G+ is the safe figure."
  ;;

start)
  alive && die "already running (pid $(cat "$PIDFILE"))"
  [[ -s "$C_GTF" && -s "$C_FASTA" ]] || die "annotation or genome missing -- run: bash $0 check"
  n=$(joblist | wc -l)
  (( n )) || die "nothing to do -- every models.gtf already exists under $RUNS"
  setsid nohup env TOOLS="$TOOLS" SAMPLES="$SAMPLES" TOTAL_CORES="$TOTAL_CORES" \
    bash "$HERE/run_wg.sh" __worker >> "$QLOG" 2>&1 &
  echo $! > "$PIDFILE"; sleep 1
  say "started (pid $(cat "$PIDFILE")) -- $n job(s), ${TOTAL_CORES}-core budget"
  echo "   log: $QLOG"
  echo "   detached; closing this terminal will not stop it"
  ;;

status)
  alive && say "RUNNING (pid $(cat "$PIDFILE"), up $(ps -o etime= -p "$(cat "$PIDFILE")" | tr -d ' '))" \
         || say "not running"
  [[ -s "$QLOG" ]] && { echo; tail -20 "$QLOG"; }
  echo; say "outputs"
  for t in $TOOLS; do for s in $SAMPLES; do
    g=$RUNS/$s/$t/$ARM/models.gtf
    if [[ -s "$g" ]]; then
      printf '   %-16s %-5s OK      %9s models  %s\n' "$t" "$s" "$(ntx "$g")" \
             "$(du -h "$g" | cut -f1)"
    else
      l=$JOBDIR/${t}.${s}.log
      if [[ -f "$l" ]]; then
        printf '   %-16s %-5s %-7s %s\n' "$t" "$s" \
          "$(alive && echo running || echo stopped)" "$(tail -1 "$l" | cut -c1-58)"
      else printf '   %-16s %-5s pending\n' "$t" "$s"; fi
    fi
  done; done
  ;;

prep-fastq)
  # FLAMES takes reads, not an alignment. At whole-genome scale that is a large
  # file and then FLAMES keeps a DECOMPRESSED copy per sample, so this is an
  # explicit step rather than something a tool run does to you by surprise.
  need_gb=0
  for s in $SAMPLES; do [[ -s "$(c_fq "$s")" ]] || need_gb=$((need_gb + 70)); done
  avail=$(df -BG --output=avail "$WORK" 2>/dev/null | tail -1 | tr -dc '0-9')
  say "whole-genome FASTQ for FLAMES"
  echo "   each sample: ~15-20G compressed here, plus ~50G decompressed in"
  echo "   work/flames_reads/<sample>/ while FLAMES runs (safe to delete after)"
  printf '   need roughly %dG, have %sG\n' "$need_gb" "${avail:-?}"
  (( ${avail:-0} >= need_gb )) || warn "that is tight; build one sample at a time
  with SAMPLES=kin, and delete work/flames_reads/<sample> when its arms finish"
  use_env "$PREP_ENV"
  need samtools
  for s in $SAMPLES; do
    fq=$(c_fq "$s"); bam=$(sample_field "$s" bam)
    if [[ -s "$fq" ]]; then printf '   %-6s [have] %s\n' "$s" "$fq"; continue; fi
    [[ -s "$bam" ]] || { warn "$s: no BAM at $bam"; continue; }
    printf '   %-6s exporting from %s\n' "$s" "$(basename "$bam")"
    if samtools fastq -@ "$TOTAL_CORES" -n "$bam" 2>/dev/null | gzip -c > "$fq.tmp"; then
      mv "$fq.tmp" "$fq"
      printf '   %-6s done  %s\n' "$s" "$(du -h "$fq" | cut -f1)"
    else
      rm -f "$fq.tmp"; warn "$s: samtools fastq failed"
    fi
  done
  ;;

tail) tail -f "${2:-$QLOG}" ;;

stop)
  alive || die "not running"
  p=$(cat "$PIDFILE"); kill -TERM -"$p" 2>/dev/null || kill -TERM "$p" 2>/dev/null
  sleep 2; kill -KILL -"$p" 2>/dev/null || true; rm -f "$PIDFILE"
  say "stopped. Partial models.gtf files may exist; delete any whose job said FAIL
  before restarting, because a non-empty file is treated as finished work."
  ;;

*) die "usage: $0 {check|prep-fastq|start|status|tail|stop}" ;;
esac
