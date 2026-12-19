#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# =============================================================================
# pigeon classify, for every caller.
#
#   bash 10_pigeon_all.sh                     # everything not already done
#   bash 10_pigeon_all.sh flightcollapse      # one caller, all samples
#   CALLER=bambu SAMPLE=kin bash 10_pigeon_all.sh
#   bash 10_pigeon_all.sh check               # say what it would do
#
# WHY ONE CLASSIFIER FOR ALL OF THEM
#
# The composition figure puts eight callers' models in one stacked bar, so the
# CLASS has to mean the same thing in every bar. flightcollapse emits its own
# structural_category and so does IsoQuant; using each caller's own labels
# would make the bars incomparable by construction. pigeon is the reference
# SQANTI3 implementation and it is what the isoseq arm was already classified
# with, so running it over everyone puts every bar on one rule.
#
# WHAT IT NEEDS FROM EACH CALLER, AND WHERE THAT COMES FROM
#
# pigeon classify wants a sorted GFF and a --fl table of per-isoform read
# support. Only some callers ship one, and they disagree about the file name
# and the column. So the --fl table is SYNTHESISED from the normalised
# models.gtf instead: normalize_gtf.py guarantees n_reads on every transcript
# row for every caller, which is the one support number that means the same
# thing across the whole tree. FLAMES is the exception -- find_isoform does no
# quantification, so its n_reads is -1 and it is classified without --fl.
#
# isoseq and isoseq_pigeon are SKIPPED: the previous whole-genome run already
# classified the collapsed GFF those arms come from, and the pigeon directory
# is linked into this tree. Re-running would cost ~40 min per sample to
# reproduce a file we have.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"

REF_SORTED=${PIGEON_GTF:-${FLIGHTSEQ_DATA}/references/gencode.v44.annotation.sorted.gtf}
GENOME=${PIGEON_GENOME:-$C_FASTA}
OUTROOT=${PIGEON_OUT:-$BENCH/pigeon}
FIX=${FIX_BOUNDS:-$HERE/lib/fix_gtf_bounds.py}
SKIP=${PIGEON_SKIP:-"isoseq isoseq_pigeon"}
PAR=${PIGEON_PAR:-3}

ARGS=("$@")
STAGE=all
[[ "${1:-}" == "check" ]] && { STAGE=check; ARGS=(); }
CALLERS=${CALLER:-${ARGS[*]:-$ALL_CALLERS}}
SAMPLES_WANT=${SAMPLE:-$SAMPLES}

# BEFORE anything redirects into it. The per-job logs are opened by the PARENT
# shell when the job is backgrounded, so `mkdir -p` inside one() is too late --
# every one of the 15 jobs died on "No such file or directory" without ever
# starting pigeon.
mkdir -p "$OUTROOT"

use_env "${PIGEON_ENV:-$PREP_ENV}"
command -v pigeon >/dev/null 2>&1 || die "pigeon is not on PATH in ${PIGEON_ENV:-$PREP_ENV}"
[[ -s "$REF_SORTED" ]] || die "no pigeon-sorted annotation at $REF_SORTED"
[[ -s "$GENOME" ]] || die "no genome at $GENOME"
[[ -s "$FIX" ]] || warn "no fix_gtf_bounds.py at $FIX -- a prepare failure will not be repairable"

say "pigeon classify"
echo "   reference : $REF_SORTED"
echo "   genome    : $GENOME"
echo "   out       : $OUTROOT"
echo "   callers   : $CALLERS"
echo "   skipping  : $SKIP  (already classified in the previous run)"

# Both isoseq arms come out of ONE `pigeon classify` on the collapsed GFF: the
# plain *_classification.txt covers every collapse model (the isoseq arm) and
# the filtered_lite table is the subset that survived (the isoseq_pigeon arm).
# Only the isoseq_pigeon run directory has the pigeon/ link, so the isoseq arm
# has to be told where to look rather than being reported as missing.
alias_of() { case "$1" in isoseq) echo isoseq_pigeon ;; *) echo "$1" ;; esac; }

todo=()
for t in $CALLERS; do
  case " $SKIP " in *" $t "*)
    for s in $SAMPLES_WANT; do
      link=$RUNS/$s/$t/$ARM/pigeon
      [[ -e "$link" ]] || link=$RUNS/$s/$(alias_of "$t")/$ARM/pigeon
      if [[ -e "$link" ]]; then
        printf '   %-16s %-4s [have] %s\n' "$t" "$s" \
          "$(ls -1 "$link"/*_classification.txt 2>/dev/null | head -1 | xargs -r basename)"
      else
        warn "$t/$s: in the skip list but no classification found at $link"
      fi
    done
    continue ;;
  esac
  for s in $SAMPLES_WANT; do
    g=$RUNS/$s/$t/$ARM/models.gtf
    o=$OUTROOT/$s/$t
    if [[ ! -s "$g" ]]; then warn "$t/$s: no models.gtf"; continue; fi
    if [[ -s "$o/$t.done" ]]; then
      printf '   %-16s %-4s [have] %s\n' "$t" "$s" "$(ls -1 "$o"/*_classification.txt 2>/dev/null | head -1 | xargs -r basename)"
      continue
    fi
    todo+=("$t:$s")
    printf '   %-16s %-4s queued   %s models\n' "$t" "$s" "$(ntx "$g")"
  done
done

if [[ "$STAGE" == "check" ]]; then
  echo
  say "${#todo[@]} (caller, sample) pairs would run, $PAR at a time"
  exit 0
fi
(( ${#todo[@]} )) || { say "nothing to do"; exit 0; }

one() {
  local t=${1%%:*} s=${1##*:}
  local g=$RUNS/$s/$t/$ARM/models.gtf
  local o=$OUTROOT/$s/$t
  local p; p=$(_prefix "$s")
  mkdir -p "$o"

  # Work on a COPY. pigeon prepare writes its sorted GFF and .pgi next to the
  # input, and runs/ must stay exactly as each caller left it.
  local gff=$o/$t.gff
  [[ -s "$gff" ]] || cp -f "$g" "$gff"

  # --fl from the models themselves. One column pair for every caller, taken
  # from the attribute normalize_gtf.py guarantees, so "support" means one
  # thing across the table. n_reads -1 (FLAMES) is dropped rather than written
  # as 0: absent and zero are different claims and pigeon would treat the
  # second as a real measurement.
  local fl=$o/$t.flnc_count.txt
  if [[ ! -s "$fl" ]]; then
    { echo -e "id\tcount_fl"
      awk -F'\t' '$3=="transcript" {
            tid=""; n="";
            if (match($9, /transcript_id "[^"]*"/)) { tid=substr($9,RSTART+15,RLENGTH-16) }
            if (match($9, /n_reads "[^"]*"/))       { n=substr($9,RSTART+9,RLENGTH-10) }
            if (tid != "" && n != "" && n+0 >= 0) print tid "\t" n+0
          }' "$gff"
    } > "$fl.partial" && mv -f "$fl.partial" "$fl"
  fi
  local nfl; nfl=$(( $(wc -l < "$fl") - 1 ))
  local flargs=()
  if (( nfl > 0 )); then flargs=(--fl "$fl")
  else echo "   [$t/$s] no usable n_reads -- classifying without --fl" >&2; fi

  if ! pigeon prepare "$gff" > "$o/prepare.log" 2>&1; then
    echo "   [$t/$s] prepare failed; repairing transcript bounds" >&2
    tail -3 "$o/prepare.log" | sed 's/^/     /' >&2
    [[ -s "$FIX" ]] || { echo "   [$t/$s] need $FIX" >&2; return 1; }
    "$PYBIN" "$FIX" "$gff" "$gff.fixed" >> "$o/prepare.log" 2>&1 || return 1
    mv -f "$gff.fixed" "$gff"
    pigeon prepare "$gff" >> "$o/prepare.log" 2>&1 || {
      echo "   [$t/$s] prepare still failing -- see $o/prepare.log" >&2; return 1; }
  fi

  pigeon classify "$o/$t.sorted.gff" "$REF_SORTED" "$GENOME" \
      "${flargs[@]}" -o "$p.$t" -d "$o" > "$o/classify.log" 2>&1 || {
    echo "   [$t/$s] classify failed -- see $o/classify.log" >&2; return 1; }

  local cls; cls=$(ls -1 "$o"/*_classification.txt 2>/dev/null | head -1)
  [[ -s "$cls" ]] || { echo "   [$t/$s] no classification written" >&2; return 1; }

  # filter is run for the isoseq_pigeon-style arm only; for everyone else the
  # classification alone is what the composition figure reads. Running filter
  # on a caller that already filters would be a second, different filter.
  if [[ "${PIGEON_FILTER:-0}" == "1" ]]; then
    pigeon filter "$cls" --isoforms "$o/$t.sorted.gff" > "$o/filter.log" 2>&1 || true
  fi

  # the GFF copies are large and nothing downstream reads them again
  rm -f "$o/$t.gff" "$o/$t.sorted.gff.pgi"
  touch "$o/$t.done"
  echo "   [$t/$s] done -> $(basename "$cls")"
}

say "running ${#todo[@]} jobs, $PAR at a time"
pids=()
for job in "${todo[@]}"; do
  one "$job" > "$OUTROOT/.$(tr ':' '_' <<<"$job").log" 2>&1 &
  pids+=($!)
  while (( $(jobs -rp | wc -l) >= PAR )); do sleep 5; done
done
rc=0
for pid in "${pids[@]:-}"; do [[ -n "$pid" ]] && { wait "$pid" || rc=1; }; done
for job in "${todo[@]}"; do
  f=$OUTROOT/.$(tr ':' '_' <<<"$job").log
  [[ -s "$f" ]] && cat "$f"
done

echo
say "classifications under $OUTROOT/<sample>/<caller>/"
(( rc )) && die "at least one job failed -- read the logs named above"
echo "   next:  bash 30_threeway.sh"
exit 0
