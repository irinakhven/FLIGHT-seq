#!/usr/bin/env bash
# =============================================================================
# Add FLAIR to the report.
#
#   bash 40_add_flair.sh check     # say what it will do, touch nothing
#   bash 40_add_flair.sh           # pigeon on flair, then rebuild every table
#   bash 40_add_flair.sh tables    # skip pigeon, rebuild the tables only
#
# WHY THIS SCRIPT EXISTS AT ALL
#
# FLAIR ran to completion on all three samples back in the main queue -- 227,911
# / 227,184 / 211,273 models, FLAIR 3.0.1 -- and then appeared in nothing. The
# cause was one string: ALL_CALLERS in config.wg.sh never listed it. 30_tables.sh
# builds its working set by intersecting ALL_CALLERS with the callers that have
# models.gtf, so an unlisted caller is dropped in silence, with no missing file
# and no error, three stages before anyone looks at a number. That line is now
# fixed; this script is the rebuild that the fix requires.
#
# WHY THE WHOLE TABLE SET IS REBUILT AND NOT JUST FLAIR'S COLUMN
#
# This is the part worth being careful about. The splice-site grid in
# eval/match/sites.npz is built by pooling EVERY caller's donor and acceptor
# positions genome-wide, sorting them, single-linkage clustering at +/-5 bp and
# snapping each site to its cluster representative. Clusters are a property of
# the pooled set, not of one caller: a FLAIR site sitting between two existing
# clusters can bridge them into one, which moves the representative that the
# other seven callers' chains snap to.
#
# So the grid that exists now is the 7-caller grid, and the threeway/upset/
# compose tables under it were all hashed against it. Adding FLAIR's structures
# to that stale grid would compare chains that were canonicalised two different
# ways -- and it would fail SILENTLY, as a quiet loss of agreement rather than a
# crash. Every number in the artifact has to come from one grid, so `sites` is
# rebuilt first and everything downstream follows it. Nothing here is
# incremental; that is the point.
#
# The rebuilt 7-caller numbers will move slightly from the ones already
# published. That is expected and it is the correct direction: they are now
# measured on the grid that includes every caller in the figure.
#
# WHAT GETS SENT BACK
#
# The tail of this script prints the exact file list. It is the same set as
# before plus threeway.flair.json -- all of it, not just the new file, because
# all of it was recomputed.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"

MODE=${1:-run}
T=flair
OUT=$EVAL/match
PIG=${PIGEON_OUT:-$BENCH/pigeon}

hr() { printf '%s\n' "------------------------------------------------------------"; }

# --- 1. is FLAIR actually there, and does it carry read support? -------------
#
# n_reads decides whether pigeon gets a --fl table. FLAMES writes -1 on every
# transcript because find_isoform does no quantification, which is why FLAMES
# is absent from the read-mass panel and why its rows are identical at every
# read cutoff. If FLAIR does the same, it inherits the same caveat and the
# artifact has to say so; if it carries real counts, it is a full participant.
# Better to learn that here than from a flat line in the figure.
probe() {
  local ok=1 s g n tot fl
  for s in $SAMPLES; do
    g="$RUNS/$s/$T/$ARM/models.gtf"
    if [[ ! -s "$g" ]]; then
      printf '   %-4s  MISSING  %s\n' "$s" "$g"; ok=0; continue
    fi
    read -r n tot fl <<<"$(awk -F'\t' '$3=="transcript"{
        t++
        if (match($9, /n_reads "[^"]*"/)) {
          v = substr($9, RSTART+9, RLENGTH-10)
          if (v+0 > 0) good++
          else if (v == "-1") neg++
        }
      } END { printf "%d %d %d", good+0, t+0, neg+0 }' "$g")"
    printf '   %-4s  %9d models   %9d with n_reads>0   %9d at -1\n' "$s" "$tot" "$n" "$fl"
    (( n > 0 )) || echo "          ^ no usable read counts: FLAIR will be classified without --fl,"
    (( n > 0 )) || echo "            and will carry the same caveat as FLAMES in the figure."
  done
  return $(( ! ok ))
}

hr
echo "FLAIR -> report   (bench: $BENCH, arm: $ARM, samples: $SAMPLES)"
hr
echo "ALL_CALLERS now:"
echo "   $ALL_CALLERS"
case " $ALL_CALLERS " in
  *" $T "*) ;;
  *) die "config.wg.sh still does not list '$T' -- the edit did not take" ;;
esac
echo
echo "FLAIR output:"
probe || die "flair is missing models.gtf for at least one sample; nothing to add"
echo

if [[ "$MODE" == check ]]; then
  echo "WOULD RUN:"
  echo "   bash $HERE/10_pigeon_all.sh $T        # classify flair, 3 samples"
  echo "   bash $HERE/30_tables.sh               # sites -> threeway -> upset -> compose"
  echo
  echo "and would rewrite, for all EIGHT callers:"
  echo "   $OUT/sites.{npz,json}"
  echo "   $OUT/threeway.<caller>.json   x8"
  echo "   $OUT/upset.<sample>.json"
  echo "   $EVAL/composition.json"
  hr
  exit 0
fi

# --- 2. pigeon, flair only ---------------------------------------------------
if [[ "$MODE" != tables ]]; then
  hr; echo "pigeon classify: $T"; hr
  bash "$HERE/10_pigeon_all.sh" "$T" || die "pigeon failed for $T"
  for s in $SAMPLES; do
    c=$(ls "$PIG/$s/$T"/*classification.txt 2>/dev/null | head -1)
    if [[ -s "$c" ]]; then
      printf '   %-4s  %9d classified rows\n' "$s" "$(( $(wc -l <"$c") - 1 ))"
    else
      warn "$s: no classification.txt under $PIG/$s/$T -- composition will show flair as Other"
    fi
  done
  echo
fi

# --- 3. every table, on one grid --------------------------------------------
hr; echo "rebuilding all tables on the 8-caller site grid"; hr
bash "$HERE/30_tables.sh" || die "30_tables.sh failed"

# --- 4. what to send back ----------------------------------------------------
hr; echo "send these back"; hr
ls -1 "$OUT"/sites.json "$OUT"/threeway.*.json "$OUT"/upset.*.json \
      "$EVAL"/composition.json 2>/dev/null | while read -r f; do
  printf '   %10s  %s\n' "$(du -h "$f" | cut -f1)" "$f"
done
echo
echo "sanity: threeway files present = $(ls -1 "$OUT"/threeway.*.json 2>/dev/null | wc -l)  (expect 8)"
[[ -s "$OUT/threeway.$T.json" ]] \
  && echo "        threeway.$T.json OK" \
  || echo "        threeway.$T.json MISSING -- check the 30_tables.sh log above"
hr
