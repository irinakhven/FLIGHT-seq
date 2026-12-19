#!/usr/bin/env bash
# =============================================================================
# Everything the artifact reads: structure matching, reproducibility, UpSet,
# composition.
#
#   bash 30_tables.sh              # all of it
#   bash 30_tables.sh sites        # the canonical splice-site grid, once
#   bash 30_tables.sh threeway     # per-caller reproducibility across kin/hm/nd
#   bash 30_tables.sh upset        # cross-caller agreement, one sample
#   bash 30_tables.sh compose      # class composition from the pigeon tables
#
# ORDER MATTERS. `sites` builds the coordinate system every later stage hashes
# against; running threeway against a stale grid would compare structures that
# were canonicalised differently, which fails silently by reporting less
# agreement than there is.
#
# WHAT EACH STAGE PRODUCES
#
#   eval/match/sites.{npz,json}        the splice-site grid + how tight it is
#   eval/match/threeway.<caller>.json  Venn regions over the reads x barcodes
#                                      grid, per caller
#   eval/match/upset.<sample>.json     which subset of callers found each
#                                      structure, per threshold
#   eval/composition.json              models and read mass by pigeon class
#
# A NOTE ON THE SECOND AXIS
#
# It is labelled BARCODES, not cells. The cells pass found ~365,000 distinct
# barcodes per library against ~3,000 loaded cells, so most of them are ambient
# or error. "Seen in >= 100 barcodes" is a breadth-of-detection statistic and
# reads as one; it is not a claim about how many cells express the transcript.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"

STAGE=${1:-all}
OUT=$EVAL/match
CELLS=$WORK/cells
PIG=${PIGEON_OUT:-$BENCH/pigeon}
FUZZY=${FUZZY:-5}
MAX3P=${MAX_3P:-100}
R_THR=${READ_THRESHOLDS:-"0 1 2 5 10 20 50 100 1000"}
C_THR=${CELL_THRESHOLDS:-"0 1 2 5 10 20 50 100 1000"}
UPSET_SAMPLE=${UPSET_SAMPLE:-${SAMPLES%% *}}

PREFIXES=""
for s in $SAMPLES; do PREFIXES="$PREFIXES $(_prefix "$s")"; done

# Only the callers that actually have output, so a missing arm is a shorter
# table rather than a crash three stages later.
HAVE=""
for t in $ALL_CALLERS; do
  ok=1
  for s in $SAMPLES; do [[ -s "$RUNS/$s/$t/$ARM/models.gtf" ]] || ok=0; done
  (( ok )) && HAVE="$HAVE $t"
done
HAVE=${HAVE# }
[[ -n "$HAVE" ]] || die "no caller has models.gtf for all of: $SAMPLES"

"$PYBIN" -c 'import numpy' 2>/dev/null || die "numpy is not importable by $PYBIN"
mkdir -p "$OUT"

S=("$HERE/lib/structures.py")
common=(--out "$OUT" --runs "$RUNS" --cells "$CELLS" --arm "$ARM"
        --samples $SAMPLES --prefixes $PREFIXES --contigs "$PRIMARY_CONTIGS"
        --fuzzy "$FUZZY" --max-3p "$MAX3P"
        --read-thresholds $R_THR --cell-thresholds $C_THR)

do_sites() {
  say "canonical splice-site grid  (fuzzy=$FUZZY bp)"
  echo "   callers: $HAVE"
  [[ -d "$CELLS" ]] || warn "no $CELLS -- barcodes will be zero everywhere; run 20_cells.sh"
  "$PYBIN" "${S[@]}" sites "${common[@]}" --callers $HAVE || die "sites failed"
}

do_threeway() {
  [[ -s "$OUT/sites.npz" ]] || die "no site grid -- run: bash $0 sites"
  local t
  for t in $HAVE; do
    say "three-way: $t"
    "$PYBIN" "${S[@]}" threeway "${common[@]}" --caller "$t" \
      || warn "$t: threeway failed"
  done
}

do_upset() {
  [[ -s "$OUT/sites.npz" ]] || die "no site grid -- run: bash $0 sites"
  say "upset: $UPSET_SAMPLE across $HAVE"
  "$PYBIN" "${S[@]}" upset "${common[@]}" --sample "$UPSET_SAMPLE" --callers $HAVE \
    || die "upset failed"
}

do_compose() {
  say "composition by pigeon class"
  "$PYBIN" "$HERE/lib/compose.py" --runs "$RUNS" --pigeon "$PIG" \
      --out "$EVAL/composition.json" --arm "$ARM" \
      --samples $SAMPLES --callers $HAVE || die "compose failed"
}

case "$STAGE" in
  sites)    do_sites ;;
  threeway) do_threeway ;;
  upset)    do_upset ;;
  compose)  do_compose ;;
  all)      do_sites; do_threeway; do_upset; do_compose ;;
  *)        die "unknown stage '$STAGE' (sites|threeway|upset|compose|all)" ;;
esac

echo
say "tables under $EVAL"
ls -1 "$OUT"/*.json "$EVAL"/composition.json 2>/dev/null | sed 's/^/   /'
echo
echo "Send me these and I will build the artifact:"
echo "   $OUT/threeway.*.json   $OUT/upset.*.json   $OUT/sites.json"
echo "   $EVAL/composition.json"
