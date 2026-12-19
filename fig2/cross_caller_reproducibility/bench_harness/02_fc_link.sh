#!/usr/bin/env bash
# =============================================================================
# Put the existing flightcollapse 0.5.1 output into the benchmark's shape.
#
#   bash 02_fc_link.sh
#
# WHY NORMALISE RATHER THAN SYMLINK
#
# Every later stage reads runs/<sample>/<tool>/<arm>/models.gtf and expects one
# attribute contract: transcript_id, gene_id and n_reads on the transcript row
# AND on every exon row. flightcollapse's own GTF is close but not identical,
# and normalize_gtf.py is the single place that reconciles the seven callers'
# conventions -- putting flightcollapse through it too is what makes "the same
# code counted all of them" true rather than nearly true.
#
# It also carries `category` through, which is flightcollapse's own 14-class
# label. The composition figure uses pigeon's labels for every caller including
# this one, so the native label is kept beside it, not instead of it.
#
# WHY flightcollapse IS NOT AN ADAPTER IN THIS TREE
#
# Because then run_wg.sh could re-run it. The 0.5.1 result took hours per
# sample and is the thing being evaluated; a harness that can silently
# recompute it with whatever version chr1_bench/tools.d happens to point at is
# a harness that can quietly answer a different question.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"
. "$SRC/lib/run_one.sh"

TOOL=${FC_TOOL_NAME:-flightcollapse}
WANT=${*:-$SAMPLES}

say "flightcollapse 0.5.1 -> $RUNS/<sample>/$TOOL/$ARM/models.gtf"

for s in $WANT; do
  p=$(_prefix "$s")
  d=$(fc050_dir "$s")
  src=$d/$p.gtf
  out=$RUNS/$s/$TOOL/$ARM
  [[ -s "$src" ]] || die "$s: no 0.5.1 GTF at $src"
  mkdir -p "$out"

  if [[ -s "$out/models.gtf" && "$out/models.gtf" -nt "$src" ]]; then
    say "$s: [have] $(ntx "$out/models.gtf") models"
    status_set "$TOOL" "$s" "$ARM" OK "$(ntx "$out/models.gtf")" cached "flightcollapse 0.5.1"
    continue
  fi

  say "$s: normalising $(ntx "$src") models"
  # No --counts: flightcollapse writes n_reads on its own transcript rows and
  # normalize_gtf.py picks it up from SELF_COUNT. Passing abundance.txt as well
  # would silently override the caller's own number with a differently-derived
  # one, which is exactly the kind of substitution that makes a support
  # threshold mean two things in one table.
  "$PYBIN" "$SRC/lib/normalize_gtf.py" -i "$src" -o "$out/models.gtf.partial" \
      --tool "$TOOL" || die "$s: normalize_gtf.py failed"
  mv -f "$out/models.gtf.partial" "$out/models.gtf"

  # keep the per-model table beside it: the composition figure wants
  # structural_category and n_molecules, and re-deriving them is not free
  for f in "$p.models.tsv" "$p.flnc_count.txt" "$p.abundance.txt"; do
    [[ -s "$d/$f" ]] && ln -sf "$d/$f" "$out/${f#"$p."}" 2>/dev/null || true
  done

  n=$(ntx "$out/models.gtf")
  say "$s: $n models -> $out/models.gtf"
  status_set "$TOOL" "$s" "$ARM" OK "$n" linked "flightcollapse 0.5.1"
done

echo
printf '%-18s %-6s %-9s %8s\n' TOOL SAMPLE STATUS MODELS
awk -F'\t' -v t="$TOOL" '$1==t {printf "%-18s %-6s %-9s %8s\n",$1,$2,$4,$5}' "$RUNS/status.tsv"
