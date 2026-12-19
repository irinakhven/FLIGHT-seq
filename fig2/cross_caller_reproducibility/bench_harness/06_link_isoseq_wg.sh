#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# =============================================================================
# Bring the existing wg_models isoseq results into this tree.
#
#   bash 06_link_isoseq_wg.sh
#   bash 06_link_isoseq_wg.sh kin
#   WG_ROOT=data/flightcollapse_dev/wg_models bash 06_link_isoseq_wg.sh
#
# WHY THESE ARE NOT RE-RUN
#
# `isoseq collapse` returns zero models from the minimap2_junc alignment. Four
# explanations were tested and all four are dead (pbbam provenance, the 3'
# adapter coverage gate, the bare @RG, the ~30 missing PacBio tags -- stripping
# a working pbmm2 slice to minimap2's exact tag set still produced models). The
# arm therefore has to come from a pbmm2 alignment, and a complete one already
# exists from the previous whole-genome run, so re-computing it would buy
# nothing but six hours.
#
# WHAT THAT COSTS, WHICH IS MORE THAN THE pbmm2 RERUN WOULD HAVE
#
# These GTFs differ from every other arm in TWO ways at once, not one:
#
#   aligner   pbmm2, without minimap2's --junc-bed short-read splice hints
#   molecules the OLD dedup selection, not the flightcollapse 0.5.1 one
#
# 05_isoseq_pbmm2.sh would have held the molecules constant and left only the
# aligner free. Reusing these does not, so no difference between the isoseq
# arms and the rest can be attributed to the caller alone.
#
# WHERE THAT MATTERS AND WHERE IT DOES NOT
#
#   reproducibility across kin/hm/nd   OK. It is a WITHIN-caller measure: all
#       three isoseq libraries were processed identically to each other, and
#       the percentage is of isoseq's own structure total. A caller is not
#       penalised here for emitting more models, only for emitting different
#       ones each time.
#   composition bars, cross-caller Venn/UpSet, model counts   CONFOUNDED. These
#       compare callers to each other directly, and two inputs differ. Say so
#       on the figure, not only in the methods.
#
# The provenance file this writes is the durable record of that. Read it before
# quoting any cross-caller isoseq number.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"
. "$SRC/lib/run_one.sh"

WG_ROOT=${WG_ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/wg_models}
WG_ARM=${WG_ARM:-full}
LINK_TOOLS=${LINK_TOOLS:-"isoseq isoseq_pigeon"}
WANT=${*:-$SAMPLES}

say "linking $LINK_TOOLS from $WG_ROOT"
[[ -d "$WG_ROOT/runs" ]] || die "no runs/ under $WG_ROOT"

rc=0
for t in $LINK_TOOLS; do
  for s in $WANT; do
    src=$WG_ROOT/runs/$s/$t/$WG_ARM/models.gtf
    out=$RUNS/$s/$t/$ARM
    if [[ ! -s "$src" ]]; then
      warn "$t/$s: nothing at $src"; rc=1; continue
    fi
    mkdir -p "$out"
    # Symlink, not copy: these are 1.5-2.2 GB each and nothing here rewrites
    # them. A copy would also make it possible for the two trees to drift
    # apart without anyone noticing which one a figure was built from.
    if [[ -e "$out/models.gtf" && ! -L "$out/models.gtf" ]]; then
      warn "$t/$s: $out/models.gtf is a real file, not a link -- leaving it alone"
      rc=1; continue
    fi
    ln -sfn "$src" "$out/models.gtf"
    n=$(ntx "$out/models.gtf")
    printf '   %-16s %-4s %10s models  ->  %s\n' "$t" "$s" "$n" "$src"
    status_set "$t" "$s" "$ARM" OK "$n" linked "wg_models (pbmm2, old dedup)"

    # pigeon already classified this arm during the old run. Keeping the link
    # means 10_pigeon_all.sh can skip it rather than spending an hour
    # reproducing a classification that exists.
    for extra in pigeon; do
      [[ -d "$WG_ROOT/runs/$s/$t/$WG_ARM/$extra" ]] && ln -sfn "$WG_ROOT/runs/$s/$t/$WG_ARM/$extra" "$out/$extra"
    done
  done
done

# The isoseq arms need a support file for any threshold to mean anything; the
# old tree's flnc_count is the one those model ids key against.
for s in $WANT; do
  p=$(_prefix "$s")
  for cand in "$WG_ROOT/work/$p.isoseq.flnc_count.txt" \
              "$(sample_field "$s" isocnt)"; do
    [[ -s "$cand" ]] && { ln -sfn "$cand" "$WORK/$p.isoseq.flnc_count.txt" 2>/dev/null || true; break; }
  done
done

{
  echo "isoseq arm provenance   $(date -Is)"
  echo "  source        : $WG_ROOT/runs/<sample>/{isoseq,isoseq_pigeon}/$WG_ARM/models.gtf"
  echo "  NOT re-run for this benchmark."
  echo
  echo "  DIFFERS FROM EVERY OTHER ARM IN TWO WAYS:"
  echo "    aligner   pbmm2, without the --junc-bed short-read splice hints"
  echo "              minimap2 was given for all the other callers"
  echo "    molecules the OLD dedup selection, not the flightcollapse 0.5.1 one"
  echo
  echo "  WHY NOT RE-RUN: isoseq collapse produces zero models from the"
  echo "  minimap2_junc alignment. Ruled out first, each with a test:"
  echo "    - pbbam rejecting non-pbmm2 input   (it reads them; warns on im/is only)"
  echo "    - the 3' adapter failing the coverage gate  (trimming took admission"
  echo "      from 0.03% to 78% and the model count stayed at zero)"
  echo "    - the bare @RG with no DS field  (copying pbmm2's DS changed nothing)"
  echo "    - the ~30 missing PacBio tags  (stripping a working pbmm2 slice to"
  echo "      minimap2's exact tag set still produced models)"
  echo
  echo "  READING RESULTS THAT INVOLVE THIS ARM:"
  echo "    reproducibility across kin/hm/nd -- fine. Within-caller measure,"
  echo "      all three libraries treated identically to each other."
  echo "    composition, cross-caller Venn/UpSet, model counts -- confounded."
  echo "      Two inputs differ, so a gap cannot be attributed to the caller."
  echo
  sed -n '1,200p' "$WG_ROOT/logs/run.log" 2>/dev/null | grep -m1 -A3 'whole-genome run started' | sed 's/^/  old run: /'
} > "$WORK/isoseq.provenance.txt"

echo
cat "$WORK/isoseq.provenance.txt"
(( rc )) && die "at least one arm could not be linked"
echo
say "done"
echo "   next:  bash 02_fc_link.sh"
echo "          bash run_wg.sh start        # isoquant bambu flames isosceles"
exit 0
