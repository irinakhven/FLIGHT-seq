#!/usr/bin/env bash
# =============================================================================
# The isoseq arm, on isoseq's own aligner.
#
#   bash 05_isoseq_pbmm2.sh              # all samples
#   bash 05_isoseq_pbmm2.sh kin
#   SMOKE_ONLY=1 bash 05_isoseq_pbmm2.sh
#
# WHY THE ARM MOVED, AND WHAT WAS RULED OUT FIRST
#
# `isoseq collapse` returns zero models from the minimap2_junc alignment and a
# normal result from pbmm2 output of the same library. Four explanations were
# tested and all four are dead:
#
#   pbbam rejects non-pbmm2 input   no -- it reads the records and warns only
#                                   about im/is
#   the 3' adapter fails the        real, but not sufficient: trimming raised
#   coverage gate                   admission from 0.03% to 78% and the model
#                                   count stayed at exactly zero
#   the bare @RG has no DS          no -- copying pbmm2's whole
#                                   DS=READTYPE=SEGMENT;SOURCE=CCS;... across
#                                   changed nothing
#   the ~30 missing PacBio tags     no -- stripping the pbmm2 slice down to
#                                   minimap2's exact tag set still produced
#                                   models
#
# So the cause is in the alignment records themselves and we stopped looking.
# This is defensible on its own terms rather than as a workaround: isoseq
# collapse is built for pbmm2 output and is normally run on it, so an arm that
# uses it is the isoseq workflow as shipped.
#
# WHAT THIS DOES AND DOES NOT HOLD CONSTANT
#
# The founder reads are the SAME ones every other caller sees: the 0.5.1 dedup
# selection is applied to the pbmm2 alignment, so the molecules are identical
# and only the aligner differs. It would have been easier to reuse the old
# BD144_*.dedup.aligned.bam, but that carries the OLD dedup selection, and then
# the arm would differ in two ways at once.
#
# The aligner difference is NOT cosmetic and belongs in the report:
#   * minimap2 ran with --junc-bed, snapping junctions to short-read splice
#     sites. pbmm2 had no such hint, so isoseq's junctions are called without
#     the evidence every other caller's junctions had.
#   * structural matching uses +/-5 bp on junctions, which absorbs most aligner
#     wobble but not a systematic shift. Where the isoseq arm looks worse at
#     matching, some of that is the aligner, not the caller.
#
# Nothing here needs the 3' trimming from 01: `isoseq refine` already removed
# the primers and poly(A) before pbmm2 ran, which is exactly why these reads
# clear the coverage gate and the minimap2 ones do not.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"
require_reference

WANT=${*:-$SAMPLES}
THREADS=${ISOSEQ_COLLAPSE_THREADS:-8}
PB=$WORK/pbmm2
SMOKE=$WORK/isoseq_smoke_pbmm2
SMOKE_CONTIGS=${SMOKE_CONTIGS:-"chr1 chr7 chr14 chr19 chrX chrM"}
PER_CONTIG=${PER_CONTIG:-20000}
mkdir -p "$PB" "$SMOKE"

use_env "${ISOSEQ_ENV:-$PREP_ENV}"
need samtools
command -v isoseq >/dev/null 2>&1 || die "isoseq is not on PATH in this environment"

say "isoseq arm on pbmm2   $(isoseq --version 2>&1 | head -1)"
echo "   samples: $WANT   threads: $THREADS"

# ------------------------------------------------- the same founders, pbmm2
build_one() {
  local s=$1 p src names dst
  p=$(_prefix "$s")
  src=$(sample_field "$s" pbmm2)
  names=$(sample_field "$s" founders)
  dst=$PB/$p.dedup.pbmm2.bam
  [[ -s "$src" ]] || { warn "$s: no pbmm2 alignment at $src"; return 1; }
  [[ -s "$names" ]] || { warn "$s: no founder list at $names"; return 1; }
  if [[ -s "$dst" && "$dst" -nt "$names" ]]; then
    echo "   [have] $dst"
    return 0
  fi
  say "$s: selecting the 0.5.1 founders out of $(basename "$src")"
  echo "   founders: $(numfmt --to=iec --suffix=B "$(stat -c%s "$names")" 2>/dev/null) of read names"
  echo "   source  : $(numfmt --to=iec --suffix=B "$(stat -c%s "$src")" 2>/dev/null)"
  # -F 2308 = drop unmapped, secondary and supplementary, matching how the
  # minimap2 dedup BAM was built, so the two differ by aligner alone.
  samtools view -@ "$THREADS" -N "$names" -F 2308 -b -o "$dst.partial" "$src" \
    || { rm -f "$dst.partial"; warn "$s: samtools view failed"; return 1; }
  mv -f "$dst.partial" "$dst"
  samtools index -@ "$THREADS" "$dst"

  # HOW MANY FOUNDERS SURVIVED THE MOVE. The selection was made on the
  # minimap2 alignment; a read that aligned there and not here simply is not
  # in this file. That number is the size of the difference between the arms
  # and it should be in the report, not discovered later.
  local want got
  want=$(wc -l < "$names")
  got=$(samtools view -c "$dst")
  awk -v w="$want" -v g="$got" 'BEGIN{
    printf "   founders wanted %d, found in the pbmm2 alignment %d (%.2f%%)\n", w, g, w?100*g/w:0 }'
  printf '%s\t%s\t%s\n' "$p" "$want" "$got" >> "$PB/founder_recovery.tsv"
}

# ------------------------------------------------------------- smoke test
smoke_one() {
  local s=$1 p bam small key marker n rc=0
  p=$(_prefix "$s"); bam=$PB/$p.dedup.pbmm2.bam
  marker=$SMOKE/.ok.$p
  key="$(stat -c '%s %Y' "$bam") pbmm2"
  if [[ -s "$marker" && "$(cat "$marker")" == "$key" ]]; then
    echo "   [have] smoke test already passed for $p"; return 0
  fi
  small=$SMOKE/$p.sub.bam
  if [[ ! -s "$small" || "$bam" -nt "$small" ]]; then
    local present=() c
    for c in $SMOKE_CONTIGS; do
      samtools idxstats "$bam" 2>/dev/null | awk -F'\t' -v c="$c" '$1==c && $3>0{print $1}'
    done > "$SMOKE/$p.contigs"
    mapfile -t present < "$SMOKE/$p.contigs"
    (( ${#present[@]} )) || { warn "$p: no probe contig carries reads"; return 1; }
    {
      samtools view -H "$bam"
      for c in "${present[@]}"; do
        samtools view "$bam" "$c" 2>/dev/null | head -n "$PER_CONTIG" || true
      done
    } | samtools sort -@ 4 -o "$small.tmp" - 2>/dev/null || { warn "$p: subsample failed"; return 1; }
    mv "$small.tmp" "$small"; samtools index "$small"
  fi
  rm -f "$SMOKE/$p.gff"*
  isoseq collapse -j 4 "$small" "$SMOKE/$p.gff" > "$SMOKE/$p.log" 2>&1 || rc=$?
  n=$(ntx "$SMOKE/$p.gff")
  # An empty output is not a pass. That gate is here because its absence let
  # "PASS 0 models" through three times on the minimap2 BAM.
  if (( rc == 0 )) && (( n > 0 )); then
    printf '%s' "$key" > "$marker"
    echo "   PASS  $n models from $(samtools view -c "$small") subsampled reads"
    return 0
  fi
  { echo "isoseq collapse produced $n models from the pbmm2 subsample of $p (exit $rc)."
    tail -20 "$SMOKE/$p.log" | sed 's/^/    /'
    echo "  If this is zero too, the founder selection is the problem rather"
    echo "  than the aligner -- check founder_recovery.tsv above."; } >&2
  return 1
}

fail=0
for s in $WANT; do build_one "$s" || fail=1; done
(( fail )) && die "could not build at least one pbmm2 founder BAM"

say "smoke test"
for s in $WANT; do smoke_one "$s" || fail=1; done
(( fail )) && die "smoke test failed -- nothing long was started"
[[ "${SMOKE_ONLY:-0}" == "1" ]] && { say "smoke only -- stopping here"; exit 0; }

# ------------------------------------------------------------- the real run
for s in $WANT; do
  p=$(_prefix "$s")
  out=$WORK/$p.isoseq.gff
  cnt=$WORK/$p.isoseq.flnc_count.txt
  if [[ -s "$out" && -s "$cnt" ]]; then
    say "$s: [have] $(ntx "$out") models"; continue
  fi
  say "$s: collapsing $p.dedup.pbmm2.bam"
  t0=$SECONDS
  if ! isoseq collapse -j "$THREADS" "$PB/$p.dedup.pbmm2.bam" "$out.partial.gff" \
        > "$WORK/$p.isoseq.log" 2>&1; then
    tail -20 "$WORK/$p.isoseq.log" | sed 's/^/    /' >&2
    die "$s: isoseq collapse failed -- see $WORK/$p.isoseq.log"
  fi
  for ext in abundance.txt group.txt read_stat.txt flnc_count.txt; do
    [[ -s "$out.partial.$ext" ]] && mv -f "$out.partial.$ext" "$WORK/$p.isoseq.$ext"
  done
  [[ -s "$out.partial.gff" ]] && mv -f "$out.partial.gff" "$out"
  [[ -s "$out" ]] || die "$s: collapse produced no GFF"
  n=$(ntx "$out")
  (( n > 0 )) || die "$s: collapse produced an EMPTY GFF -- do not proceed"
  say "$s: $n models in $(( (SECONDS-t0)/60 ))m"
done

{
  echo "isoseq arm provenance   $(date -Is)"
  echo "  isoseq version : $(isoseq --version 2>&1 | head -1)"
  echo "  aligner        : pbmm2 (NOT the minimap2_junc alignment the other callers read)"
  echo "  options        : isoseq collapse defaults"
  echo "  founders       : the flightcollapse 0.5.1 dedup selection, i.e. the"
  echo "                   same molecules as every other caller"
  for s in $WANT; do
    p=$(_prefix "$s")
    echo "      $s  $(sample_field "$s" pbmm2)"
    echo "          + $(sample_field "$s" founders)"
  done
  echo
  echo "  WHY: isoseq collapse returns zero models from the minimap2 alignment."
  echo "  Ruled out first: pbbam provenance, the 3' adapter coverage gate, the"
  echo "  @RG DS field, and the ~30 missing PacBio tags -- stripping a working"
  echo "  pbmm2 slice to minimap2's exact tag set still produced models."
  echo
  echo "  CONSEQUENCE FOR THE COMPARISON: minimap2 ran with --junc-bed and"
  echo "  pbmm2 did not, so this arm's junctions were called without the"
  echo "  short-read evidence every other arm's junctions had. Structural"
  echo "  matching allows +/-5 bp, which absorbs wobble but not a systematic"
  echo "  shift. Where this arm matches worse, some of that is the aligner."
  [[ -s "$PB/founder_recovery.tsv" ]] && {
    echo
    echo "  founder recovery (prefix, wanted, found):"
    sort -u "$PB/founder_recovery.tsv" | sed 's/^/      /'
  }
} > "$WORK/isoseq.provenance.txt"
cat "$WORK/isoseq.provenance.txt"

echo
say "done -- both isoseq arms now have their input"
echo "   next:  bash 02_fc_link.sh"
echo "          B50_TOOLS=\"isoseq isoseq_pigeon\" bash run_wg.sh start"
