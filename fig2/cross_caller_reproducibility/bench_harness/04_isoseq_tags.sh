#!/usr/bin/env bash
# =============================================================================
# Which missing tag makes `isoseq collapse` return nothing?
#
#   bash 04_isoseq_tags.sh [sample]
#
# WHERE THIS SITS
#
# 03_diagnose_isoseq.sh established two facts and killed three hypotheses:
#
#   * the same command on a pbmm2 slice of this library produces models, and on
#     the minimap2 BAM produces zero -- so the tool, the reads, the annotation
#     and the coverage are all fine
#   * copying pbmm2's whole @RG (DS=READTYPE=SEGMENT;SOURCE=CCS;...) onto the
#     minimap2 BAM changed nothing -- so it is not the read group either
#
# What is left is the per-record difference. pbmm2 carries ~30 PacBio tags that
# minimap2 does not write: zm, np, rq, qs, qe, cx, bc, bq and the rest.
#
# HOW THIS ANSWERS IT WITHOUT ANOTHER GUESS
#
# Work on the BAM that WORKS and take things away, rather than on the one that
# fails and add things back. Strip the pbmm2 slice down to exactly minimap2's
# tag set: if it then returns zero, the cause is in the tags and nothing else,
# and putting each one back individually says which. That is a bisection over
# an observable, not an inference about pbbam's internals.
#
# WHY IT IS WORTH KNOWING RATHER THAN JUST REALIGNING
#
# The tags that could plausibly matter are all recoverable from what we already
# have: zm is the ZMW in the read name, qs/qe are the two numbers after /ccs/,
# np and rq have defensible constants. If the answer is one of those, the
# isoseq arm keeps the minimap2_junc alignment -- which is the entire point of
# this rerun -- instead of being quietly moved to a different aligner.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"

S=${1:-${SAMPLES%% *}}
P=$(_prefix "$S")
DIAG=$WORK/isoseq_diag
OUT=$WORK/isoseq_tags
mkdir -p "$OUT"

CTL=${CTL:-$DIAG/control.sub.bam}
NEW=${NEW:-$WORK/isoseq_smoke/$P.sub.trim3p.bam}
[[ -s "$NEW" ]] || NEW=$WORK/isoseq_smoke/$P.sub.bam

use_env "${ISOSEQ_ENV:-$PREP_ENV}"
need samtools
command -v isoseq >/dev/null 2>&1 || die "isoseq is not on PATH here"
[[ -s "$CTL" ]] || die "no control slice at $CTL -- run 03_diagnose_isoseq.sh first"
[[ -s "$NEW" ]] || die "no subsample at $NEW -- run 01_isoseq_collapse.sh first"

tagset() {
  samtools view "$1" 2>/dev/null | head -"${2:-20000}" |
    awk '{for(i=12;i<=NF;i++){split($i,a,":"); t[a[1]]++}} END{for(k in t) print k}' | sort -u
}

# Run collapse on a BAM; STDOUT is the model count and nothing else.
#
# The readable table row goes to stderr on purpose. With both on stdout every
# caller here is `$(try ...)`, so the row would be captured into the variable
# and the person watching would see a silent script that prints its findings
# only at the end -- or, worse, a count with a table row glued to the front of
# it feeding an arithmetic test.
try() {   # BAM LABEL
  local bam=$1 label=$2 g=$OUT/${2}.gff n
  rm -f "$OUT/${2}".gff*
  isoseq collapse -j 2 "$bam" "$g" > "$OUT/$label.log" 2>&1
  n=$(ntx "$g")
  printf '   %-34s %6s models\n' "$label" "$n" >&2
  echo "$n"
}

say "isoseq tag bisection   sample=$S"
echo "   works    : $CTL"
echo "   does not : $NEW"

EXTRA=$(comm -23 <(tagset "$CTL") <(tagset "$NEW") | tr '\n' ',' | sed 's/,$//')
say "tags in the pbmm2 slice that minimap2 does not write"
echo "   $EXTRA"

say "baseline"
n0=$(try "$CTL" baseline)
if (( n0 == 0 )); then
  die "the control slice itself produces no models, so it is not a control.
  Rebuild it: rm -f $CTL && bash 03_diagnose_isoseq.sh $S"
fi

say "strip the control down to minimap2's tag set"
samtools view -b -x "$EXTRA" "$CTL" > "$OUT/stripped.bam" 2>/dev/null
samtools index "$OUT/stripped.bam"
n1=$(try "$OUT/stripped.bam" stripped)

if (( n1 > 0 )); then
  cat >&2 <<EOT

  The stripped control STILL produces $n1 models. So the missing tags are not
  the cause either, and four hypotheses are now dead. What differs between the
  two files beyond tags and @RG is the aligner's CIGAR and the reads it chose
  to align. Next thing to look at: run collapse on the SAME read names taken
  from each BAM, which isolates the alignment itself.
EOT
  exit 2
fi

say "put each one back on its own"
# ZMW, query start/end and read quality first: those are the ones recoverable
# from a minimap2 BAM, so a hit there is a hit we can act on.
PRIORITY="zm qs qe rq np cx bc bq ec"
REST=$(tr ',' '\n' <<<"$EXTRA" | grep -vxF -f <(tr ' ' '\n' <<<"$PRIORITY") | tr '\n' ' ')
hits=()
for t in $PRIORITY $REST; do
  grep -qw "$t" <<<"${EXTRA//,/ }" || continue
  keep=$(tr ',' '\n' <<<"$EXTRA" | grep -vx "$t" | tr '\n' ',' | sed 's/,$//')
  samtools view -b -x "$keep" "$CTL" > "$OUT/only_$t.bam" 2>/dev/null
  n=$(try "$OUT/only_$t.bam" "only_$t")
  (( n > 0 )) && hits+=("$t")
  rm -f "$OUT/only_$t.bam"
done

say "groups, in case no single tag is enough"
for grp in "zm" "zm,qs,qe" "zm,qs,qe,rq" "zm,qs,qe,rq,np" "zm,qs,qe,rq,np,cx"; do
  keep=$(tr ',' '\n' <<<"$EXTRA" | grep -vxF -f <(tr ',' '\n' <<<"$grp") | tr '\n' ',' | sed 's/,$//')
  samtools view -b -x "$keep" "$CTL" > "$OUT/grp.bam" 2>/dev/null
  n=$(try "$OUT/grp.bam" "keep[$grp]")
  rm -f "$OUT/grp.bam"
  if (( n > 0 )); then say "SUFFICIENT: $grp"; break; fi
done

echo
if (( ${#hits[@]} )); then
  say "single tags that restore models: ${hits[*]}"
else
  say "no single tag was sufficient -- read the group results above"
fi
cat <<EOF

WHAT TO DO WITH THIS
  zm      the ZMW hole number, = field 2 of the read name
  qs/qe   query start/end, = the two numbers after /ccs/ in the read name
  np/rq   passes and read quality; constants are defensible for HiFi reads
  cx      local context flags; a constant is defensible for segmented reads
All of those can be written onto the minimap2 BAM from what is already in it,
which keeps the isoseq arm on the same alignment as every other caller.
Anything outside that list is a real signal we do not have, and then the
question becomes whether to move the isoseq arm to pbmm2 and say so.

logs: $OUT
EOF
