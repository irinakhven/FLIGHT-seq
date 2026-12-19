#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# =============================================================================
# Why does `isoseq collapse` return zero models on these alignments?
#
#   bash 03_diagnose_isoseq.sh              # kin, against the old pbmm2 BAM
#   bash 03_diagnose_isoseq.sh hm
#   REF_BAM=/path/pbmm2.bam bash 03_diagnose_isoseq.sh
#
# TWO GUESSES HAVE NOW BEEN WRONG, SO THIS ASKS INSTEAD OF INFERRING.
#
#   1. "pbbam will reject these as not-from-pbmm2."  It did not; it read them
#      and warned only about im/is.
#   2. "the 3' adapter fails the coverage gate."  True -- 34 of 120,000 reads
#      passed at the 0.99 default -- but trimming raised that to 78% and the
#      model count stayed at exactly zero. So coverage was A cause, not THE
#      cause, and the remaining one is still unidentified.
#
# What is known: the SAME tool produced a full collapse GFF from the old pbmm2
# dedup BAM of this very sample. So the tool works and the reads are fine; the
# difference is in what the aligner wrote. This script puts the two side by
# side and turns isoseq's own logging up, which is the evidence neither guess
# had.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"

S=${1:-${SAMPLES%% *}}
P=$(_prefix "$S")
SMOKE=$WORK/isoseq_smoke
OUT=$WORK/isoseq_diag
mkdir -p "$OUT"

# A BAM known to work with isoseq collapse: the old pbmm2 dedup alignment of
# the same sample, whose collapse GFF is already on disk.
REF_BAM=${REF_BAM:-${FLIGHTSEQ_DATA}/analysis_bcM0001_BD144_kin/BD144_kin.dedup.aligned.bam}
NEW_BAM=${NEW_BAM:-$(c_bam "$S")}
SUB=${SUB:-$SMOKE/$P.sub.trim3p.bam}
[[ -s "$SUB" ]] || SUB=$SMOKE/$P.sub.bam

use_env "${ISOSEQ_ENV:-$PREP_ENV}"
need samtools
command -v isoseq >/dev/null 2>&1 || die "isoseq is not on PATH here"

say "isoseq collapse diagnosis   sample=$S"
echo "   works    : $REF_BAM"
echo "   does not : $NEW_BAM"
echo "   subsample: $SUB"
[[ -s "$SUB" ]] || die "no subsample -- run 01_isoseq_collapse.sh first"

# ------------------------------------------------------- 1. headers
hdr() {   # print the header lines that pbbam actually reads
  samtools view -H "$1" 2>/dev/null | grep -E '^@(HD|RG|PG)' | cut -c1-400
}
say "1. headers  (pbbam decides what a record IS from @RG)"
echo "--- WORKS: $(basename "$REF_BAM")"
if [[ -s "$REF_BAM" ]]; then hdr "$REF_BAM" | sed 's/^/    /'; else warn "not present"; fi
echo "--- FAILS: $(basename "$NEW_BAM")"
hdr "$NEW_BAM" | sed 's/^/    /'
echo
echo "   What to look for: pbmm2 writes @RG with a DS: field declaring"
echo "   READTYPE and the PacBio tags it carries. A bare 'RG:Z:<name>' from"
echo "   minimap2 has none of that, and pbbam has no way to know the record is"
echo "   a transcript read."

# ------------------------------------------------------- 2. tags
tags() {
  samtools view "$1" 2>/dev/null | head -20000 |
    awk '{for(i=12;i<=NF;i++){split($i,a,":"); t[a[1]]++}} END{for(k in t) print k}' | sort
}
say "2. per-read tags present (first 20,000 reads)"
if [[ -s "$REF_BAM" ]]; then
  diff <(tags "$REF_BAM") <(tags "$NEW_BAM") \
    | sed 's/^</    only in the WORKING bam: /; s/^>/    only in the NEW bam:     /' \
    | grep -E 'only in' || echo "    tag sets are identical"
else
  tags "$NEW_BAM" | tr '\n' ' ' | sed 's/^/    new bam: /'; echo
fi

# ------------------------------------------------------- 3. ask isoseq
say "3. isoseq collapse at maximum verbosity on the subsample"
rm -f "$OUT/$P.dbg.gff"*
isoseq collapse --log-level TRACE -j 2 "$SUB" "$OUT/$P.dbg.gff" \
    > "$OUT/$P.trace.log" 2>&1
rc=$?
n=$(ntx "$OUT/$P.dbg.gff")
echo "   exit $rc, $n models"
echo "   --- log, deduplicated (the im/is warning repeats once per read) ---"
sed -E 's/0x[0-9a-f]+//; s/-\|- Read [^ ]+ /-|- Read <name> /' "$OUT/$P.trace.log" \
  | sort | uniq -c | sort -rn | head -30 | sed 's/^/    /'

# ------------------------------------------------------- 4. the control
say "4. the control: does the SAME command work on the pbmm2 BAM?"
if [[ -s "$REF_BAM" ]]; then
  ctl=$OUT/control.sub.bam
  if [[ ! -s "$ctl" ]]; then
    echo "   building a small slice of the working BAM"
    { samtools view -H "$REF_BAM"
      samtools view "$REF_BAM" chr1 2>/dev/null | head -20000 || true
    } | samtools sort -@ 2 -o "$ctl" - 2>/dev/null && samtools index "$ctl"
  fi
  rm -f "$OUT/control.gff"*
  isoseq collapse -j 2 "$ctl" "$OUT/control.gff" > "$OUT/control.log" 2>&1
  echo "   exit $?, $(ntx "$OUT/control.gff") models from 20,000 pbmm2 reads"
  echo
  echo "   If this one produces models and the new BAM does not, on reads from"
  echo "   the same library, then the cause is in the alignment record itself"
  echo "   and not in the reads, the coverage or the annotation."
else
  warn "no reference BAM at $REF_BAM -- set REF_BAM= to a pbmm2 alignment"
fi

# ------------------------------------------------------- 5. the experiment
# The new BAM's read group is bare:
#     @RG ID:BD144_kin SM:BD144_kin PL:PACBIO
# pbmm2 writes a DS: field declaring READTYPE, and pbbam decides what a record
# IS from that. With no DS there is nothing to say these are transcript reads,
# which would explain a clean exit with zero isoforms and zero loci.
#
# That is a hypothesis, and the last two were wrong, so test it rather than act
# on it: copy the DS (and PU/PM) verbatim from the BAM that WORKS onto the one
# that does not, and re-run. Only @RG changes -- @SQ order is untouched, so
# samtools reheader cannot misassign any read's reference here.
say "5. experiment: give the new BAM the working BAM's read-group description"
if [[ -s "$REF_BAM" ]]; then
  refrg=$(samtools view -H "$REF_BAM" | grep -m1 '^@RG' || true)
  if [[ -z "$refrg" ]]; then
    warn "the reference BAM has no @RG at all -- nothing to copy"
  else
    echo "   working @RG : $(cut -c1-220 <<<"$refrg")"
    # keep the new BAM's own ID so its reads' RG:Z still resolve; take every
    # other field from the one that works
    newid=$(samtools view -H "$SUB" | grep -m1 '^@RG' | tr '\t' '\n' | grep -m1 '^ID:' || echo "ID:rg1")
    # awk, not `tr '\t' '\n' | ... | tr '\n' '\t'`: that round trip leaves a
    # TRAILING TAB on the line, which makes an @RG record samtools will not
    # parse -- the reheader then produced a BAM with no readable header at all.
    rebuilt=$(awk -v id="$newid" 'BEGIN{FS=OFS="\t"}
      { out = "@RG" OFS id
        for (i = 2; i <= NF; i++) if ($i !~ /^ID:/ && $i != "") out = out OFS $i
        print out }' <<<"$refrg")
    echo "   rebuilt @RG : $(cut -c1-220 <<<"$rebuilt")"
    samtools view -H "$SUB" | grep -v '^@RG' > "$OUT/$P.newhdr.sam"
    printf '%s\n' "$rebuilt" >> "$OUT/$P.newhdr.sam"
    samtools reheader "$OUT/$P.newhdr.sam" "$SUB" > "$OUT/$P.rg.bam" 2>/dev/null \
      && samtools index "$OUT/$P.rg.bam"
    rm -f "$OUT/$P.rg.gff"*
    isoseq collapse -j 2 "$OUT/$P.rg.bam" "$OUT/$P.rg.gff" > "$OUT/$P.rg.log" 2>&1
    echo "   exit $?, $(ntx "$OUT/$P.rg.gff") models after the reheader"
    echo
    echo "   Models here and none before means the read group was the cause and"
    echo "   the fix is a reheader, not a realignment. Still zero means it is"
    echo "   something else and the trace log above is where to look next."
  fi
else
  warn "no reference BAM at $REF_BAM"
fi

echo
say "everything written to $OUT"
echo "   $OUT/$P.trace.log      full isoseq log"
echo "   $OUT/control.log       the same command on a known-good BAM"
echo "   $OUT/$P.rg.log         the same command after copying the working @RG"
