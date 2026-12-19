#!/usr/bin/env bash
# =============================================================================
# Isosceles on the new alignments.
#
#   bash 07_isosceles.sh              # smoke test, then all three samples
#   bash 07_isosceles.sh check        # just the smoke test
#
# WHY THE SCHEDULER REFUSED IT IN 0 MINUTES
#
# Not an Isosceles failure. chr1_bench/tools.d/isosceles.sh will not start
# without a smoke-test marker for the exact (genome, annotation, read-filter)
# triple it is about to use, and the marker lives in the BENCH TREE's work
# directory. wg_models has one from the runs that succeeded there; bench_050
# had never had one, so the gate did its job and refused.
#
# That gate exists because six whole-genome Isosceles runs died ~90 minutes in
# on a bad input, twice on a wrong diagnosis. It costs two minutes to satisfy.
#
# WHY ISOSCELES CAN RUN ON THE NEW BAMs WHEN isoseq COULD NOT
#
# Isosceles reads alignments through Rsamtools and builds its transcript set
# from intron chains. It has no pbbam layer and no opinion about which aligner
# wrote the record, so there is no reason a minimap2 BAM should behave
# differently -- unlike `isoseq collapse`, which is the one caller here that
# genuinely could not read them. So this arm goes on the NEW alignments, with
# no aligner confound, rather than being linked from the old tree.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"
require_reference

STAGE=${1:-all}
SMOKE_SH=$SRC/13_isosceles_smoke.sh
[[ -s "$SMOKE_SH" ]] || die "no smoke test at $SMOKE_SH"

say "Isosceles on bench_050"
echo "   genome     : $C_FASTA"
echo "   annotation : $C_GTF"
echo "   marker     : $WORK/isosceles_ref/.smoke_ok"
echo "   alignments : the NEW minimap2_junc dedup BAMs (no aligner confound)"

# --------------------------------------------------------------------------
# Pre-build the subsample the smoke test would otherwise cut with
# `samtools view -s`, which decompresses the whole 15 GB file to take 0.2% of
# it -- minutes of pure I/O for a two-minute test. The smoke script caches its
# subsample at $SMOKE/subsample.bam and reuses anything newer than the source,
# so putting an index-built one there is using its own cache, not bypassing it.
#
# Region slices span less of the genome than a uniform sample. That is a real
# limitation for a test whose job is to prove Isosceles can read this genome,
# so the probe set covers six chromosomes rather than sitting in chr1, and
# ISOSCELES_FULL_SAMPLE=1 restores the uniform sample if a failure ever looks
# contig-specific.
# --------------------------------------------------------------------------
S=${SAMPLES%% *}
P=$(_prefix "$S")
SM=$WORK/isosceles_smoke
SUB=$SM/subsample.bam
PROBE=${SMOKE_CONTIGS:-"chr1 chr7 chr14 chr19 chrX chrM"}
PER=${PER_CONTIG:-20000}
if [[ "${ISOSCELES_FULL_SAMPLE:-0}" != "1" ]]; then
  use_env "$PREP_ENV"; need samtools
  bam=$(c_bam "$S")
  if [[ ! -s "$SUB" || "$bam" -nt "$SUB" ]]; then
    mkdir -p "$SM"
    say "building the probe subsample for $P (index seeks, seconds)"
    present=()
    for c in $PROBE; do
      samtools idxstats "$bam" 2>/dev/null | awk -F'\t' -v c="$c" '$1==c && $3>0{print $1}'
    done > "$SM/.contigs"
    mapfile -t present < "$SM/.contigs"
    (( ${#present[@]} )) || die "$P: no probe contig carries reads"
    {
      samtools view -H "$bam"
      for c in "${present[@]}"; do
        samtools view "$bam" "$c" 2>/dev/null | head -n "$PER" || true
      done
    } | samtools sort -@ 4 -o "$SUB.tmp" - 2>/dev/null || die "could not build the subsample"
    mv "$SUB.tmp" "$SUB"; samtools index "$SUB"
    echo "   $(samtools view -c "$SUB") reads over ${present[*]}"
  else
    echo "   [have] $SUB"
  fi
fi

# WG_DIR is what points the smoke test at THIS tree's config rather than
# wg_models', and therefore at this tree's BAMs and this tree's marker.
say "smoke test"
WG=1 WG_DIR="$HERE" FA="$C_FASTA" GTF="$C_GTF" SMOKE="$SM" bash "$SMOKE_SH" || {
  die "smoke test failed -- nothing long was started.
  The output above says which stage broke. If it is 'subscript contains
  invalid names' the BAM carries reads on contigs the genome lacks; the
  preflight said that is not the case here, so read the stack rather than
  assuming."
}

[[ "$STAGE" == "check" ]] && { say "check only -- stopping"; exit 0; }

say "real run  (~90 min per sample, one at a time)"
B50_TOOLS=isosceles ISOSCELES_MAX_PAR=1 ISOSCELES_CORES=4 \
  bash "$HERE/run_wg.sh" start
echo
echo "   watch with:  bash run_wg.sh status   /   bash run_wg.sh tail"
