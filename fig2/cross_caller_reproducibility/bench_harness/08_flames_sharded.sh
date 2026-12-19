#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# =============================================================================
# FLAMES, sharded, on the new alignments.
#
#   bash 08_flames_sharded.sh shards        # build the 16 reference shards
#   bash 08_flames_sharded.sh bams kin      # slice one sample's BAM
#   bash 08_flames_sharded.sh run kin       # find_isoform on every shard
#   bash 08_flames_sharded.sh merge kin     # merge + normalise -> models.gtf
#   bash 08_flames_sharded.sh all           # all of the above, all samples
#
#   FLAMES_SHARD_PAR=4 FLAMES_SHARD_CORES=4 bash 08_flames_sharded.sh all
#
# WHY SHARDED AT ALL
#
# The FASTQ route is what the scheduler tries and it does not work here: it
# converts the BAM back to reads and remaps everything internally, and the kin
# attempt spent 11.6 hours in minimap2 without producing an annotation. It also
# confounds the comparison, because FLAMES would then be calling models off its
# own alignment while every other caller uses the shared one.
#
# find_isoform() accepts a genome_bam, so FLAMES can read the same alignment as
# everyone else. Whole-genome it does not finish; split into 16 balanced
# chromosome groups it does. This reconstructs the workflow recorded in
# wg_models/flames_bam/*/run_manifest.tsv -- same 16 shards, same
# config_type=sc_3end, same min_sup_cnt=3 -- against the NEW BAMs.
#
# WHAT IT COSTS
#
# No quantification. find_isoform alone produces no realignment, so
# quantify_transcript has nothing to count and every model carries n_reads -1.
# FLAMES therefore cannot appear on the reads axis at any threshold. It CAN
# appear on the barcodes axis, because those are counted from the BAM per
# junction chain and do not depend on the caller reporting anything.
#
# SHARDS ARE REBUILT FROM THE BLESSED GENOME, NOT REUSED
#
# wg_models' shards were cut from GRCh38.primary_assembly.genome.fa; this tree
# runs on GRCh38.no_alt.namesonly.fa. The no-alt analysis set hard-masks the
# chrY PAR and some false duplications, so the two are not the same sequence
# everywhere. Reusing the old shards would give FLAMES a different genome from
# every other caller in this tree for a saving of twenty minutes. The contig to
# shard ASSIGNMENT is reused, so the shard structure matches the run that
# worked.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"
require_reference

STAGE=${1:-all}; shift || true
WANT=${*:-$SAMPLES}

SHARDS=${FLAMES_SHARDS:-16}
SHARDDIR=$WORK/flames_shards
OUTROOT=$BENCH/flames_bam
PAR=${FLAMES_SHARD_PAR:-4}
CORES=${FLAMES_SHARD_CORES:-4}
MINSUP=${FLAMES_MIN_SUP:-3}
OLD_ASSIGN=${OLD_ASSIGN:-${FLIGHTSEQ_DATA}/flightcollapse_dev/wg_models/work/flames_bam_reference_shards/contig_to_shard.tsv}
FENV=${FLAMES_ENV:-bench-flames}

fingerprint() { stat -c '%n|%s|%Y' "$1" 2>/dev/null; }

# ------------------------------------------------------------- 1. shards
do_shards() {
  use_env "$PREP_ENV"; need samtools
  local stamp=$SHARDDIR/.complete
  local want_fp="genome=$(fingerprint "$C_FASTA")
annotation=$(fingerprint "$C_GTF")
shards=$SHARDS"
  if [[ -s "$stamp" ]] && [[ "$(cat "$stamp")" == "$want_fp" ]]; then
    say "shards: [have] $SHARDDIR"; return 0
  fi
  say "building $SHARDS reference shards from $(basename "$C_FASTA")"
  mkdir -p "$SHARDDIR"
  [[ -s "$C_FASTA.fai" ]] || samtools faidx "$C_FASTA"

  # Contigs the ANNOTATION covers. A shard whose genome has sequence FLAMES
  # cannot annotate is wasted work, and a contig in the BAM but not the GTF can
  # never yield an annotated model for any caller here.
  awk -F'\t' '!/^#/{print $1}' "$C_GTF" | sort -u > "$SHARDDIR/annotated_contigs.txt"
  local n_ann; n_ann=$(wc -l < "$SHARDDIR/annotated_contigs.txt")
  echo "   annotation covers $n_ann contigs"

  # Reuse the previous assignment so the shard structure matches the run that
  # completed; fall back to greedy longest-first packing if it is unavailable
  # or covers different contigs.
  local assign=$SHARDDIR/contig_to_shard.tsv
  if [[ -s "$OLD_ASSIGN" ]] && \
     diff -q <(cut -f1 "$OLD_ASSIGN" | sort -u) "$SHARDDIR/annotated_contigs.txt" >/dev/null 2>&1; then
    cp -f "$OLD_ASSIGN" "$assign"
    echo "   reusing the shard assignment from the previous run"
  else
    echo "   computing a greedy balanced assignment"
    awk -F'\t' 'NR==FNR{keep[$1];next} ($1 in keep){print $1"\t"$2}' \
        "$SHARDDIR/annotated_contigs.txt" "$C_FASTA.fai" |
      sort -k2,2nr |
      awk -v n="$SHARDS" 'BEGIN{OFS="\t"}
        { best=0; for(i=1;i<n;i++) if(load[i]<load[best]) best=i
          load[best]+=$2; print $1, best }' > "$assign"
  fi

  local i c
  for ((i = 0; i < SHARDS; i++)); do
    local d; d=$(printf '%s/shard_%02d' "$SHARDDIR" "$i")
    mkdir -p "$d"
    awk -F'\t' -v s="$i" '$2==s{print $1}' "$assign" > "$d/contigs.txt"
    [[ -s "$d/contigs.txt" ]] || { warn "shard $i has no contigs"; continue; }
    # samtools faidx takes the wanted names directly -- no full-file scan
    # shellcheck disable=SC2046
    samtools faidx "$C_FASTA" $(tr '\n' ' ' < "$d/contigs.txt") > "$d/genome.fa" \
      || die "faidx failed for shard $i"
    samtools faidx "$d/genome.fa"
    awk -F'\t' 'NR==FNR{keep[$1];next} /^#/{print;next} ($1 in keep)' \
        "$d/contigs.txt" "$C_GTF" > "$d/annotation.gtf"
    printf '   shard_%02d  %-28s %s contigs, %s GTF rows\n' "$i" \
      "$(tr '\n' ',' < "$d/contigs.txt" | sed 's/,$//' | cut -c1-28)" \
      "$(wc -l < "$d/contigs.txt")" "$(wc -l < "$d/annotation.gtf")"
  done
  printf '%s\n' "$want_fp" > "$stamp"
  say "shards ready: $SHARDDIR"
}

# --------------------------------------------------------- 2. shard BAMs
do_bams() {
  use_env "$PREP_ENV"; need samtools
  local s
  for s in $WANT; do
    local p bam d i
    p=$(_prefix "$s"); bam=$(c_bam "$s")
    [[ -s "$bam" ]] || { warn "$s: no BAM at $bam"; continue; }
    say "$s: slicing $(basename "$bam") into $SHARDS shard BAMs"
    for ((i = 0; i < SHARDS; i++)); do
      d=$(printf '%s/shard_%02d' "$SHARDDIR" "$i")
      local ob; ob=$(printf '%s/%s/shard_%02d/input.bam' "$OUTROOT" "$s" "$i")
      [[ -s "$d/contigs.txt" ]] || continue
      if [[ -s "$ob" && "$ob" -nt "$bam" ]]; then continue; fi
      mkdir -p "$(dirname "$ob")"
      # THE HEADER IS REBUILT, NOT INHERITED.
      #
      # `samtools view -b in.bam chr1` keeps all 195 @SQ lines, so the shard
      # BAM would declare sequences its shard genome does not contain. That is
      # exactly the shape that killed six 90-minute Isosceles runs. It cannot
      # be fixed with `samtools reheader`, which does not remap alignment
      # reference IDs and would silently reassign every read. Going through SAM
      # TEXT does: records name their reference, so tids are recomputed on the
      # way back into BAM.
      {
        # @HD first, then the shard's @SQ, then the rest. The order matters:
        # assembling this as "everything except @SQ" followed by the @SQ lines
        # puts them after @PG, which samtools tolerates and stricter readers
        # need not.
        samtools view -H "$bam" | awk '/^@HD/{print; exit}'
        awk -F'\t' 'NR==FNR{keep[$1];next} ($1 in keep){print "@SQ\tSN:"$1"\tLN:"$2}' \
            "$d/contigs.txt" "$C_FASTA.fai"
        samtools view -H "$bam" | awk '!/^@HD/ && !/^@SQ/'
        # shellcheck disable=SC2046
        samtools view "$bam" $(tr '\n' ' ' < "$d/contigs.txt") 2>/dev/null
      } | samtools view -b -o "$ob.partial" - 2>/dev/null \
        || { rm -f "$ob.partial"; warn "$s shard $i: slice failed"; continue; }
      mv -f "$ob.partial" "$ob"
      samtools index "$ob"
      printf '   shard_%02d  %s reads\n' "$i" "$(samtools view -c "$ob")"
    done
  done
}

# ------------------------------------------------------------- 3. run
do_run() {
  local s
  for s in $WANT; do
    say "$s: find_isoform on $SHARDS shards ($PAR at a time, $CORES cores each)"
    local i pids=()
    for ((i = 0; i < SHARDS; i++)); do
      local d o log
      d=$(printf '%s/shard_%02d' "$SHARDDIR" "$i")
      o=$(printf '%s/%s/shard_%02d' "$OUTROOT" "$s" "$i")
      [[ -s "$d/contigs.txt" ]] || continue
      if [[ -d "$o" ]] && find "$o" -maxdepth 1 -type f \
          -name 'isoform_annotated*.gff3' -size +0c -print -quit | grep -q .; then
        printf '   shard_%02d  [have]\n' "$i"; continue
      fi
      [[ -s "$o/input.bam" ]] || { warn "$s shard $i: no input.bam -- run the bams stage"; continue; }
      log=$o/find_isoform.log
      (
        use_env "$FENV"
        Rscript --vanilla "$HERE/lib/flames_shard.R" \
          "$d/annotation.gtf" "$d/genome.fa" "$o/input.bam" "$o" \
          "$CORES" "$MINSUP" > "$log" 2>&1
      ) &
      pids+=($!)
      printf '   shard_%02d  started\n' "$i"
      while (( $(jobs -rp | wc -l) >= PAR )); do sleep 10; done
    done
    local pid rc=0
    for pid in "${pids[@]:-}"; do [[ -n "$pid" ]] && { wait "$pid" || rc=1; }; done
    (( rc )) && warn "$s: at least one shard failed -- see $OUTROOT/$s/shard_*/find_isoform.log"
    # A shard that produced nothing must be visible now, not as a short merge.
    local miss=0
    for ((i = 0; i < SHARDS; i++)); do
      o=$(printf '%s/%s/shard_%02d' "$OUTROOT" "$s" "$i")
      [[ -s "$SHARDDIR/$(printf 'shard_%02d' "$i")/contigs.txt" ]] || continue
      if ! [[ -d "$o" ]] || ! find "$o" -maxdepth 1 -type f \
          -name 'isoform_annotated*.gff3' -size +0c -print -quit | grep -q .; then
        warn "$s: shard $i has no nonempty annotation"
        miss=$((miss+1))
      fi
    done
    printf '   %s: %d of %d shards produced an annotation\n' "$s" "$((SHARDS-miss))" "$SHARDS"
  done
}

# ------------------------------------------------------------- 4. merge
do_merge() {
  local s
  for s in $WANT; do
    local out=$RUNS/$s/flames/$ARM
    mkdir -p "$out" "$OUTROOT/$s"
    local merged=$OUTROOT/$s/isoform_annotated.merged.gff3
    : > "$merged"
    local i n=0 c
    for ((i = 0; i < SHARDS; i++)); do
      local o; o=$(printf '%s/%s/shard_%02d' "$OUTROOT" "$s" "$i")
      # Prefer the FILTERED annotation where FLAMES wrote one: the unfiltered
      # file is its raw candidate set, and scoring that against filtered
      # competitors is the same category error as scoring bambu's extended
      # annotation against IsoQuant's discovered models.
      local pick=""
      for c in isoform_annotated.filtered.gff3 isoform_annotated.gff3; do
        [[ -s "$o/$c" ]] && { pick=$o/$c; break; }
      done
      [[ -n "$pick" ]] || continue
      grep -v '^#' "$pick" >> "$merged"
      n=$((n+1))
    done
    say "$s: merged $n shard annotations -> $(wc -l < "$merged") rows"
    [[ -s "$merged" ]] || { warn "$s: nothing to merge"; continue; }

    # No --counts: find_isoform does no quantification, so every model gets
    # n_reads -1. normalize_gtf.py writes that explicitly and the sweep treats
    # it as uncountable rather than as zero.
    "$PYBIN" "$SRC/lib/normalize_gtf.py" -i "$merged" -o "$out/models.gtf.partial" \
        --tool flames || { warn "$s: normalization failed"; continue; }
    mv -f "$out/models.gtf.partial" "$out/models.gtf"
    local nt; nt=$(ntx "$out/models.gtf")
    say "$s: $nt models -> $out/models.gtf"
    . "$SRC/lib/run_one.sh"
    status_set flames "$s" "$ARM" OK "$nt" sharded "FLAMES 1.8.0 (find_isoform, sharded)"

    { echo "sample	$s"
      echo "prefix	$(_prefix "$s")"
      echo "bam	$(c_bam "$s")"
      echo "annotation	$C_GTF"
      echo "genome	$C_FASTA"
      echo "flames_version	1.8.0"
      echo "config_type	sc_3end"
      echo "min_sup_cnt	$MINSUP"
      echo "shards	$SHARDS"
      echo "quantification	none (find_isoform only; every model carries n_reads -1)"
      echo "completed	$(date -Is)"
    } > "$OUTROOT/$s/run_manifest.tsv"
  done
}

case "$STAGE" in
  shards) do_shards ;;
  bams)   do_shards; do_bams ;;
  run)    do_run ;;
  merge)  do_merge ;;
  all)    do_shards; do_bams; do_run; do_merge ;;
  *)      die "unknown stage '$STAGE' (shards|bams|run|merge|all)" ;;
esac
echo
say "outputs under $OUTROOT ; models at $RUNS/<sample>/flames/$ARM/models.gtf"
