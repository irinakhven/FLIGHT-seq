#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../../../setup.sh"
fi
set -Eeuo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SIRV="${SIRV_DATA:-$FLIGHTSEQ_DATA/sirv_benchmark}"
LEGACY_RUN="${LEGACY_RUN:-$SIRV/legacy_051}"
RUN="$LEGACY_RUN/runs"
LOG="$LEGACY_RUN/logs"
EVAL="$LEGACY_RUN/evaluation"
INPUT="${LEGACY_INPUT:-$SIRV/input}"
THREADS=${THREADS:-8}
REFDIR="${REFDIR:-$FLIGHTSEQ_DATA/SIRV/reference}"
source "$HERE/../../config.sh"
PBMM2_BAM="$INPUT/sirv_structural.flnc.aligned.bam"
FLNC="$INPUT/sirv_structural.flnc.bam"
MM2_UNTRIM="$INPUT/BD144_kin_SIRV.flnc.minimap2.aligned.untrimmed.bam"
MM2_TRIM="$INPUT/BD144_kin_SIRV.flnc.minimap2.aligned.trim3p.bam"
MM2_FQ="$INPUT/BD144_kin_SIRV.flnc.minimap2.aligned.trim3p.fastq.gz"

# Include v0.5.1's native 30 bp default as well as the report's 0/50/... grid.
TOLS=${TOLS:-"0 30 50 100 200 300 500 750 1000 2000"}

mkdir -p "$RUN" "$LOG" "$EVAL" "$LEGACY_RUN/numba_cache" "$LEGACY_RUN/mplconfig"

normalize() {
  "$PYBIN" "$NORMALIZE" "$@"
}

need_file() {
  [[ -s "$1" ]] || { echo "missing required file: $1" >&2; exit 1; }
}

preflight() {
  local f
  command -v "$FC" >/dev/null || die "FlightCollapse 0.5.1 not available: $FC"
  for f in "$NORMALIZE" "$EVALUATE" "$TRUTH" "$FASTA" "$REF_FC" \
           "$REF_GENERIC" "$REF_IQ" "$EMPTY" "$PBMM2_BAM" "$FLNC" \
           "$MM2_UNTRIM" "$MM2_TRIM" "$MM2_FQ"; do
    need_file "$f"
  done
  "$FC" --version
  samtools quickcheck -v "$MM2_UNTRIM" "$MM2_TRIM"
  [[ $(samtools view -c -F 0x900 "$MM2_UNTRIM") -eq 108776 ]]
  [[ $(samtools view -c -F 0x900 "$MM2_TRIM") -eq 108776 ]]
}

run_fc_one() {
  local arm=$1 tol=$2 ann out prefix
  case "$arm" in
    reference_supplied) ann=$REF_FC; prefix="fc051_ref_end3_${tol}" ;;
    annotation_free) ann=$EMPTY; prefix="fc051_denovo_end3_${tol}" ;;
    *) echo "unknown FlightCollapse arm: $arm" >&2; return 1 ;;
  esac
  out="$RUN/$arm/flightcollapse_051/end3_$tol"
  mkdir -p "$out"
  if [[ ! -s "$out/$prefix.gff" ]]; then
    /usr/bin/time -v "$FC" run \
      -b "$MM2_UNTRIM" -g "$ann" -f "$FASTA" -o "$out" -p "$prefix" \
      --sample-type minimal --no-strict \
      --set gates.min_aln_coverage=0 \
      --set gates.min_aln_identity=0 \
      --set ends.max_3p_diff="$tol" \
      --set parallel.workers="$THREADS" \
      >"$LOG/${prefix}.stdout.log" 2>"$LOG/${prefix}.stderr.log"
  fi
  normalize -i "$out/$prefix.gff" -o "$out/models.gtf" --tool flightcollapse
}

run_flightcollapse() {
  local arm tol
  for arm in reference_supplied annotation_free; do
    for tol in $TOLS; do
      echo "[FlightCollapse] arm=$arm end3=$tol"
      run_fc_one "$arm" "$tol"
    done
  done
}

run_bambu_one() (
  local arm=$1 out="$RUN/$1/bambu"
  mkdir -p "$out/raw"
  use_env "$BAMBU_ENV"
  export BIOCONDUCTOR_ONLINE_VERSION_DIAGNOSIS=FALSE
  export R_BIOC_VERSION=3.22
  if [[ ! -s "$out/raw/extended_annotations.gtf" ]]; then
    if [[ "$arm" == reference_supplied ]]; then
      Rscript --vanilla "$CALLERS/run_bambu_serial.R" "$MM2_TRIM" "$REF_GENERIC" "$FASTA" "$out/raw" \
        >"$LOG/bambu_${arm}.stdout.log" 2>"$LOG/bambu_${arm}.stderr.log"
    else
      Rscript --vanilla "$CALLERS/run_bambu_denovo.R" "$MM2_TRIM" "$FASTA" "$out/raw" \
        >"$LOG/bambu_${arm}.stdout.log" 2>"$LOG/bambu_${arm}.stderr.log"
    fi
  fi
  normalize -i "$out/raw/extended_annotations.gtf" -o "$out/models.gtf" \
    --tool bambu_denovo --counts "$out/raw/counts_transcript.txt" \
    --count-id-col TXNAME --count-val-col sum
)

run_isoquant_one() (
  local arm=$1 out="$RUN/$1/isoquant" label="BD144_SIRV_minimap2_${1}_051"
  mkdir -p "$out/raw"
  use_env "$ISOQUANT_ENV"
  local bin models counts
  bin=$(command -v isoquant.py || command -v isoquant)
  models=$(find "$out/raw" -name '*transcript_models.gtf' -size +0 2>/dev/null | head -1)
  if [[ -z "$models" ]]; then
    local -a extra=()
    [[ "$arm" == reference_supplied ]] && extra=(--genedb "$REF_IQ" --complete_genedb --genedb_output "$out/raw")
    NUMBA_CACHE_DIR="$LEGACY_RUN/numba_cache" "$bin" --reference "$FASTA" "${extra[@]}" \
      --bam "$MM2_TRIM" --data_type pacbio_ccs --fl_data --threads "$THREADS" \
      --labels "$label" --output "$out/raw" \
      >"$LOG/isoquant_${arm}.stdout.log" 2>"$LOG/isoquant_${arm}.stderr.log"
    models=$(find "$out/raw" -name '*transcript_models.gtf' -size +0 | head -1)
  fi
  counts=$(find "$out/raw" \( -name '*discovered_transcript_counts.tsv' -o -name '*transcript_model_counts.tsv' \) -size +0 | head -1)
  normalize -i "$models" -o "$out/models.gtf" --tool "isoquant_$arm" \
    --counts "$counts" --count-id-col 1 --count-val-col sum
)

run_flair_one() (
  local arm=$1 out="$RUN/$1/flair" prefix="$RUN/$1/flair/flair_minimap2_${1}_051"
  mkdir -p "$out"
  use_env "$FLAIR_ENV"
  if [[ ! -s "$out/reads.bed12" ]]; then
    bedtools bamtobed -bed12 -i "$MM2_TRIM" > "$out/reads.bed12"
  fi
  local query="$out/reads.bed12"
  if [[ "$arm" == annotation_free ]]; then
    if [[ ! -s "$out/reads.spliced.bed12" ]]; then
      awk -F'\t' '$10 > 1' "$out/reads.bed12" > "$out/reads.spliced.bed12"
    fi
    query="$out/reads.spliced.bed12"
  elif [[ ! -s "${prefix}_all_corrected.bed" ]]; then
    flair correct -q "$query" -f "$REF_GENERIC" -t "$THREADS" -o "$prefix" \
      >"$LOG/flair_${arm}.correct.stdout.log" 2>"$LOG/flair_${arm}.correct.stderr.log"
    query="${prefix}_all_corrected.bed"
  else
    query="${prefix}_all_corrected.bed"
  fi
  if [[ ! -s "${prefix}.isoforms.gtf" ]]; then
    local -a ann=()
    [[ "$arm" == reference_supplied ]] && ann=(-f "$REF_GENERIC")
    flair collapse -g "$FASTA" "${ann[@]}" -r "$MM2_FQ" -q "$query" \
      -t "$THREADS" -o "$prefix" --generate_map \
      >"$LOG/flair_${arm}.collapse.stdout.log" 2>"$LOG/flair_${arm}.collapse.stderr.log"
  fi
  local rmap="${prefix}.isoform.read.map.txt" counts="$out/counts.tsv"
  awk -F'\t' 'BEGIN{OFS="\t"; print "id","count"} \
    {n=split($2,a,","); id=$1; sub(/_SIRV.*$/, "", id); print id,n}' "$rmap" > "$counts"
  normalize -i "${prefix}.isoforms.gtf" -o "$out/models.gtf" --tool flair \
    --counts "$counts" --count-id-col 1 --count-val-col 2
)

run_flames() (
  local out="$RUN/reference_supplied/flames"
  mkdir -p "$out/raw"
  use_env "$FLAMES_ENV"
  export BASILISK_EXTERNAL_DIR="$BASILISK_DIR"
  if [[ -n "$BASILISK_CONDA" ]]; then export BASILISK_EXTERNAL_CONDA="$BASILISK_CONDA"; fi
  if ! find "$out/raw" \( -name 'isoform_annotated.filtered.gff3' -o -name 'isoform_annotated.gff3' \) -size +0 | grep -q .; then
    Rscript --vanilla "$CALLERS/run_flames_sirv.R" "$MM2_TRIM" "$REF_GENERIC" "$FASTA" "$out/raw" "$THREADS" \
      >"$LOG/flames_reference_supplied.stdout.log" 2>"$LOG/flames_reference_supplied.stderr.log"
  fi
  local models
  models=$(find "$out/raw" -name 'isoform_annotated.filtered.gff3' -size +0 | head -1)
  [[ -n "$models" ]] || models=$(find "$out/raw" -name 'isoform_annotated.gff3' -size +0 | head -1)
  "$PYBIN" "$REPO/lib/extract_gff3_support.py" "$models" "$out/support.tsv"
  normalize -i "$models" -o "$out/models.gtf" --tool flames \
    --counts "$out/support.tsv" --count-id-col transcript_id --count-val-col n_reads
)

run_isosceles_one() (
  local min_reads=$1 out="$RUN/reference_supplied/isosceles_min${1}"
  mkdir -p "$out/raw"
  use_env "$ISOSCELES_ENV"
  if [[ ! -s "$out/raw/isosceles.gtf" ]]; then
    Rscript --vanilla "$CALLERS/run_isosceles_serial.R" "$MM2_TRIM" "$REF_GENERIC" "$FASTA" "$out/raw" "$min_reads" \
      >"$LOG/isosceles_min${min_reads}.stdout.log" 2>"$LOG/isosceles_min${min_reads}.stderr.log"
  fi
  normalize -i "$out/raw/isosceles.gtf" -o "$out/models.gtf" --tool isosceles \
    --counts "$out/raw/counts.tsv" --count-id-col 1 --count-val-col 2
)

run_isoseq_pigeon() {
  local collapse="$RUN/annotation_free/isoseq_collapse" cpfx=sirv_isoseq_pbmm2_nogates_051
  local pout="$RUN/reference_supplied/isoseq_pigeon" ppfx=sirv_pigeon_pbmm2_nogates_051
  local isoseq="$ISOSEQ"
  local pigeon="$PIGEON"
  mkdir -p "$collapse" "$pout/pigeon"
  if [[ ! -s "$collapse/$cpfx.gff" ]]; then
    "$isoseq" collapse --do-not-collapse-extra-5exons --max-fuzzy-junction 5 \
      --min-aln-coverage 0 --min-aln-identity 0 --num-threads "$THREADS" \
      "$PBMM2_BAM" "$FLNC" "$collapse/$cpfx.gff" \
      >"$LOG/isoseq_collapse.stdout.log" 2>"$LOG/isoseq_collapse.stderr.log"
  fi
  normalize -i "$collapse/$cpfx.gff" -o "$collapse/models.gtf" --tool isoseq_collapse \
    --counts "$collapse/$cpfx.flnc_count.txt" --count-id-col id --count-val-col BD144b

  if ! find "$pout/pigeon" -name '*filtered_lite.gff' -size +0 | grep -q .; then
    cp -f "$collapse/$cpfx.gff" "$pout/pigeon/collapsed.gff"
    cp -f "$REF_FC" "$pout/pigeon/reference.gtf"
    (
      cd "$pout/pigeon"
      "$pigeon" prepare collapsed.gff
      "$pigeon" prepare reference.gtf
      "$pigeon" classify collapsed.sorted.gff reference.sorted.gtf "$FASTA" \
        --fl "$collapse/$cpfx.flnc_count.txt" -o "$ppfx"
      "$pigeon" filter "${ppfx}_classification.txt" --isoforms collapsed.sorted.gff
    ) >"$LOG/pigeon.stdout.log" 2>"$LOG/pigeon.stderr.log"
  fi
  local models
  models=$(find "$pout/pigeon" -name '*filtered_lite.gff' -size +0 | head -1)
  normalize -i "$models" -o "$pout/models.gtf" --tool isoseq_pigeon \
    --counts "$collapse/$cpfx.flnc_count.txt" --count-id-col id --count-val-col BD144b
}

run_callers() {
  run_bambu_one reference_supplied
  run_bambu_one annotation_free
  run_isoquant_one reference_supplied
  run_isoquant_one annotation_free
  run_flair_one reference_supplied
  run_flair_one annotation_free
  run_flames
  run_isosceles_one 1
  run_isosceles_one 50
  run_isoseq_pigeon
}

evaluate_all() {
  local -a ref_preds denovo_preds
  local tol
  ref_preds=(
    --prediction "Bambu=$RUN/reference_supplied/bambu/models.gtf"
    --prediction "IsoQuant=$RUN/reference_supplied/isoquant/models.gtf"
    --prediction "FLAIR=$RUN/reference_supplied/flair/models.gtf"
    --prediction "FLAMES=$RUN/reference_supplied/flames/models.gtf"
    --prediction "Isosceles_min1=$RUN/reference_supplied/isosceles_min1/models.gtf"
    --prediction "Isosceles_min50=$RUN/reference_supplied/isosceles_min50/models.gtf"
    --prediction "IsoSeq_Pigeon=$RUN/reference_supplied/isoseq_pigeon/models.gtf"
  )
  denovo_preds=(
    --prediction "Bambu=$RUN/annotation_free/bambu/models.gtf"
    --prediction "IsoQuant=$RUN/annotation_free/isoquant/models.gtf"
    --prediction "FLAIR=$RUN/annotation_free/flair/models.gtf"
    --prediction "IsoSeq_collapse=$RUN/annotation_free/isoseq_collapse/models.gtf"
  )
  for tol in $TOLS; do
    ref_preds+=(--prediction "FlightCollapse_051_end3_${tol}=$RUN/reference_supplied/flightcollapse_051/end3_$tol/models.gtf")
    denovo_preds+=(--prediction "FlightCollapse_051_end3_${tol}=$RUN/annotation_free/flightcollapse_051/end3_$tol/models.gtf")
  done
  "$PYBIN" "$EVALUATE" --truth "$TRUTH" --bam "$MM2_TRIM" --fuzzy 5 \
    "${ref_preds[@]}" --out-prefix "$EVAL/reference_supplied.native"
  "$PYBIN" "$EVALUATE" --truth "$TRUTH" --bam "$MM2_TRIM" --fuzzy 5 \
    "${denovo_preds[@]}" --out-prefix "$EVAL/annotation_free.native"
}

support_sweep() {
  local thresholds=${SUPPORT_THRESHOLDS:-"1 2 5 10 20 50"}
  local t spec label src dst tol
  local -a ref_specs denovo_specs preds
  ref_specs=(
    "Bambu|$RUN/reference_supplied/bambu/models.gtf"
    "IsoQuant|$RUN/reference_supplied/isoquant/models.gtf"
    "FLAIR|$RUN/reference_supplied/flair/models.gtf"
    "FLAMES|$RUN/reference_supplied/flames/models.gtf"
    "Isosceles_min1|$RUN/reference_supplied/isosceles_min1/models.gtf"
    "Isosceles_min50|$RUN/reference_supplied/isosceles_min50/models.gtf"
    "IsoSeq_Pigeon|$RUN/reference_supplied/isoseq_pigeon/models.gtf"
  )
  denovo_specs=(
    "Bambu|$RUN/annotation_free/bambu/models.gtf"
    "IsoQuant|$RUN/annotation_free/isoquant/models.gtf"
    "FLAIR|$RUN/annotation_free/flair/models.gtf"
    "IsoSeq_collapse|$RUN/annotation_free/isoseq_collapse/models.gtf"
  )

  for t in $thresholds; do
    preds=()
    for spec in "${ref_specs[@]}"; do
      label=${spec%%|*}; src=${spec#*|}
      dst="$LEGACY_RUN/filtered/ge${t}/reference_supplied/$label.gtf"
      mkdir -p "$(dirname "$dst")"
      "$PYBIN" "$REPO/lib/filter_normalized_gtf.py" "$src" "$dst" --min-reads "$t"
      preds+=(--prediction "$label=$dst")
    done
    for tol in $TOLS; do
      label="FlightCollapse_051_end3_${tol}"
      src="$RUN/reference_supplied/flightcollapse_051/end3_$tol/models.gtf"
      dst="$LEGACY_RUN/filtered/ge${t}/reference_supplied/$label.gtf"
      "$PYBIN" "$REPO/lib/filter_normalized_gtf.py" "$src" "$dst" --min-reads "$t"
      preds+=(--prediction "$label=$dst")
    done
    "$PYBIN" "$EVALUATE" --truth "$TRUTH" --bam "$MM2_TRIM" --fuzzy 5 \
      "${preds[@]}" --out-prefix "$EVAL/reference_supplied.ge${t}"

    preds=()
    for spec in "${denovo_specs[@]}"; do
      label=${spec%%|*}; src=${spec#*|}
      dst="$LEGACY_RUN/filtered/ge${t}/annotation_free/$label.gtf"
      mkdir -p "$(dirname "$dst")"
      "$PYBIN" "$REPO/lib/filter_normalized_gtf.py" "$src" "$dst" --min-reads "$t"
      preds+=(--prediction "$label=$dst")
    done
    for tol in $TOLS; do
      label="FlightCollapse_051_end3_${tol}"
      src="$RUN/annotation_free/flightcollapse_051/end3_$tol/models.gtf"
      dst="$LEGACY_RUN/filtered/ge${t}/annotation_free/$label.gtf"
      "$PYBIN" "$REPO/lib/filter_normalized_gtf.py" "$src" "$dst" --min-reads "$t"
      preds+=(--prediction "$label=$dst")
    done
    "$PYBIN" "$EVALUATE" --truth "$TRUTH" --bam "$MM2_TRIM" --fuzzy 5 \
      "${preds[@]}" --out-prefix "$EVAL/annotation_free.ge${t}"
  done
}

length_bias() {
  local pfx="$EVAL/read_fidelity/minimap2_trim3p"
  mkdir -p "$EVAL/read_fidelity"
  "$PYBIN" "$REPO/lib/classify_sirv_read_fidelity.py" \
    --bam "$MM2_TRIM" --truth "$TRUTH" --fuzzy 5 --out-prefix "$pfx"
  MPLCONFIGDIR="$LEGACY_RUN/mplconfig" "$PYBIN" "$REPO/lib/analyze_sirv_length_artifacts.py" \
    --read-detail "$pfx.read_detail.tsv" \
    --assignments "$INPUT/sirv_structural_candidate_assignments.tsv" \
    --out-prefix "$EVAL/read_fidelity/sirv_length_artifacts_minimap2_trim3p" \
    --min-coverage 0 --min-identity 0
}

manifest() {
  {
    printf 'field\tvalue\n'
    printf 'flightcollapse_cli_version\t%s\n' "$("$FC" --version)"
    printf 'flightcollapse_import_version\t%s\n' "$(python -c 'import flightcollapse; print(flightcollapse.__version__)')"
    printf 'flightcollapse_distribution_version\t%s\n' "$(pip show flightcollapse 2>/dev/null | awk '$1=="Version:"{print $2}')"
    printf 'minimap2_version\t%s\n' "$(minimap2 --version)"
    printf 'isoseq_version\t%s\n' "$("$ISOSEQ" --version 2>&1 | head -1)"
    printf 'pigeon_version\t%s\n' "$("$PIGEON" --version 2>&1 | head -1)"
    printf 'minimap2_untrimmed_bam\t%s\n' "$MM2_UNTRIM"
    printf 'shared_trimmed_bam\t%s\n' "$MM2_TRIM"
    printf 'isoseq_pbmm2_bam\t%s\n' "$PBMM2_BAM"
    printf 'end3_tolerances_bp\t%s\n' "$TOLS"
    printf 'gate_policy\tno additional alignment coverage or identity gate\n'
    printf 'tail_policy\tFlightCollapse untrimmed with coverage_excludes_3p_clip; other minimap2 callers trim only transcript-oriented 3p soft clip\n'
  } > "$LEGACY_RUN/methods_manifest.tsv"
  sha256sum "$MM2_UNTRIM" "$MM2_TRIM" "$MM2_FQ" "$TRUTH" "$FASTA" \
    > "$LEGACY_RUN/input_checksums.sha256"
}

phase=${1:-all}
case "$phase" in
  preflight) preflight ;;
  flightcollapse) preflight; run_flightcollapse ;;
  callers) preflight; run_callers ;;
  evaluate) preflight; evaluate_all ;;
  support) preflight; support_sweep ;;
  length) preflight; length_bias ;;
  manifest) preflight; manifest ;;
  all)
    preflight
    run_flightcollapse
    run_callers
    evaluate_all
    support_sweep
    length_bias
    manifest
    ;;
  *) echo "usage: $0 {preflight|flightcollapse|callers|evaluate|support|length|manifest|all}" >&2; exit 2 ;;
esac
