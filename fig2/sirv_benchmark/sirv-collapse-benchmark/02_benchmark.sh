#!/usr/bin/env bash
# Stage 02: every caller, the FlightCollapse tolerance sweeps, the null-GTF reruns,
# the post-hoc 3' sweep and the evaluation for one sample (inputs from stage 01).
#
#   bash 02_benchmark.sh BD144_HM [phase]      phases: see the case block at the end
set -Eeuo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"

S=${1:?usage: $0 SAMPLE [phase]}
phase=${2:-all}
HERE="$(sample_dir "$S")"
RUN="$HERE/runs"; LOG="$HERE/logs"; EVAL="$HERE/evaluation"; INPUT="$HERE/input"
FILT="$EVAL/filtered"
X="$WORK_ROOT/$S/extract"
# Hold-out benchmark (HOLDOUT=f1|f2|f3, phase "holdout"): reference-guided callers
# get an annotation without the fold's hidden SIRV transcripts (05_holdout.sh
# builds it). Runs, logs and evaluation go to their own tree per sample and fold;
# the main results are never touched.
MAIN_RUN=$RUN
if [[ -n "${HOLDOUT:-}" ]]; then
  HO="$WORK_ROOT/holdout/$S/$HOLDOUT"; HOREF="$WORK_ROOT/holdout/refs/$HOLDOUT"
  RUN="$HO/runs"; LOG="$HO/logs"; EVAL="$HO/evaluation"; FILT="$EVAL/filtered"
  REF_FC="$HOREF/$(basename "$REF_FC")"; REF_GENERIC="$HOREF/$(basename "$REF_GENERIC")"
fi
FLNC="$INPUT/${S}_SIRV.${READ_SET}.flnc.bam"
PBMM2_BAM="$INPUT/${S}_SIRV.flnc.pbmm2.aligned.bam"
MM2_UNTRIM="$INPUT/${S}_SIRV.flnc.minimap2.aligned.untrimmed.bam"
MM2_TRIM="$INPUT/${S}_SIRV.flnc.minimap2.aligned.trim3p.bam"
MM2_FQ="$INPUT/${S}_SIRV.flnc.minimap2.aligned.trim3p.fastq.gz"
TAG=${S}_051
mkdir -p "$RUN" "$LOG" "$EVAL" "$HERE/numba_cache" "$HERE/mplconfig"

normalize() { "$PYBIN" "$NORMALIZE" "$@"; }
need_file() { [[ -s "$1" ]] || { echo "missing required file: $1" >&2; exit 1; }; }
zero_gtf() { printf '##zero-model outcome: %s\n' "$2" > "$1"; }

preflight() {
  local f n
  [[ -x "$FC" ]] || die "FlightCollapse 0.5.1 not found: FC='$FC' (FC051_ENV=$FC051_ENV; see envs/)"
  for f in "$NORMALIZE" "$EVALUATE" "$TRUTH" "$FASTA" "$REF_FC" "$REF_GENERIC" \
           "$REF_IQ" "$EMPTY" "$NULL_GTF" "$PBMM2_BAM" "$FLNC" "$MM2_UNTRIM" "$MM2_TRIM" "$MM2_FQ"; do
    need_file "$f"
  done
  "$FC" --version
  "$SAMTOOLS" quickcheck -v "$MM2_UNTRIM" "$MM2_TRIM"
  [[ -s "$INPUT/n_primary.txt" ]] || "$SAMTOOLS" view -c -F 0x900 "$MM2_UNTRIM" > "$INPUT/n_primary.txt"
  n=$(cat "$INPUT/n_primary.txt")
  [[ $("$SAMTOOLS" view -c -F 0x900 "$MM2_UNTRIM") -eq $n ]]
  [[ $("$SAMTOOLS" view -c -F 0x900 "$MM2_TRIM") -eq $n ]]
}

# --- FlightCollapse live sweep ------------------------------------------------------
run_fc_one() {
  local arm=$1 tol=$2 ann out prefix
  case "$arm" in
    reference_supplied) ann=$REF_FC; prefix="fc051_ref_end3_${tol}" ;;
    annotation_free)    ann=$EMPTY;  prefix="fc051_denovo_end3_${tol}" ;;
  esac
  out="$RUN/$arm/flightcollapse_051/end3_$tol"; mkdir -p "$out"
  if [[ ! -s "$out/$prefix.gff" ]]; then
    /usr/bin/time -v "$FC" run \
      -b "$MM2_UNTRIM" -g "$ann" -f "$FASTA" -o "$out" -p "$prefix" \
      --sample-type minimal --no-strict \
      --set gates.min_aln_coverage=0 \
      --set gates.min_aln_identity=0 \
      --set ends.max_3p_diff="$tol" \
      --set parallel.workers="$FC_WORKERS" \
      >"$LOG/${prefix}.stdout.log" 2>"$LOG/${prefix}.stderr.log"
  fi
  normalize -i "$out/$prefix.gff" -o "$out/models.gtf" --tool flightcollapse
}
run_flightcollapse() {
  local arm tol
  for arm in reference_supplied annotation_free; do
    for tol in $TOLS; do echo "[FlightCollapse] $S arm=$arm end3=$tol"; safe run_fc_one "$arm" "$tol"; done
  done
}

# --- comparator callers ---------------------------------------------------------------------
run_bambu_one() (
  local arm=$1 out="$RUN/$1/bambu"; mkdir -p "$out/raw"
  use_env "$BAMBU_ENV"
  export BIOCONDUCTOR_ONLINE_VERSION_DIAGNOSIS=FALSE R_BIOC_VERSION=3.22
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
    --tool bambu_denovo --counts "$out/raw/counts_transcript.txt" --count-id-col TXNAME --count-val-col sum
)

run_isoquant_one() (
  local arm=$1 out="$RUN/$1/isoquant" label="${S}_SIRV_minimap2_${1}_051"; mkdir -p "$out/raw"
  use_env "$ISOQUANT_ENV"
  local bin models counts
  bin=$(command -v isoquant.py || command -v isoquant)
  models=$(find "$out/raw" -name '*transcript_models.gtf' -size +0 2>/dev/null | head -1)
  if [[ -z "$models" ]]; then
    local -a extra=()
    [[ "$arm" == reference_supplied ]] && extra=(--genedb "$REF_IQ" --complete_genedb --genedb_output "$out/raw")
    NUMBA_CACHE_DIR="$HERE/numba_cache" "$bin" --reference "$FASTA" "${extra[@]}" \
      --bam "$MM2_TRIM" --data_type pacbio_ccs --fl_data --threads "$THREADS" \
      --labels "$label" --output "$out/raw" \
      >"$LOG/isoquant_${arm}.stdout.log" 2>"$LOG/isoquant_${arm}.stderr.log"
    models=$(find "$out/raw" -name '*transcript_models.gtf' -size +0 | head -1)
  fi
  counts=$(find "$out/raw" \( -name '*discovered_transcript_counts.tsv' -o -name '*transcript_model_counts.tsv' \) -size +0 | head -1)
  normalize -i "$models" -o "$out/models.gtf" --tool "isoquant_$arm" --counts "$counts" --count-id-col 1 --count-val-col sum
)

run_flair_one() (
  local arm=$1 out="$RUN/$1/flair" prefix="$RUN/$1/flair/flair_minimap2_${1}_051"; mkdir -p "$out"
  use_env "$FLAIR_ENV"
  [[ -s "$out/reads.bed12" ]] || bedtools bamtobed -bed12 -i "$MM2_TRIM" > "$out/reads.bed12"
  local query="$out/reads.bed12"
  if [[ "$arm" == annotation_free ]]; then
    [[ -s "$out/reads.spliced.bed12" ]] || awk -F'\t' '$10 > 1' "$out/reads.bed12" > "$out/reads.spliced.bed12"
    query="$out/reads.spliced.bed12"
  else
    if [[ ! -s "${prefix}_all_corrected.bed" ]]; then
      flair correct -q "$query" -f "$REF_GENERIC" -t "$THREADS" -o "$prefix" \
        >"$LOG/flair_${arm}.correct.stdout.log" 2>"$LOG/flair_${arm}.correct.stderr.log"
    fi
    query="${prefix}_all_corrected.bed"
  fi
  if [[ ! -s "${prefix}.isoforms.gtf" ]]; then
    local -a ann=()
    [[ "$arm" == reference_supplied ]] && ann=(-f "$REF_GENERIC")
    flair collapse -g "$FASTA" "${ann[@]}" -r "$MM2_FQ" -q "$query" -t "$THREADS" -o "$prefix" --generate_map \
      >"$LOG/flair_${arm}.collapse.stdout.log" 2>"$LOG/flair_${arm}.collapse.stderr.log"
  fi
  awk -F'\t' 'BEGIN{OFS="\t"; print "id","count"} {n=split($2,a,","); id=$1; sub(/_SIRV.*$/, "", id); print id,n}' \
    "${prefix}.isoform.read.map.txt" > "$out/counts.tsv"
  normalize -i "${prefix}.isoforms.gtf" -o "$out/models.gtf" --tool flair --counts "$out/counts.tsv" --count-id-col 1 --count-val-col 2
)

flames_env() {
  use_env "$FLAMES_ENV"
  mkdir -p "$BASILISK_DIR"; export BASILISK_EXTERNAL_DIR="$BASILISK_DIR"
  [[ -n "$BASILISK_CONDA" ]] && export BASILISK_EXTERNAL_CONDA="$BASILISK_CONDA"
  return 0
}
run_flames() (
  local out="$RUN/reference_supplied/flames"; mkdir -p "$out/raw"
  flames_env
  if ! find "$out/raw" \( -name 'isoform_annotated.filtered.gff3' -o -name 'isoform_annotated.gff3' \) -size +0 | grep -q .; then
    Rscript --vanilla "$CALLERS/run_flames_sirv.R" "$MM2_TRIM" "$REF_GENERIC" "$FASTA" "$out/raw" "$THREADS" \
      >"$LOG/flames_reference_supplied.stdout.log" 2>"$LOG/flames_reference_supplied.stderr.log"
  fi
  local models
  models=$(find "$out/raw" -name 'isoform_annotated.filtered.gff3' -size +0 | head -1)
  [[ -n "$models" ]] || models=$(find "$out/raw" -name 'isoform_annotated.gff3' -size +0 | head -1)
  "$PYBIN" "$REPO/lib/extract_gff3_support.py" "$models" "$out/support.tsv"
  normalize -i "$models" -o "$out/models.gtf" --tool flames --counts "$out/support.tsv" --count-id-col transcript_id --count-val-col n_reads
)

run_isosceles_one() (
  local min_reads=$1 out="$RUN/reference_supplied/isosceles_min${1}"; mkdir -p "$out/raw"
  use_env "$ISOSCELES_ENV"
  if [[ ! -s "$out/raw/isosceles.gtf" ]]; then
    Rscript --vanilla "$CALLERS/run_isosceles_serial.R" "$MM2_TRIM" "$REF_GENERIC" "$FASTA" "$out/raw" "$min_reads" \
      >"$LOG/isosceles_min${min_reads}.stdout.log" 2>"$LOG/isosceles_min${min_reads}.stderr.log"
  fi
  normalize -i "$out/raw/isosceles.gtf" -o "$out/models.gtf" --tool isosceles --counts "$out/raw/counts.tsv" --count-id-col 1 --count-val-col 2
)

# isoseq collapse needs a current .pbi next to the FLNC BAM; the subset BAM from 01 may lack one
ensure_pbi() {
  local bam=$1 pbx="$PBINDEX"
  [[ -s "$bam.pbi" && "$bam.pbi" -nt "$bam" ]] && return 0
  [[ -x "$pbx" ]] || pbx=$(command -v pbindex || true)
  [[ -n "$pbx" ]] || { echo "[isoseq] pbindex not found. Install pbbam into $ISOSEQ_ENV or set PBINDEX in config.local.sh" >&2; return 1; }
  echo "[isoseq] pbindex $bam"
  "$pbx" "$bam"
}
run_isoseq_pigeon() {
  local collapse="$RUN/annotation_free/isoseq_collapse" cpfx=sirv_isoseq_pbmm2_nogates_051
  local pout="$RUN/reference_supplied/isoseq_pigeon" ppfx=sirv_pigeon_pbmm2_nogates_051
  mkdir -p "$collapse" "$pout/pigeon"
  ensure_pbi "$FLNC"
  if [[ ! -s "$collapse/$cpfx.gff" ]]; then
    "$ISOSEQ" collapse --do-not-collapse-extra-5exons --max-fuzzy-junction 5 \
      --min-aln-coverage 0 --min-aln-identity 0 --num-threads "$THREADS" \
      "$PBMM2_BAM" "$FLNC" "$collapse/$cpfx.gff" \
      >"$LOG/isoseq_collapse.stdout.log" 2>"$LOG/isoseq_collapse.stderr.log"
  fi
  # count column = whatever sample name the FLNC carries (BD144b for kin); use column 2
  normalize -i "$collapse/$cpfx.gff" -o "$collapse/models.gtf" --tool isoseq_collapse \
    --counts "$collapse/$cpfx.flnc_count.txt" --count-id-col id --count-val-col 2
  if ! find "$pout/pigeon" -name '*filtered_lite.gff' -size +0 | grep -q .; then
    cp -f "$collapse/$cpfx.gff" "$pout/pigeon/collapsed.gff"
    cp -f "$REF_FC" "$pout/pigeon/reference.gtf"
    (
      cd "$pout/pigeon"
      "$PIGEON" prepare collapsed.gff
      "$PIGEON" prepare reference.gtf
      "$PIGEON" classify collapsed.sorted.gff reference.sorted.gtf "$FASTA" --fl "$collapse/$cpfx.flnc_count.txt" -o "$ppfx"
      "$PIGEON" filter "${ppfx}_classification.txt" --isoforms collapsed.sorted.gff
    ) >"$LOG/pigeon.stdout.log" 2>"$LOG/pigeon.stderr.log"
  fi
  local models
  models=$(find "$pout/pigeon" -name '*filtered_lite.gff' -size +0 | head -1)
  normalize -i "$models" -o "$pout/models.gtf" --tool isoseq_pigeon \
    --counts "$collapse/$cpfx.flnc_count.txt" --count-id-col id --count-val-col 2
}


# --- corrected IsoQuant (v2): fresh, consistent gene DB + poly(A)-trimmed reads -----------
iq_polya_args() {
  # prints the poly(A) arguments this IsoQuant accepts for 3'-trimmed reads
  local help; help=$("$1" --help 2>&1 || true)
  [[ "$IQ_POLYA" != auto ]] && { echo "$IQ_POLYA"; return; }
  if grep -q -- "--polya_trimmed" <<<"$help"; then
    local choices; choices=$(grep -A2 -- "--polya_trimmed" <<<"$help" | grep -o "{[^}]*}" | head -1)
    if [[ -n "$choices" ]]; then
      for c in all stranded; do [[ "$choices" == *"$c"* ]] && { echo "--polya_trimmed $c"; return; }; done
    else echo "--polya_trimmed"; return; fi
  fi
  grep -q -- "--polya_requirement" <<<"$help" && echo "--polya_requirement never"
}
make_iq_gtf() {   # one gene record per SIRV locus, gene_id identical on gene/transcript/exon rows
  local out="$RUN/reference_supplied/isoquant_v2/set4.isoquant_v2.gtf"
  mkdir -p "$(dirname "$out")"
  "$PYBIN" - "$REF_GENERIC" "$out" <<'PY'
import re, sys
from collections import defaultdict
src, dst = sys.argv[1], sys.argv[2]
G = re.compile(r'gene_id "([^"]+)"'); T = re.compile(r'transcript_id "([^"]+)"')
rows, span, strand = [], defaultdict(lambda: [10**12, 0]), {}
for line in open(src):
    if line.startswith("#"): continue
    f = line.rstrip("\n").split("\t")
    if len(f) != 9 or f[2] not in ("transcript", "exon"): continue
    g = G.search(f[8]).group(1); t = T.search(f[8]).group(1)
    gid = f"{g}__{'plus' if f[6] == '+' else 'minus'}"   # one gene per locus and strand
    f[8] = f'gene_id "{gid}"; transcript_id "{t}";'
    rows.append(f); s = span[(f[0], gid)]; s[0] = min(s[0], int(f[3])); s[1] = max(s[1], int(f[4])); strand[(f[0], gid)] = f[6]
with open(dst, "w") as out:
    done = set()
    for f in rows:
        key = (f[0], re.search(r'gene_id "([^"]+)"', f[8]).group(1))
        if key not in done:
            done.add(key); a, b = span[key]
            out.write("\t".join([f[0], "sirv", "gene", str(a), str(b), ".", strand[key], ".", f'gene_id "{key[1]}";']) + "\n")
        out.write("\t".join(f) + "\n")
PY
  echo "$out"
}
run_isoquant_v2() (
  local arm=$1 out="$RUN/$1/isoquant_v2" label="${S}_SIRV_minimap2_${1}_v2"; mkdir -p "$out/raw"
  use_env "$ISOQUANT_ENV"
  local bin models counts polya gtf
  bin=$(command -v isoquant.py || command -v isoquant)
  polya=$(iq_polya_args "$bin"); echo "$polya" > "$out/polya_args.txt"
  models=$(find "$out/raw" -name '*transcript_models.gtf' -size +0 2>/dev/null | head -1)
  if [[ -z "$models" ]]; then
    local -a extra=()
    if [[ "$arm" == reference_supplied ]]; then gtf=$(make_iq_gtf); extra=(--genedb "$gtf" --complete_genedb --genedb_output "$out/raw"); fi
    # shellcheck disable=SC2086
    NUMBA_CACHE_DIR="$HERE/numba_cache" "$bin" --reference "$FASTA" "${extra[@]}" \
      --bam "$MM2_TRIM" --data_type pacbio_ccs --fl_data $polya --threads "$THREADS" \
      --labels "$label" --output "$out/raw" \
      >"$LOG/isoquant_v2_${arm}.stdout.log" 2>"$LOG/isoquant_v2_${arm}.stderr.log"
    models=$(find "$out/raw" -name '*transcript_models.gtf' -size +0 | head -1)
  fi
  grep -h "has no exons" "$LOG/isoquant_v2_${arm}.stdout.log" "$out/raw"/*.log 2>/dev/null | head -3 > "$out/genedb_warnings.txt" || true
  counts=$(find "$out/raw" \( -name '*discovered_transcript_counts.tsv' -o -name '*transcript_model_counts.tsv' \) -size +0 | head -1)
  normalize -i "$models" -o "$out/models.gtf" --tool "isoquant_v2_$arm" --counts "$counts" --count-id-col 1 --count-val-col sum
)

# --- FLAIR without annotation: FLAIR 3 `flair transcriptome` ------------------------------
# `flair transcriptome` refuses to run with neither a GTF nor a junction file, so the
# annotation-free input is a junction BED built from the long-read alignments
# themselves (lib/lr_junctions_bed.py); FLAIR's own --junction_support decides which
# junctions are trusted. No SIRV annotation and no short reads are used.
run_flair_transcriptome() (
  local out="$RUN/annotation_free/flair_transcriptome" prefix="$RUN/annotation_free/flair_transcriptome/flair"; mkdir -p "$out"
  [[ -s "$out/lr_junctions.bed" ]] || "$PYBIN" "$REPO/lib/lr_junctions_bed.py" --bam "$MM2_TRIM" --out "$out/lr_junctions.bed" > "$out/lr_junctions.summary.txt"
  use_env "$FLAIR_ENV"
  if [[ ! -s "${prefix}.isoforms.gtf" ]]; then
    flair transcriptome -b "$MM2_TRIM" -g "$FASTA" -o "$prefix" -t "$THREADS" \
      --junction_bed "$out/lr_junctions.bed" --junction_support "$FLAIR_LR_JUNC_SUPPORT" \
      >"$LOG/flair_transcriptome.stdout.log" 2>"$LOG/flair_transcriptome.stderr.log"
  fi
  local rmap; rmap=$(find "$out" -name '*isoform.read.map.txt' -size +0 | head -1)
  # read.map ids are "<transcript_id>_<gene_id>" (gene_id like SIRV1:1000); strip the gene part
  awk -F'\t' 'BEGIN{OFS="\t"; print "id","count"} {n=split($2,a,","); id=$1; sub(/_[^_]*:[0-9]+$/, "", id); print id,n}' "$rmap" > "$out/counts.tsv"
  printf 'flair_noref_mode\ttranscriptome, junctions from long reads (support >= %s)\n' "$FLAIR_LR_JUNC_SUPPORT" > "$out/method.tsv"
  normalize -i "${prefix}.isoforms.gtf" -o "$out/models.gtf" --tool flair_transcriptome --counts "$out/counts.tsv" --count-id-col 1 --count-val-col 2
)

# A caller that fails must not take the whole sample down: run it in the
# background (so errexit still applies inside it), record the failure, move on.
# eval_arm() scores a missing output as a zero-model outcome and says so.
safe() {
  echo "[caller] $S $*"
  "$@" & local pid=$!
  if ! wait "$pid"; then
    printf '%s\t%s\t%s\n' "$(date '+%F %T')" "$S" "$*" >> "$HERE/caller_failures.tsv"
    echo "[caller] FAILED: $* (see $LOG)" >&2
  fi
}
run_callers() {
  safe run_bambu_one reference_supplied; safe run_bambu_one annotation_free
  safe run_isoquant_v2 reference_supplied; safe run_isoquant_v2 annotation_free
  safe run_flair_one reference_supplied
  if [[ "$FLAIR_NOREF_MODE" == transcriptome ]]; then safe run_flair_transcriptome; else safe run_flair_one annotation_free; fi
  safe run_flames
  safe run_isosceles_one 1; safe run_isosceles_one 50
  safe run_isoseq_pigeon
}

# --- reference-dependent callers against the parser-safe null GTF -----------------------------
run_null_gtf() {
  local A="$RUN/annotation_free"
  ( local out="$A/flames_null_gtf"; mkdir -p "$out/raw"; flames_env; set +e
    Rscript --vanilla "$CALLERS/run_flames_sirv.R" "$MM2_TRIM" "$NULL_GTF" "$FASTA" "$out/raw" "$THREADS" \
      >"$LOG/flames_null_gtf.stdout.log" 2>"$LOG/flames_null_gtf.stderr.log"
    st=$?; set -e; echo "$st" > "$out/exit_status.txt"
    m=$(find "$out/raw" \( -name 'isoform_annotated.filtered.gff3' -o -name 'isoform_annotated.gff3' \) -size +0 2>/dev/null | head -1)
    if [[ $st -eq 0 && -n "$m" ]]; then
      "$PYBIN" "$REPO/lib/extract_gff3_support.py" "$m" "$out/support.tsv"
      "$PYBIN" "$NORMALIZE" -i "$m" -o "$out/models.gtf" --tool flames_null_gtf --counts "$out/support.tsv" --count-id-col transcript_id --count-val-col n_reads
    else zero_gtf "$out/models.gtf" "FLAMES null GTF exit=$st"; fi ) || true
  local mr
  for mr in 1 50; do
    ( local out="$A/isosceles_min${mr}_null_gtf"; mkdir -p "$out/raw"; use_env "$ISOSCELES_ENV"; set +e
      Rscript --vanilla "$CALLERS/run_isosceles_serial.R" "$MM2_TRIM" "$NULL_GTF" "$FASTA" "$out/raw" "$mr" \
        >"$LOG/isosceles_min${mr}_null_gtf.stdout.log" 2>"$LOG/isosceles_min${mr}_null_gtf.stderr.log"
      st=$?; set -e; echo "$st" > "$out/exit_status.txt"
      if [[ $st -eq 0 && -s "$out/raw/isosceles.gtf" ]]; then
        "$PYBIN" "$NORMALIZE" -i "$out/raw/isosceles.gtf" -o "$out/models.gtf" --tool isosceles_null_gtf --counts "$out/raw/counts.tsv" --count-id-col 1 --count-val-col 2
      else zero_gtf "$out/models.gtf" "Isosceles min$mr null GTF exit=$st"; fi ) || true
  done
  run_pigeon_null_gtf
}
run_pigeon_null_gtf() {
  local A="$RUN/annotation_free"
  ( local collapse="$A/isoseq_collapse" cpfx=sirv_isoseq_pbmm2_nogates_051
    local out="$A/isoseq_pigeon_null_gtf" ppfx=sirv_pigeon_null_gtf_051; mkdir -p "$out/raw"
    cp -f "$collapse/$cpfx.gff" "$out/raw/collapsed.gff"; cp -f "$NULL_GTF" "$out/raw/reference.gtf"
    set +e
    ( cd "$out/raw"
      "$PIGEON" prepare collapsed.gff && "$PIGEON" prepare reference.gtf && \
      "$PIGEON" classify collapsed.sorted.gff reference.sorted.gtf "$FASTA" --fl "$collapse/$cpfx.flnc_count.txt" -o "$ppfx" && \
      "$PIGEON" filter "${ppfx}_classification.txt" --isoforms collapsed.sorted.gff
    ) >"$LOG/pigeon_null_gtf.stdout.log" 2>"$LOG/pigeon_null_gtf.stderr.log"
    st=$?; set -e; echo "$st" > "$out/exit_status.txt"
    m=$(find "$out/raw" -name '*filtered_lite.gff' -size +0 2>/dev/null | head -1)
    if [[ $st -eq 0 && -n "$m" ]]; then
      "$PYBIN" "$NORMALIZE" -i "$m" -o "$out/models.gtf" --tool isoseq_pigeon_null_gtf --counts "$collapse/$cpfx.flnc_count.txt" --count-id-col id --count-val-col 2
    else zero_gtf "$out/models.gtf" "Pigeon null GTF exit=$st"; fi ) || true
}

# --- post-hoc 3' collapse from the native 30 bp output ----------------------------------------
run_posthoc() {
  local arm n t base out
  for arm in reference_supplied annotation_free; do
    base="$RUN/$arm/flightcollapse_051/end3_${POSTHOC_BASE_TOL}/models.gtf"; need_file "$base"
    for n in $POSTHOC_TOLS; do
      out="$HERE/posthoc_3p/$arm/end3_$n"; mkdir -p "$out"
      "$PYBIN" "$REPO/lib/posthoc_end3_collapse.py" "$base" "$out/models.gtf" --end3 "$n" --end5 "$POSTHOC_END5" > "$out/stats.tsv"
      for t in $SUPPORT_THRESHOLDS; do
        "$PYBIN" "$REPO/lib/filter_normalized_gtf.py" "$out/models.gtf" "$out/models.ge$t.gtf" --min-reads "$t" >/dev/null
      done
    done
  done
}

# --- evaluation ---------------------------------------------------------------------------------
ref_specs=(
  "Bambu|reference_supplied/bambu" "IsoQuant|reference_supplied/isoquant_v2" "FLAIR|reference_supplied/flair"
  "FLAMES|reference_supplied/flames" "Isosceles_min1|reference_supplied/isosceles_min1"
  "Isosceles_min50|reference_supplied/isosceles_min50" "IsoSeq_Pigeon|reference_supplied/isoseq_pigeon")
FLAIR_NOREF_DIR=$([[ "$FLAIR_NOREF_MODE" == transcriptome ]] && echo flair_transcriptome || echo flair)
denovo_specs=(
  "Bambu|annotation_free/bambu" "IsoQuant|annotation_free/isoquant_v2" "FLAIR|annotation_free/${FLAIR_NOREF_DIR}"
  "IsoSeq_collapse|annotation_free/isoseq_collapse")
null_specs=(
  "FLAMES_nullGTF|annotation_free/flames_null_gtf" "Isosceles_min1_nullGTF|annotation_free/isosceles_min1_null_gtf"
  "Isosceles_min50_nullGTF|annotation_free/isosceles_min50_null_gtf" "IsoSeq_Pigeon_nullGTF|annotation_free/isoseq_pigeon_null_gtf")

evaluate() { "$PYBIN" "$EVALUATE" --truth "$TRUTH" --bam "$MM2_TRIM" --fuzzy 5 "$@" > /dev/null; }

# eval_arm ARM SUPPORT(native|geT) OUTPREFIX SPEC...
eval_arm() {
  local arm=$1 sup=$2 pfx=$3; shift 3
  local -a preds=(); local spec label src dst tol
  for spec in "$@"; do
    label=${spec%%|*}; src="$RUN/${spec#*|}/models.gtf"
    if [[ ! -e "$src" ]]; then
      mkdir -p "$(dirname "$src")"; zero_gtf "$src" "$label produced no output (see caller_failures.tsv)"
      printf '%s\t%s\n' "$arm" "$label" >> "$HERE/missing_outputs.tsv"
    fi
    if [[ "$sup" == native ]]; then dst=$src
    else dst="$FILT/$sup/$arm/$label.gtf"; mkdir -p "$(dirname "$dst")"
      "$PYBIN" "$REPO/lib/filter_normalized_gtf.py" "$src" "$dst" --min-reads "${sup#ge}" >/dev/null; fi
    preds+=(--prediction "$label=$dst")
  done
  for tol in $TOLS; do
    label="FlightCollapse_051_end3_${tol}"; src="$RUN/$arm/flightcollapse_051/end3_$tol/models.gtf"
    if [[ "$sup" == native ]]; then dst=$src
    else dst="$FILT/$sup/$arm/$label.gtf"; mkdir -p "$(dirname "$dst")"
      "$PYBIN" "$REPO/lib/filter_normalized_gtf.py" "$src" "$dst" --min-reads "${sup#ge}" >/dev/null; fi
    preds+=(--prediction "$label=$dst")
  done
  evaluate "${preds[@]}" --out-prefix "$EVAL/$pfx.$sup"
}
# labels and the "complete" set (de novo + null-GTF + post-hoc) match sirv_051 exactly
eval_posthoc() {
  local arm=$1 sup=$2 pfx=${3:-$1.posthoc3p} n f; shift 3 2>/dev/null || shift $#
  local -a preds=()
  for n in $POSTHOC_TOLS; do
    f="$HERE/posthoc_3p/$arm/end3_$n/models.gtf"; [[ "$sup" != native ]] && f="${f%.gtf}.$sup.gtf"
    preds+=(--prediction "FlightCollapse_posthoc3p_${n}=$f")
  done
  preds+=("$@")
  evaluate "${preds[@]}" --out-prefix "$EVAL/$pfx.$sup"
}
# extra (non-FC) predictions for the complete annotation-free set, filtered like eval_arm
complete_preds() {
  local sup=$1 spec label src dst; shift
  for spec in "$@"; do
    label=${spec%%|*}; src="$RUN/${spec#*|}/models.gtf"
    if [[ ! -e "$src" ]]; then mkdir -p "$(dirname "$src")"; zero_gtf "$src" "$label produced no output"; fi
    if [[ "$sup" == native ]]; then dst=$src
    else dst="$FILT/$sup/annotation_free/$label.gtf"; mkdir -p "$(dirname "$dst")"
      "$PYBIN" "$REPO/lib/filter_normalized_gtf.py" "$src" "$dst" --min-reads "${sup#ge}" >/dev/null; fi
    printf '%s\n' "--prediction" "$label=$dst"
  done
}
evaluate_all() {
  local sup
  for sup in native $(printf 'ge%s ' $SUPPORT_THRESHOLDS); do
    echo "[evaluate] $S support=$sup"
    eval_arm reference_supplied "$sup" reference_supplied "${ref_specs[@]}"
    eval_arm annotation_free "$sup" annotation_free "${denovo_specs[@]}"
    eval_posthoc reference_supplied "$sup" reference_supplied.posthoc3p
    eval_posthoc annotation_free "$sup" annotation_free.posthoc3p
    mapfile -t extra < <(complete_preds "$sup" "${denovo_specs[@]}" "${null_specs[@]}")
    eval_posthoc annotation_free "$sup" annotation_free.complete "${extra[@]}"
  done
}


# --- FlightCollapse 0.6.0: built-in 3' consolidation + sub-chain filter --------------------
run_fc060() {
  local arm
  for arm in reference_supplied annotation_free; do run_fc060_arm "$arm"; done
}
run_fc060_arm() {
  [[ -x "$FC060" ]] || { echo "[fc060] $FC060 not installed -- skipping"; return 0; }
  "$FC060" --version 2>&1 | grep -q '0\.6\.' || { echo "[fc060] $FC060 is not FlightCollapse 0.6.x ($("$FC060" --version 2>&1 | head -1))" >&2; return 1; }
  local arm=$1 n ann out prefix
  [[ "$arm" == reference_supplied ]] && ann=$REF_FC || ann=$EMPTY
    for n in $FC060_TOLS; do
      out="$RUN/$arm/flightcollapse_060/N$n"; prefix="fc060_${arm}_N$n"; mkdir -p "$out"
      if [[ ! -s "$out/$prefix.gff" ]]; then
        "$FC060" run -b "$MM2_UNTRIM" -g "$ann" -f "$FASTA" -o "$out" -p "$prefix" \
          --sample-type minimal --no-strict \
          --set gates.min_aln_coverage=0 --set gates.min_aln_identity=0 \
          --end3-tolerance "$n" --set parallel.workers="$FC_WORKERS" \
          >"$LOG/${prefix}.stdout.log" 2>"$LOG/${prefix}.stderr.log"
      fi
      normalize -i "$out/$prefix.gff" -o "$out/models.gtf" --tool flightcollapse_060
    done
}
eval_fc060() {
  [[ -x "$FC060" ]] || return 0
  local arm sup n src dst; local -a preds
  for sup in native $(printf 'ge%s ' $SUPPORT_THRESHOLDS); do
    for arm in reference_supplied annotation_free; do
      preds=()
      for n in $FC060_TOLS; do
        src="$RUN/$arm/flightcollapse_060/N$n/models.gtf"; [[ -s "$src" ]] || continue
        if [[ "$sup" == native ]]; then dst=$src
        else dst="$FILT/$sup/$arm/FlightCollapse_060_N$n.gtf"; mkdir -p "$(dirname "$dst")"
          "$PYBIN" "$REPO/lib/filter_normalized_gtf.py" "$src" "$dst" --min-reads "${sup#ge}" >/dev/null; fi
        preds+=(--prediction "FlightCollapse_060_N${n}=$dst")
      done
      (( ${#preds[@]} )) && evaluate "${preds[@]}" --out-prefix "$EVAL/$arm.fc060.$sup"
    done
  done
}

# --- hold-out benchmark: every reference-guided caller on the reduced annotation ----------
run_holdout() {
  [[ -n "${HOLDOUT:-}" ]] || { echo "phase holdout needs HOLDOUT=f1|f2|f3" >&2; exit 2; }
  need_file "$REF_FC"; need_file "$REF_GENERIC"
  # Iso-Seq collapse never sees the annotation: reuse this sample's collapse, rerun only Pigeon
  local c="$RUN/annotation_free/isoseq_collapse" src="$MAIN_RUN/annotation_free/isoseq_collapse" f
  mkdir -p "$c"
  for f in sirv_isoseq_pbmm2_nogates_051.gff sirv_isoseq_pbmm2_nogates_051.flnc_count.txt; do
    if [[ ! -s "$c/$f" && -s "$src/$f" ]]; then cp "$src/$f" "$c/$f"; fi
  done
  safe run_fc_one reference_supplied "$POSTHOC_BASE_TOL"
  safe run_fc060_arm reference_supplied
  safe run_bambu_one reference_supplied
  safe run_isoquant_v2 reference_supplied
  safe run_flair_one reference_supplied
  safe run_flair_transcriptome_ref
  safe run_flames
  safe run_isosceles_one 1; safe run_isosceles_one 50
  safe run_isoseq_pigeon
  holdout_eval
}
# FLAIR 3's own one-step workflow with the annotation, plus a junction BED from the
# long reads (support >= 3, as in 03_flair_noref.sh). `flair correct` alone only
# keeps junctions present in the annotation, so it cannot report a new junction.
run_flair_transcriptome_ref() (
  local out="$RUN/reference_supplied/flair_transcriptome" prefix="$RUN/reference_supplied/flair_transcriptome/flair"
  mkdir -p "$out"
  [[ -s "$out/lr_junctions.bed" ]] || "$PYBIN" "$REPO/lib/lr_junctions_bed.py" --bam "$MM2_TRIM" --out "$out/lr_junctions.bed" > "$out/lr_junctions.summary.txt"
  use_env "$FLAIR_ENV"
  if [[ ! -s "${prefix}.isoforms.gtf" ]]; then
    flair transcriptome -b "$MM2_TRIM" -g "$FASTA" -f "$REF_GENERIC" -o "$prefix" -t "$THREADS" \
      --junction_bed "$out/lr_junctions.bed" --junction_support "${FLAIR_LR_JUNC_SUPPORT:-3}" \
      >"$LOG/flair_transcriptome_ref.stdout.log" 2>"$LOG/flair_transcriptome_ref.stderr.log"
  fi
  local rmap; rmap=$(find "$out" -name '*isoform.read.map.txt' -size +0 | head -1)
  awk -F'\t' 'BEGIN{OFS="\t"; print "id","count"} {n=split($2,a,","); id=$1; sub(/_[^_]*:[0-9]+$/, "", id); sub(/_SIRV[0-9]+$/, "", id); print id,n}' "$rmap" > "$out/counts.tsv"
  normalize -i "${prefix}.isoforms.gtf" -o "$out/models.gtf" --tool flair_transcriptome_ref --counts "$out/counts.tsv" --count-id-col 1 --count-val-col 2
)
holdout_eval() {
  local R="$RUN/reference_supplied" n
  local -a p=(--pred "FlightCollapse_051_end3_${POSTHOC_BASE_TOL}=$R/flightcollapse_051/end3_${POSTHOC_BASE_TOL}/models.gtf")
  for n in $FC060_TOLS; do p+=(--pred "FlightCollapse_060_N$n=$R/flightcollapse_060/N$n/models.gtf"); done
  p+=(--pred "Bambu=$R/bambu/models.gtf" --pred "IsoQuant=$R/isoquant_v2/models.gtf" --pred "FLAIR=$R/flair_transcriptome/models.gtf" --pred "FLAIR_correct_collapse=$R/flair/models.gtf"
      --pred "FLAMES=$R/flames/models.gtf" --pred "Isosceles_min1=$R/isosceles_min1/models.gtf"
      --pred "Isosceles_min50=$R/isosceles_min50/models.gtf" --pred "IsoSeq_Pigeon=$R/isoseq_pigeon/models.gtf")
  "$PYBIN" "$REPO/lib/holdout_eval.py" --evaluator "$EVALUATE" --truth "$TRUTH" \
    --folds "$HOLDOUT_FOLDS_TSV" --fold "$HOLDOUT" --annotation "$REF_FC" \
    --sample "$S" --out "$EVAL/holdout.summary.json" "${p[@]}"
}

length_bias() {
  # read-level diagnostics only; a failure here is logged and never stops the sample
  local pfx="$EVAL/read_fidelity/minimap2_trim3p"; mkdir -p "$EVAL/read_fidelity"
  "$ANALYSIS_PYBIN" "$REPO/lib/classify_sirv_read_fidelity.py" --bam "$MM2_TRIM" --truth "$TRUTH" --fuzzy 5 --out-prefix "$pfx" \
    || { printf '%s\t%s\t%s\n' "$(date '+%F %T')" "$S" "length_bias classify" >> "$HERE/caller_failures.tsv"; return 0; }
  MPLCONFIGDIR="$HERE/mplconfig" "$ANALYSIS_PYBIN" "$REPO/lib/analyze_sirv_length_artifacts.py" \
    --read-detail "$pfx.read_detail.tsv" --assignments "$X/sirv_assignments.tsv" \
    --out-prefix "$EVAL/read_fidelity/sirv_length_artifacts_minimap2_trim3p" --min-coverage 0 --min-identity 0 \
    || { printf '%s\t%s\t%s\n' "$(date '+%F %T')" "$S" "length_bias analyze (needs scipy+matplotlib in ANALYSIS_PYBIN)" >> "$HERE/caller_failures.tsv"; return 0; }
}

manifest() {
  {
    printf 'field\tvalue\n'
    printf 'sample\t%s\n' "$S"
    printf 'read_set\t%s\n' "$READ_SET"
    printf 'flightcollapse_cli_version\t%s\n' "$("$FC" --version)"
    printf 'flightcollapse_060_cli_version\t%s\n' "$("$FC060" --version 2>/dev/null || echo not installed)"
    printf 'minimap2_version\t%s\n' "$("$MINIMAP2" --version)"
    printf 'isoseq_version\t%s\n' "$("$ISOSEQ" --version 2>&1 | head -1)"
    printf 'pigeon_version\t%s\n' "$("$PIGEON" --version 2>&1 | head -1)"
    printf 'minimap2_untrimmed_bam\t%s\n' "$MM2_UNTRIM"
    printf 'shared_trimmed_bam\t%s\n' "$MM2_TRIM"
    printf 'isoseq_pbmm2_bam\t%s\n' "$PBMM2_BAM"
    printf 'end3_tolerances_bp\t%s\n' "$TOLS"
    printf 'posthoc_tolerances_bp\t%s (base %s bp, 5p window %s bp)\n' "$POSTHOC_TOLS" "$POSTHOC_BASE_TOL" "$POSTHOC_END5"
    printf 'gate_policy\tno additional alignment coverage or identity gate\n'
    printf 'tail_policy\tFlightCollapse untrimmed with coverage_excludes_3p_clip; other minimap2 callers trim only transcript-oriented 3p soft clip\n'
  } > "$HERE/methods_manifest.tsv"
  sha256sum "$MM2_UNTRIM" "$MM2_TRIM" "$MM2_FQ" "$PBMM2_BAM" "$TRUTH" "$FASTA" > "$HERE/input_checksums.sha256"
  for arm in reference_supplied annotation_free; do
    for d in "$RUN/$arm"/*/; do
      [[ -f "$d/exit_status.txt" ]] && printf '%s\t%s\t%s\n' "$arm" "$(basename "$d")" "$(cat "$d/exit_status.txt")"
    done
  done > "$HERE/null_gtf_exit_status.tsv"
}

case "$phase" in
  preflight) preflight ;;
  flightcollapse) preflight; run_flightcollapse ;;
  callers) preflight; run_callers ;;
  fc060) preflight; run_fc060; eval_fc060 ;;
  nullgtf) preflight; run_null_gtf ;;
  holdout) preflight; run_holdout ;;
  holdout_eval) holdout_eval ;;
  isoseq) preflight; safe run_isoseq_pigeon; run_pigeon_null_gtf; evaluate_all ;;
  posthoc) run_posthoc ;;
  evaluate) preflight; evaluate_all ;;
  length) preflight; length_bias ;;
  manifest) manifest ;;
  all) preflight; run_flightcollapse; run_callers; run_null_gtf; run_posthoc; evaluate_all; run_fc060; eval_fc060; length_bias; manifest ;;
  *) echo "usage: $0 SAMPLE {preflight|flightcollapse|callers|fc060|nullgtf|posthoc|evaluate|isoseq|holdout|holdout_eval|length|manifest|all}" >&2; exit 2 ;;
esac
echo "[$(date '+%F %T')] [$S] phase=$phase done"
