#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# End-to-end processing for the four merged PB562 retinal-organoid BAMs.
#
# Stages per sample:
#   1. BD Rhapsody barcode/UMI identification
#   2. terminal soft-clip trimming, exact-UMI PCR deduplication, and
#      re-materialisation of the selected founders from the original BAM
#   3. GENCODE v49 gene matrix
#   4. GENCODE v49 two-pass isoform matrix (splice chain, then best match)
#   5. FlightCollapse 0.6.3 on the soft-clip-preserving deduplicated BAM
#   6. joint GENCODE v49 + FlightCollapse catalogue and two-pass matrix
#
# Two complete sample pipelines run concurrently by default. Every expensive
# stage has a validated .done marker, so the command is safe to resume.
#
# Usage:
#   bash run_latest_retinal_organoids.sh check
#   bash run_latest_retinal_organoids.sh run
#   bash run_latest_retinal_organoids.sh run BD117c BD132
#   bash run_latest_retinal_organoids.sh status
#
# Common overrides:
#   SAMPLE_JOBS=2 BARCODE_THREADS=16 MATRIX_THREADS=4 FC_WORKERS=4 bash ... run
#   OUT_ROOT=/other/absolute/path bash ... run
#   DRY_RUN=1 bash ... run
set -Eeuo pipefail

SAMPLES_ALL=(BD117c BD132 BD154 BD180c)
INPUT_ROOT="${INPUT_ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/aligned_merged}"
OUT_ROOT="${OUT_ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_merged_20261007}"

BARCODE_PY="${BARCODE_PY:-${FLIGHTSEQ_ROOT}/00_preprocessing/03_barcodes_umis_dedup/barcode_umi_finder_ver2.py}"
CLS_SETS="${CLS_SETS:-${FLIGHTSEQ_DATA}/extracted_cls_sets.pkl}"
TRIM_PY="${TRIM_PY:-${FLIGHTSEQ_ROOT}/00_preprocessing/03_barcodes_umis_dedup/trim_softclips_fast.py}"
DEDUP_PY="${DEDUP_PY:-${FLIGHTSEQ_ROOT}/00_preprocessing/03_barcodes_umis_dedup/dedup_external_umi_bam_fast.py}"
DEDUP_BASE="${DEDUP_BASE:-${FLIGHTSEQ_ROOT}/00_preprocessing/03_barcodes_umis_dedup/dedup_external_umi_bam.py}"
GENE_PY="${GENE_PY:-${FLIGHTSEQ_ROOT}/00_preprocessing/05_hybrid_splice_chain_matrix/umi_corrected_gene_matrix_builder_bestmatch.py}"
MATRIX_DIR="${MATRIX_DIR:-${FLIGHTSEQ_ROOT}/00_preprocessing/05_hybrid_splice_chain_matrix}"
GENCODE_PY="${GENCODE_PY:-$MATRIX_DIR/isoform_matrix_builder_gencode.py}"
JOINT_PY="${JOINT_PY:-$MATRIX_DIR/isoform_matrix_builder_joint.py}"
MERGER_PY="${MERGER_PY:-$MATRIX_DIR/build_merged_catalogue.py}"

BARCODE_PYTHON="${BARCODE_PYTHON:-python}"
MATRIX_PYTHON="${MATRIX_PYTHON:-python}"
FC="${FC:-flightcollapse}"
SAMTOOLS="${SAMTOOLS:-samtools}"

# v49 is deliberately used for both standalone matrix stages and the GENCODE
# side of the joint catalogue. FlightCollapse reuses the established organoid
# setup, whose collapse reference is v44.
GENCODE_V49="${GENCODE_V49:-${FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf}"
FC_GTF="${FC_GTF:-${FLIGHTSEQ_DATA}/references/gencode.v44.annotation.gtf}"
GENOME="${GENOME:-${FLIGHTSEQ_DATA}/references/GRCh38.primary_assembly.genome.fa}"
POLYA_BED="${POLYA_BED:-${FLIGHTSEQ_DATA}/references/polyasite/atlas.clusters.2.0.GRCh38.96.bed.gz}"
CAGE_BED="${CAGE_BED:-${FLIGHTSEQ_DATA}/references/cage/hg38_fair+new_CAGE_peaks_phase1and2.bed.gz}"
ORG_LIBS="${ORG_LIBS:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/junctions/retinal_allweeks.shared_junctions.libraries.tsv}"

SAMPLE_JOBS="${SAMPLE_JOBS:-2}"
BARCODE_THREADS="${BARCODE_THREADS:-16}"
TRIM_THREADS="${TRIM_THREADS:-4}"
DEDUP_THREADS="${DEDUP_THREADS:-16}"
DEDUP_IO_THREADS="${DEDUP_IO_THREADS:-4}"
DEDUP_SORT_MEMORY="${DEDUP_SORT_MEMORY:-8G}"
MATRIX_THREADS="${MATRIX_THREADS:-4}"
FC_WORKERS="${FC_WORKERS:-4}"
DRY_RUN="${DRY_RUN:-0}"

CONTIGS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 \
         chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)

say()  { printf '[organoid %s] %s\n' "$(date +%H:%M:%S)" "$*"; }
warn() { printf '[organoid] WARNING: %s\n' "$*" >&2; }
die()  { printf '[organoid] ERROR: %s\n' "$*" >&2; exit 1; }

is_uint() { [[ "$1" =~ ^[0-9]+$ ]] && [ "$1" -ge 1 ]; }

known_sample() {
  local wanted=$1 sample
  for sample in "${SAMPLES_ALL[@]}"; do
    [ "$wanted" = "$sample" ] && return 0
  done
  return 1
}

input_bam() {
  printf '%s/%s.fltnc.pass1_plus_reseq.minimap2_allweeks_junc.aligned.bam\n' \
    "$INPUT_ROOT" "$1"
}
sample_root() { printf '%s/samples/%s\n' "$OUT_ROOT" "$1"; }
barcode_tsv() { printf '%s/barcode/%s_strict_barcode_umi.tsv\n' "$(sample_root "$1")" "$1"; }
pre_dir()     { printf '%s/preprocess\n' "$(sample_root "$1")"; }
trimmed_bam() { printf '%s/%s.softclip_trimmed.bam\n' "$(pre_dir "$1")" "$1"; }
dedup_prefix(){ printf '%s/%s.dedup\n' "$(pre_dir "$1")" "$1"; }
dedup_bam()   { printf '%s.aligned.trimmed.bam\n' "$(dedup_prefix "$1")"; }
dedup_names() { printf '%s.selected_read_names.txt\n' "$(dedup_prefix "$1")"; }
untrim_bam()  { printf '%s.untrimmed.bam\n' "$(dedup_prefix "$1")"; }
matrix_root() { printf '%s/matrices\n' "$(sample_root "$1")"; }
fc_dir()      { printf '%s/flightcollapse_063\n' "$(sample_root "$1")"; }
log_dir()     { printf '%s/logs\n' "$(sample_root "$1")"; }
state_dir()   { printf '%s/state\n' "$(sample_root "$1")"; }
done_flag()   { printf '%s/%s.done\n' "$(state_dir "$1")" "$2"; }

run_logged() {
  local log=$1; shift
  printf '+ ' > "$log.command"
  printf '%q ' "$@" >> "$log.command"
  printf '\n' >> "$log.command"
  if [ "$DRY_RUN" = 1 ]; then
    cat "$log.command"
    return 0
  fi
  "$@" > "$log" 2>&1
}

require_file() { [ -s "$1" ] || { warn "missing or empty: $1"; return 1; }; }

validate_barcode() {
  local tsv=$1
  [ -s "$tsv" ] || return 1
  awk -F '\t' 'NR==1 {
    for (i=1;i<=NF;i++) have[$i]=1
    exit !(have["cell_barcode"] && have["umi"] && have["barcode_umi"] && have["read_name"])
  }' "$tsv" || return 1
  [ "$(wc -l < "$tsv")" -gt 1 ]
}

validate_bam() {
  local bam=$1
  [ -s "$bam" ] && { [ -s "$bam.bai" ] || [ -s "${bam%.bam}.bai" ]; } \
    && "$SAMTOOLS" quickcheck -v "$bam"
}

validate_gene() {
  local p=$1
  [ -s "${p}_umi_corrected_matrix.mtx" ] && [ -s "${p}_genes.txt" ] \
    && [ -s "${p}_cells.txt" ] && [ -s "${p}_summary.txt" ]
}

validate_isoform() {
  local p=$1
  [ -s "${p}_umi_corrected_isoform_matrix.mtx" ] && [ -s "${p}_cells.txt" ] \
    && [ -s "${p}_isoforms.txt" ] && [ -s "${p}_assignment_report.tsv" ] \
    && [ -s "${p}_isoform_reason_counts.tsv" ] \
    && [ -s "${p}_umi_correction_summary.txt" ]
}

validate_fc() {
  local sample=$1 d=$2
  [ -s "$d/$sample.qc.json" ] && [ -s "$d/$sample.config.json" ] \
    && [ -s "$d/$sample.gtf" ] && [ -s "$d/$sample.models.tsv" ] \
    && [ -s "$d/$sample.flnc_count.txt" ] || return 1
  "$MATRIX_PYTHON" - "$d/$sample.config.json" <<'PY' >/dev/null
import json, sys
c = json.load(open(sys.argv[1]))
p = c.get("posthoc") or {}
assert p.get("enabled") is True
assert p.get("end3_tolerance") == 200
assert p.get("end5_window") == -1
assert p.get("subchain_filter") is True
assert float(p.get("subchain_ratio")) == 2.0
PY
}

validate_joint() {
  local p=$1
  validate_isoform "$p" && [ -s "${p}_source_assignment_report.tsv" ] \
    && [ -s "${p}_merged_catalogue.gtf" ] \
    && [ -s "${p}_merged_catalogue_merge_verdicts.tsv" ]
}

preflight() {
  local rc=0 sample bam order got
  local -a required=(
    "$BARCODE_PY" "$CLS_SETS" "$TRIM_PY" "$DEDUP_PY" "$DEDUP_BASE"
    "$GENE_PY" "$GENCODE_PY" "$JOINT_PY" "$MERGER_PY"
    "$GENCODE_V49" "$FC_GTF" "$GENOME" "$GENOME.fai"
    "$POLYA_BED" "$CAGE_BED" "$ORG_LIBS"
  )
  for path in "${required[@]}"; do require_file "$path" || rc=1; done
  for tool in "$BARCODE_PYTHON" "$MATRIX_PYTHON" "$FC" "$SAMTOOLS"; do
    command -v "$tool" >/dev/null || { warn "executable not found: $tool"; rc=1; }
  done

  got=$("$FC" --version 2>/dev/null | awk 'NR==1 {print $2}')
  [ "$got" = 0.6.3 ] || { warn "FlightCollapse reports '${got:-unknown}', expected 0.6.3"; rc=1; }
  "$BARCODE_PYTHON" -c 'import matplotlib, numpy, pysam' \
    || { warn "barcode/preprocessing Python dependencies are incomplete"; rc=1; }
  "$MATRIX_PYTHON" -c 'import intervaltree, numpy, pandas, pysam, scipy' \
    || { warn "matrix Python dependencies are incomplete"; rc=1; }

  while IFS=$'\t' read -r unit sj; do
    [ "$unit" = library_unit ] && continue
    [ -z "${sj:-}" ] || require_file "$sj" || rc=1
  done < "$ORG_LIBS"

  for sample in "${SELECTED[@]}"; do
    bam=$(input_bam "$sample")
    require_file "$bam" || { rc=1; continue; }
    require_file "$bam.bai" || rc=1
    "$SAMTOOLS" quickcheck -v "$bam" || { warn "$sample: BAM quickcheck failed"; rc=1; }
    order=$("$SAMTOOLS" view -H "$bam" | awk -F '\t' '$1=="@HD" {for(i=1;i<=NF;i++) if($i~/^SO:/) print substr($i,4)}')
    [ "$order" = coordinate ] || { warn "$sample: expected coordinate sort, got '${order:-unknown}'"; rc=1; }
  done

  is_uint "$SAMPLE_JOBS" || { warn "SAMPLE_JOBS must be a positive integer"; rc=1; }
  for value in "$BARCODE_THREADS" "$TRIM_THREADS" "$DEDUP_THREADS" \
               "$DEDUP_IO_THREADS" "$MATRIX_THREADS" "$FC_WORKERS"; do
    is_uint "$value" || { warn "thread/worker values must be positive integers"; rc=1; }
  done
  [ "$OUT_ROOT" != / ] && [[ "$OUT_ROOT" = /* ]] \
    || { warn "OUT_ROOT must be an absolute path other than /"; rc=1; }

  [ "$rc" -eq 0 ] || return 1
  say "preflight OK for ${#SELECTED[@]} sample(s)"
  say "reference matrices: $GENCODE_V49"
  say "FlightCollapse: $FC (0.6.3; established v44 organoid setup)"
  say "output root: $OUT_ROOT"
}

stage_barcode() {
  local sample=$1 bam out dir log tmp knee_tmp
  bam=$(input_bam "$sample"); out=$(barcode_tsv "$sample")
  dir=$(dirname "$out"); log=$(log_dir "$sample")/01_barcode_umi.log
  if [ -f "$(done_flag "$sample" 01_barcode)" ] && validate_barcode "$out"; then
    say "$sample: [have] barcode/UMI table"; return
  fi
  mkdir -p "$dir" "$(log_dir "$sample")" "$(state_dir "$sample")" "$OUT_ROOT/.mplconfig"
  tmp="$out.partial.$BASHPID"; knee_tmp="$dir/.${sample}.partial.$BASHPID"
  rm -f -- "$tmp" "${knee_tmp}_knee.png" "${knee_tmp}_knee_data.tsv"
  say "$sample: 1/6 barcode/UMI identification (${BARCODE_THREADS} workers)"
  if ! MPLCONFIGDIR="$OUT_ROOT/.mplconfig" run_logged "$log" \
      "$BARCODE_PYTHON" -u "$BARCODE_PY" "$bam" "$CLS_SETS" \
      -o "$tmp" -t "$BARCODE_THREADS" --knee-prefix "$knee_tmp" \
      --source-name "$(basename "$bam")"; then
    rm -f -- "$tmp"
    die "$sample: barcode/UMI stage failed; see $log"
  fi
  if [ "$DRY_RUN" = 1 ]; then return; fi
  validate_barcode "$tmp" || die "$sample: invalid barcode output: $tmp"
  mv -- "$tmp" "$out"
  [ ! -f "${knee_tmp}_knee.png" ] || mv -- "${knee_tmp}_knee.png" "$dir/${sample}_knee.png"
  [ ! -f "${knee_tmp}_knee_data.tsv" ] || mv -- "${knee_tmp}_knee_data.tsv" "$dir/${sample}_knee_data.tsv"
  touch "$(done_flag "$sample" 01_barcode)"
}

stage_preprocess() {
  local sample=$1 src bc pdir trim pfx dbam names ubam ldir tmp n_names n_keep
  src=$(input_bam "$sample"); bc=$(barcode_tsv "$sample"); pdir=$(pre_dir "$sample")
  trim=$(trimmed_bam "$sample"); pfx=$(dedup_prefix "$sample")
  dbam=$(dedup_bam "$sample"); names=$(dedup_names "$sample"); ubam=$(untrim_bam "$sample")
  ldir=$(log_dir "$sample"); mkdir -p "$pdir" "$ldir" "$(state_dir "$sample")"

  if [ -f "$(done_flag "$sample" 02_trim)" ] && validate_bam "$trim"; then
    say "$sample: [have] soft-clip-trimmed BAM"
  else
    [ ! -e "$trim" ] || die "$sample: trimmed BAM exists without a valid checkpoint: $trim"
    tmp="$trim.partial.$BASHPID"
    say "$sample: 2a/6 soft-clip trimming (${TRIM_THREADS} I/O threads)"
    run_logged "$ldir/02a_trim_softclips.log" "$BARCODE_PYTHON" -u "$TRIM_PY" \
      --bam "$src" --output "$tmp" --threads "$TRIM_THREADS" \
      || die "$sample: trimming failed; see $ldir/02a_trim_softclips.log"
    if [ "$DRY_RUN" = 1 ]; then return; fi
    "$SAMTOOLS" quickcheck -v "$tmp" || die "$sample: trimmed BAM quickcheck failed"
    mv -- "$tmp" "$trim"
    "$SAMTOOLS" index -@ "$DEDUP_THREADS" "$trim"
    touch "$(done_flag "$sample" 02_trim)"
  fi

  if [ -f "$(done_flag "$sample" 02_dedup)" ] \
     && validate_bam "$dbam" && [ -s "$names" ] && [ -s "$pfx.qc.tsv" ]; then
    say "$sample: [have] trimmed deduplicated BAM"
  else
    if compgen -G "$pfx.aligned*" >/dev/null || [ -e "$names" ] || [ -e "$pfx.qc.tsv" ]; then
      die "$sample: partial dedup products exist at $pfx.*; inspect before retrying"
    fi
    say "$sample: 2b/6 exact-UMI PCR deduplication (${DEDUP_THREADS} sort threads)"
    PATH="$(dirname "$SAMTOOLS"):$(dirname "$BARCODE_PYTHON"):$PATH" \
      run_logged "$ldir/02b_dedup.log" "$BARCODE_PYTHON" -u "$DEDUP_PY" \
      --bam "$trim" --umi-tsv "$bc" --prefix "$pfx" \
      --tmpdir "$pdir/.dedup_tmp" --threads "$DEDUP_THREADS" \
      --io-threads "$DEDUP_IO_THREADS" --sort-memory "$DEDUP_SORT_MEMORY" \
      --lookup-batch 50000 --min-aln-coverage 0.90 \
      --min-aln-identity 0.95 --max-5p-softclip 200 \
      || die "$sample: deduplication failed; see $ldir/02b_dedup.log"
    if [ "$DRY_RUN" = 1 ]; then return; fi
    validate_bam "$dbam" || die "$sample: invalid trimmed deduplicated BAM"
    [ -s "$names" ] && [ -s "$pfx.qc.tsv" ] || die "$sample: dedup metadata missing"
    rm -rf -- "$pdir/.dedup_tmp"
    touch "$(done_flag "$sample" 02_dedup)"
  fi

  if [ -f "$(done_flag "$sample" 02_untrimmed)" ] && validate_bam "$ubam"; then
    say "$sample: [have] untrimmed deduplicated founder BAM"
  else
    [ ! -e "$ubam" ] && [ ! -e "$ubam.partial" ] \
      || die "$sample: partial untrimmed founder BAM exists: $ubam"
    say "$sample: 2c/6 re-materialising founders with soft clips preserved"
    if [ "$DRY_RUN" = 1 ]; then
      printf '+ %q view -@ %q -N %q -F 2308 -b -o %q %q\n' \
        "$SAMTOOLS" "$DEDUP_THREADS" "$names" "$ubam.partial" "$src"
      return
    fi
    "$SAMTOOLS" view -@ "$DEDUP_THREADS" -N "$names" -F 2308 -b \
      -o "$ubam.partial" "$src" > "$ldir/02c_untrimmed.log" 2>&1 \
      || die "$sample: founder re-materialisation failed; see $ldir/02c_untrimmed.log"
    n_names=$(wc -l < "$names")
    n_keep=$("$SAMTOOLS" view -c -F 2308 "$ubam.partial")
    [ "$n_names" = "$n_keep" ] \
      || die "$sample: founder count mismatch: $n_names names, $n_keep BAM records"
    mv -- "$ubam.partial" "$ubam"
    "$SAMTOOLS" index -@ "$DEDUP_THREADS" "$ubam"
    validate_bam "$ubam" || die "$sample: invalid untrimmed deduplicated BAM"
    touch "$(done_flag "$sample" 02_untrimmed)"
  fi
}

stage_gene() {
  local sample=$1 out log
  out=$(matrix_root "$sample")/gene/${sample}_gene
  log=$(log_dir "$sample")/03_gene_matrix.log
  if [ -f "$(done_flag "$sample" 03_gene)" ] && validate_gene "$out"; then
    say "$sample: [have] GENCODE v49 gene matrix"; return
  fi
  mkdir -p "$(dirname "$out")"
  say "$sample: 3/6 GENCODE v49 gene matrix"
  run_logged "$log" "$MATRIX_PYTHON" -u "$GENE_PY" \
    "$(barcode_tsv "$sample")" "$(untrim_bam "$sample")" "$GENCODE_V49" -o "$out" \
    || die "$sample: gene matrix failed; see $log"
  [ "$DRY_RUN" = 1 ] || { validate_gene "$out" || die "$sample: gene outputs incomplete"; touch "$(done_flag "$sample" 03_gene)"; }
}

stage_gencode() {
  local sample=$1 out log
  out=$(matrix_root "$sample")/gencode/${sample}_gencode
  log=$(log_dir "$sample")/04_gencode_matrix.log
  if [ -f "$(done_flag "$sample" 04_gencode)" ] && validate_isoform "$out"; then
    say "$sample: [have] GENCODE v49 two-pass isoform matrix"; return
  fi
  mkdir -p "$(dirname "$out")"
  say "$sample: 4/6 GENCODE v49 isoforms: exact splice chain, then best match"
  run_logged "$log" "$MATRIX_PYTHON" -u "$GENCODE_PY" \
    "$(barcode_tsv "$sample")" "$(untrim_bam "$sample")" "$GENCODE_V49" \
    -o "$out" -t "$MATRIX_THREADS" --fallback-tiers bestmatch \
    || die "$sample: GENCODE isoform matrix failed; see $log"
  [ "$DRY_RUN" = 1 ] || { validate_isoform "$out" || die "$sample: GENCODE outputs incomplete"; touch "$(done_flag "$sample" 04_gencode)"; }
}

stage_flightcollapse() {
  local sample=$1 out log
  local -a sj=()
  out=$(fc_dir "$sample"); log=$(log_dir "$sample")/05_flightcollapse_063.log
  if [ -f "$(done_flag "$sample" 05_flightcollapse)" ] && validate_fc "$sample" "$out"; then
    say "$sample: [have] FlightCollapse 0.6.3 catalogue"; return
  fi
  if [ -d "$out" ] && find "$out" -mindepth 1 -maxdepth 1 -print -quit | grep -q .; then
    die "$sample: nonempty FlightCollapse output lacks a valid checkpoint: $out"
  fi
  while IFS=$'\t' read -r unit path; do
    [ "$unit" = library_unit ] || [ -z "${path:-}" ] || sj+=("$path")
  done < "$ORG_LIBS"
  mkdir -p "$out"
  say "$sample: 5/6 FlightCollapse 0.6.3 (${FC_WORKERS} contig workers)"
  run_logged "$log" "$FC" run \
    -b "$(untrim_bam "$sample")" -g "$FC_GTF" -f "$GENOME" \
    -u "$(barcode_tsv "$sample")" --polya-bed "$POLYA_BED" \
    --cage-bed "$CAGE_BED" --short-read-sj "${sj[@]}" \
    --sample-type generic -o "$out" -p "$sample" -j "$FC_WORKERS" \
    --contigs "${CONTIGS[@]}" --no-strict \
    --end3-tolerance 200 --end5-window -1 --subchain-ratio 2 \
    --set molecules.umi_hamming=0 \
    --set junctions.use_short_reads_as_anchor=true \
    || die "$sample: FlightCollapse failed; see $log"
  [ "$DRY_RUN" = 1 ] || { validate_fc "$sample" "$out" || die "$sample: FlightCollapse outputs incomplete"; touch "$(done_flag "$sample" 05_flightcollapse)"; }
}

stage_joint() {
  local sample=$1 out fc log
  out=$(matrix_root "$sample")/joint/${sample}_joint
  fc=$(fc_dir "$sample"); log=$(log_dir "$sample")/06_joint_matrix.log
  if [ -f "$(done_flag "$sample" 06_joint)" ] && validate_joint "$out"; then
    say "$sample: [have] joint GENCODE v49 + FlightCollapse matrix"; return
  fi
  mkdir -p "$(dirname "$out")"
  say "$sample: 6/6 joint catalogue and two-pass isoform matrix"
  run_logged "$log" "$MATRIX_PYTHON" -u "$JOINT_PY" \
    "$(barcode_tsv "$sample")" "$(untrim_bam "$sample")" \
    "$fc/$sample.gtf" "$GENCODE_V49" \
    --flightcollapse-models "$fc/$sample.models.tsv" \
    --flightcollapse-support "$fc/$sample.flnc_count.txt" \
    -o "$out" -t "$MATRIX_THREADS" \
    || die "$sample: joint matrix failed; see $log"
  [ "$DRY_RUN" = 1 ] || { validate_joint "$out" || die "$sample: joint outputs incomplete"; touch "$(done_flag "$sample" 06_joint)"; }
}

one_sample() {
  local sample=$1 status_file
  status_file="$(sample_root "$sample")/status.txt"
  mkdir -p "$(sample_root "$sample")" "$(state_dir "$sample")" "$(log_dir "$sample")"
  printf '%s\tRUNNING\tpid=%s\n' "$(date -Is)" "$BASHPID" > "$status_file"
  # Each backgrounded function runs in its own subshell, so an EXIT trap here
  # records failures from `die`, signals, or any unhandled command error.
  trap 'rc=$?; if [ "$rc" -ne 0 ]; then printf "%s\\tFAILED\\texit=%s\\n" "$(date -Is)" "$rc" > "$status_file"; fi' EXIT
  stage_barcode "$sample"
  stage_preprocess "$sample"
  stage_gene "$sample"
  stage_gencode "$sample"
  stage_flightcollapse "$sample"
  stage_joint "$sample"
  if [ "$DRY_RUN" = 1 ]; then
    printf '%s\tDRY_RUN\n' "$(date -Is)" > "$status_file"
    say "$sample: dry run complete"
  else
    printf '%s\tSUCCEEDED\n' "$(date -Is)" > "$status_file"
    say "$sample: complete"
  fi
  trap - EXIT
}

show_status() {
  local sample state last="" n=0
  printf '%-10s %-12s %-7s %s\n' SAMPLE STATE STAGES DETAIL
  for sample in "${SAMPLES_ALL[@]}"; do
    last=""
    n=0
    for step in 01_barcode 02_trim 02_dedup 02_untrimmed 03_gene 04_gencode 05_flightcollapse 06_joint; do
      [ -f "$(done_flag "$sample" "$step")" ] && n=$((n+1))
    done
    if [ -s "$(sample_root "$sample")/status.txt" ]; then
      last=$(tail -1 "$(sample_root "$sample")/status.txt")
      state=$(printf '%s' "$last" | cut -f2)
    elif [ "$n" -gt 0 ]; then state=PARTIAL
    else state=PENDING
    fi
    printf '%-10s %-12s %d/8    %s\n' "$sample" "$state" "$n" "${last:-}"
  done
}

run_selected() {
  local rc=0 running=0 sample
  mkdir -p "$OUT_ROOT"
  exec 9>"$OUT_ROOT/pipeline.lock"
  flock -n 9 || die "another pipeline process holds $OUT_ROOT/pipeline.lock"
  printf '%s\n' "$BASHPID" > "$OUT_ROOT/pipeline.pid"
  printf '%s\n' "${SELECTED[@]}" > "$OUT_ROOT/selected_samples.txt"
  say "running ${#SELECTED[@]} sample(s), at most $SAMPLE_JOBS concurrently"
  for sample in "${SELECTED[@]}"; do
    one_sample "$sample" &
    running=$((running+1))
    if [ "$running" -ge "$SAMPLE_JOBS" ]; then
      wait -n || rc=1
      running=$((running-1))
    fi
  done
  while [ "$running" -gt 0 ]; do
    wait -n || rc=1
    running=$((running-1))
  done
  show_status
  [ "$rc" -eq 0 ] || die "one or more sample pipelines failed"
  say "all selected sample pipelines complete"
}

usage() { sed -n '2,/^set -Eeuo pipefail$/p' "$0" | sed '$d; s/^# \{0,1\}//'; }

command=${1:-run}
case "$command" in
  run|check) shift || true ;;
  status) show_status; exit 0 ;;
  help|-h|--help) usage; exit 0 ;;
  *) die "unknown command '$command' (use run, check, status, or help)" ;;
esac

if [ "$#" -eq 0 ]; then SELECTED=("${SAMPLES_ALL[@]}"); else SELECTED=("$@"); fi
for sample in "${SELECTED[@]}"; do
  known_sample "$sample" || die "unknown sample '$sample'; choose from: ${SAMPLES_ALL[*]}"
done

preflight
[ "$command" = check ] || run_selected
