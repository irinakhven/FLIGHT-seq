#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# End-to-end gene and isoform matrix pipeline for BD69, BD182c, BD186a, and 1419.
#
# Stages per sample:
#   1. Barcode/UMI identification
#      - BD69/BD182c/BD186a: BD Rhapsody CLS/linker algorithm
#      - 1419: 10x 3' terminal barcode algorithm, restricted to called cells
#   2. Terminal soft-clip trimming, exact-UMI PCR deduplication, and recovery
#      of the selected founders from the original aligned BAM
#   3. GENCODE v49 gene matrix
#   4. GENCODE v49 isoform matrix: strict splice-chain pass, then best match
#   5. FlightCollapse 0.6.3 catalogue
#   6. Joint GENCODE v49 + FlightCollapse isoform matrix using the same two passes
#
# The pipeline is restartable: completed stages have validated .done markers.
#
# Usage:
#   bash run_late_organoid_pipeline.sh check
#   bash run_late_organoid_pipeline.sh run
#   bash run_late_organoid_pipeline.sh run BD69 BD182c
#   bash run_late_organoid_pipeline.sh status
#
# Common overrides:
#   SAMPLE_JOBS=1 BARCODE_THREADS=16 MATRIX_THREADS=4 FC_WORKERS=4 bash ... run
#   OUT_ROOT=/other/absolute/path bash ... run
#   DRY_RUN=1 bash ... run
set -Eeuo pipefail

SAMPLES_ALL=(BD69 BD182c BD186a 1419)
ALIGNED_ROOT="${ALIGNED_ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/aligned}"
OUT_ROOT="${OUT_ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_BD69_BD182c_BD186a_1419_20261116}"

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
BD_BARCODE_PY="${BD_BARCODE_PY:-${FLIGHTSEQ_ROOT}/00_preprocessing/03_barcodes_umis_dedup/barcode_umi_finder_ver2.py}"
CLS_SETS="${CLS_SETS:-${FLIGHTSEQ_DATA}/extracted_cls_sets.pkl}"
TENX_BARCODE_PY="${TENX_BARCODE_PY:-$SCRIPT_DIR/extract_10x_terminal_barcode_umi.py}"
TENX_RAW_BAM="${TENX_RAW_BAM:-${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB573_4_r0973_sreads_bcM0004--bcM0004_1419/1419.fltnc.bam}"
TENX_CALLED_CELLS="${TENX_CALLED_CELLS:-${FLIGHTSEQ_DATA}/human_retina_10x_only_qc_results_v1/scanpy_results_human_retina_10x_only_qc_v1_dsmin_sample/1419_HsRetina_D29_3k/1419_HsRetina_D29_3k_cell_metadata.csv}"
TENX_CHEMISTRY_WHITELIST="${TENX_CHEMISTRY_WHITELIST:-${FLIGHTSEQ_DATA}/software/cellranger-9.0.1/lib/python/cellranger/barcodes/3M-3pgex-may-2023_TRU.txt.gz}"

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

GENCODE_V49="${GENCODE_V49:-${FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf}"
FC_GTF="${FC_GTF:-${FLIGHTSEQ_DATA}/references/gencode.v44.annotation.gtf}"
GENOME="${GENOME:-${FLIGHTSEQ_DATA}/references/GRCh38.primary_assembly.genome.fa}"
POLYA_BED="${POLYA_BED:-${FLIGHTSEQ_DATA}/references/polyasite/atlas.clusters.2.0.GRCh38.96.bed.gz}"
CAGE_BED="${CAGE_BED:-${FLIGHTSEQ_DATA}/references/cage/hg38_fair+new_CAGE_peaks_phase1and2.bed.gz}"
ORG_LIBS="${ORG_LIBS:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/junctions/retinal_allweeks.shared_junctions.libraries.tsv}"

SAMPLE_JOBS="${SAMPLE_JOBS:-2}"
BARCODE_THREADS="${BARCODE_THREADS:-16}"
TENX_THREADS="${TENX_THREADS:-4}"
TRIM_THREADS="${TRIM_THREADS:-4}"
DEDUP_THREADS="${DEDUP_THREADS:-16}"
DEDUP_IO_THREADS="${DEDUP_IO_THREADS:-4}"
DEDUP_SORT_MEMORY="${DEDUP_SORT_MEMORY:-8G}"
MATRIX_THREADS="${MATRIX_THREADS:-4}"
FC_WORKERS="${FC_WORKERS:-4}"
DRY_RUN="${DRY_RUN:-0}"

CONTIGS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 \
         chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)

say()  { printf '[late-organoid %s] %s\n' "$(date +%H:%M:%S)" "$*"; }
warn() { printf '[late-organoid] WARNING: %s\n' "$*" >&2; }
die()  { printf '[late-organoid] ERROR: %s\n' "$*" >&2; exit 1; }

is_uint() { [[ "$1" =~ ^[0-9]+$ ]] && [ "$1" -ge 1 ]; }

known_sample() {
  local wanted=$1 sample
  for sample in "${SAMPLES_ALL[@]}"; do
    [ "$wanted" = "$sample" ] && return 0
  done
  return 1
}

input_bam()   { printf '%s/%s.fltnc.minimap2_allweeks_junc.aligned.bam\n' "$ALIGNED_ROOT" "$1"; }
barcode_bam() { if [ "$1" = 1419 ]; then printf '%s\n' "$TENX_RAW_BAM"; else input_bam "$1"; fi; }
sample_root() { printf '%s/samples/%s\n' "$OUT_ROOT" "$1"; }
barcode_tsv() { printf '%s/barcode/%s_strict_barcode_umi.tsv\n' "$(sample_root "$1")" "$1"; }
pre_dir()     { printf '%s/preprocess\n' "$(sample_root "$1")"; }
trimmed_bam() { printf '%s/%s.softclip_trimmed.bam\n' "$(pre_dir "$1")" "$1"; }
dedup_prefix(){ printf '%s/%s.dedup\n' "$(pre_dir "$1")" "$1"; }
dedup_bam()   { printf '%s.aligned.trimmed.bam\n' "$(dedup_prefix "$1")"; }
dedup_names() { printf '%s.selected_read_names.txt\n' "$(dedup_prefix "$1")"; }
untrim_bam()  { printf '%s.untrimmed.bam\n' "$(dedup_prefix "$1")"; }
matrix_root() { printf '%s/matrices\n' "$(sample_root "$1")"; }
cache_dir()   { printf '%s/cache\n' "$(sample_root "$1")"; }
umi_index()   { printf '%s/%s.chainidx.npz\n' "$(cache_dir "$1")" "$1"; }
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
  awk -F '\t' '
    NR==1 {
      for (i=1;i<=NF;i++) have[$i]=1
      if (!(have["cell_barcode"] && have["umi"] && have["barcode_umi"] && have["read_name"])) exit 1
      next
    }
    NR==2 {seen=1}
    END {if (!seen) exit 1}
  ' "$tsv"
}

validate_10x_barcode() {
  local tsv=$1
  validate_barcode "$tsv" || return 1
  awk -F '\t' '
    NR==1 {for(i=1;i<=NF;i++) col[$i]=i; next}
    NR<=10001 {
      if (length($(col["cell_barcode"])) != 16 || length($(col["umi"])) != 12) bad=1
      n++
    }
    END {exit(bad || n < 1)}
  ' "$tsv"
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
  local rc=0 sample bam source order got has_1419=0 mpl_tmp
  local -a required=(
    "$BD_BARCODE_PY" "$CLS_SETS" "$TRIM_PY" "$DEDUP_PY" "$DEDUP_BASE"
    "$GENE_PY" "$GENCODE_PY" "$JOINT_PY" "$MERGER_PY"
    "$GENCODE_V49" "$FC_GTF" "$GENOME" "$GENOME.fai"
    "$POLYA_BED" "$CAGE_BED" "$ORG_LIBS"
  )
  for path in "${required[@]}"; do require_file "$path" || rc=1; done
  for tool in "$BARCODE_PYTHON" "$MATRIX_PYTHON" "$FC" "$SAMTOOLS"; do
    command -v "$tool" >/dev/null || { warn "executable not found: $tool"; rc=1; }
  done

  for sample in "${SELECTED[@]}"; do [ "$sample" = 1419 ] && has_1419=1; done
  if [ "$has_1419" -eq 1 ]; then
    for path in "$TENX_BARCODE_PY" "$TENX_RAW_BAM" "$TENX_CALLED_CELLS" "$TENX_CHEMISTRY_WHITELIST"; do
      require_file "$path" || rc=1
    done
  fi

  got=$("$FC" --version 2>/dev/null | awk 'NR==1 {print $2}')
  [ "$got" = 0.6.3 ] || { warn "FlightCollapse reports '${got:-unknown}', expected 0.6.3"; rc=1; }
  mpl_tmp="${TMPDIR:-/tmp}/late_organoid_mplconfig"
  mkdir -p "$mpl_tmp"
  MPLCONFIGDIR="$mpl_tmp" "$BARCODE_PYTHON" -c 'import matplotlib, numpy, pysam' \
    || { warn "barcode/preprocessing Python dependencies are incomplete"; rc=1; }
  "$MATRIX_PYTHON" -c 'import intervaltree, numpy, pandas, pysam, scipy' \
    || { warn "matrix Python dependencies are incomplete"; rc=1; }

  while IFS=$'\t' read -r unit sj; do
    [ "$unit" = library_unit ] && continue
    [ -z "${sj:-}" ] || require_file "$sj" || rc=1
  done < "$ORG_LIBS"

  for sample in "${SELECTED[@]}"; do
    bam=$(input_bam "$sample")
    source=$(barcode_bam "$sample")
    require_file "$bam" || { rc=1; continue; }
    require_file "$bam.bai" || rc=1
    require_file "$source" || rc=1
    "$SAMTOOLS" quickcheck -v "$bam" || { warn "$sample: BAM quickcheck failed"; rc=1; }
    if [ "$sample" = 1419 ]; then
      "$SAMTOOLS" quickcheck -u -v "$source" || { warn "$sample: barcode-source BAM quickcheck failed"; rc=1; }
    else
      "$SAMTOOLS" quickcheck -v "$source" || { warn "$sample: barcode-source BAM quickcheck failed"; rc=1; }
    fi
    order=$("$SAMTOOLS" view -H "$bam" | awk -F '\t' '$1=="@HD" {for(i=1;i<=NF;i++) if($i~/^SO:/) print substr($i,4)}')
    [ "$order" = coordinate ] || { warn "$sample: expected coordinate sort, got '${order:-unknown}'"; rc=1; }
  done

  is_uint "$SAMPLE_JOBS" || { warn "SAMPLE_JOBS must be a positive integer"; rc=1; }
  for value in "$BARCODE_THREADS" "$TENX_THREADS" "$TRIM_THREADS" "$DEDUP_THREADS" \
               "$DEDUP_IO_THREADS" "$MATRIX_THREADS" "$FC_WORKERS"; do
    is_uint "$value" || { warn "thread/worker values must be positive integers"; rc=1; }
  done
  [ "$OUT_ROOT" != / ] && [[ "$OUT_ROOT" = /* ]] \
    || { warn "OUT_ROOT must be an absolute path other than /"; rc=1; }

  [ "$rc" -eq 0 ] || return 1
  say "preflight OK for ${#SELECTED[@]} sample(s)"
  say "reference matrices: $GENCODE_V49"
  say "FlightCollapse: $FC (0.6.3; established organoid configuration)"
  if [ "$has_1419" -eq 1 ]; then
    say "1419 cell calls: $TENX_CALLED_CELLS"
    say "1419 chemistry whitelist: $TENX_CHEMISTRY_WHITELIST"
  fi
  say "output root: $OUT_ROOT"
}

stage_barcode() {
  local sample=$1 bam out dir log tmp knee_tmp stats_tmp
  bam=$(barcode_bam "$sample")
  out=$(barcode_tsv "$sample")
  dir=$(dirname "$out")
  log=$(log_dir "$sample")/01_barcode_umi.log
  if [ -f "$(done_flag "$sample" 01_barcode)" ] && validate_barcode "$out"; then
    say "$sample: [have] barcode/UMI table"
    return
  fi
  mkdir -p "$dir" "$(log_dir "$sample")" "$(state_dir "$sample")" "$OUT_ROOT/.mplconfig"
  tmp="$out.partial.$BASHPID"
  rm -f -- "$tmp"
  if [ "$sample" = 1419 ]; then
    stats_tmp="$dir/${sample}_barcode_stats.json.partial.$BASHPID"
    rm -f -- "$stats_tmp"
    say "$sample: 1/6 10x terminal barcode/UMI identification (${TENX_THREADS} BAM threads)"
    if ! run_logged "$log" "$BARCODE_PYTHON" -u "$TENX_BARCODE_PY" \
        "$bam" "$TENX_CALLED_CELLS" "$TENX_CHEMISTRY_WHITELIST" \
        -o "$tmp" --stats "$stats_tmp" --threads "$TENX_THREADS" \
        --max-errors 1 --source-name "$(basename "$bam")"; then
      rm -f -- "$tmp" "$stats_tmp"
      die "$sample: 10x barcode/UMI stage failed; see $log"
    fi
    if [ "$DRY_RUN" = 1 ]; then return; fi
    validate_10x_barcode "$tmp" || die "$sample: invalid 10x barcode output: $tmp"
    mv -- "$tmp" "$out"
    mv -- "$stats_tmp" "$dir/${sample}_barcode_stats.json"
  else
    knee_tmp="$dir/.${sample}.partial.$BASHPID"
    rm -f -- "${knee_tmp}_knee.png" "${knee_tmp}_knee_data.tsv"
    say "$sample: 1/6 BD barcode/UMI identification (${BARCODE_THREADS} workers)"
    if ! MPLCONFIGDIR="$OUT_ROOT/.mplconfig" run_logged "$log" \
        "$BARCODE_PYTHON" -u "$BD_BARCODE_PY" "$bam" "$CLS_SETS" \
        -o "$tmp" -t "$BARCODE_THREADS" --knee-prefix "$knee_tmp" \
        --source-name "$(basename "$bam")"; then
      rm -f -- "$tmp"
      die "$sample: BD barcode/UMI stage failed; see $log"
    fi
    if [ "$DRY_RUN" = 1 ]; then return; fi
    validate_barcode "$tmp" || die "$sample: invalid BD barcode output: $tmp"
    mv -- "$tmp" "$out"
    [ ! -f "${knee_tmp}_knee.png" ] || mv -- "${knee_tmp}_knee.png" "$dir/${sample}_knee.png"
    [ ! -f "${knee_tmp}_knee_data.tsv" ] || mv -- "${knee_tmp}_knee_data.tsv" "$dir/${sample}_knee_data.tsv"
  fi
  touch "$(done_flag "$sample" 01_barcode)"
}

stage_preprocess() {
  local sample=$1 src bc pdir trim pfx dbam names ubam ldir tmp n_names n_keep
  src=$(input_bam "$sample")
  bc=$(barcode_tsv "$sample")
  pdir=$(pre_dir "$sample")
  trim=$(trimmed_bam "$sample")
  pfx=$(dedup_prefix "$sample")
  dbam=$(dedup_bam "$sample")
  names=$(dedup_names "$sample")
  ubam=$(untrim_bam "$sample")
  ldir=$(log_dir "$sample")
  mkdir -p "$pdir" "$ldir" "$(state_dir "$sample")"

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
    say "$sample: [have] GENCODE v49 gene matrix"
    return
  fi
  mkdir -p "$(dirname "$out")" "$(cache_dir "$sample")"
  say "$sample: 3/6 GENCODE v49 gene matrix"
  run_logged "$log" "$MATRIX_PYTHON" -u "$GENE_PY" \
    "$(barcode_tsv "$sample")" "$(untrim_bam "$sample")" "$GENCODE_V49" -o "$out" \
    || die "$sample: gene matrix failed; see $log"
  [ "$DRY_RUN" = 1 ] || {
    validate_gene "$out" || die "$sample: gene outputs incomplete"
    touch "$(done_flag "$sample" 03_gene)"
  }
}

stage_gencode() {
  local sample=$1 out log
  out=$(matrix_root "$sample")/gencode/${sample}_gencode
  log=$(log_dir "$sample")/04_gencode_matrix.log
  if [ -f "$(done_flag "$sample" 04_gencode)" ] && validate_isoform "$out"; then
    say "$sample: [have] GENCODE v49 two-pass isoform matrix"
    return
  fi
  mkdir -p "$(dirname "$out")" "$(cache_dir "$sample")"
  say "$sample: 4/6 GENCODE v49 isoforms: strict splice chain, then best match"
  run_logged "$log" "$MATRIX_PYTHON" -u "$GENCODE_PY" \
    "$(barcode_tsv "$sample")" "$(untrim_bam "$sample")" "$GENCODE_V49" \
    -o "$out" -t "$MATRIX_THREADS" --fallback-tiers bestmatch \
    --umi-index "$(umi_index "$sample")" \
    || die "$sample: GENCODE isoform matrix failed; see $log"
  [ "$DRY_RUN" = 1 ] || {
    validate_isoform "$out" || die "$sample: GENCODE outputs incomplete"
    touch "$(done_flag "$sample" 04_gencode)"
  }
}

stage_flightcollapse() {
  local sample=$1 out log
  local -a sj=()
  out=$(fc_dir "$sample")
  log=$(log_dir "$sample")/05_flightcollapse_063.log
  if [ -f "$(done_flag "$sample" 05_flightcollapse)" ] && validate_fc "$sample" "$out"; then
    say "$sample: [have] FlightCollapse 0.6.3 catalogue"
    return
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
  [ "$DRY_RUN" = 1 ] || {
    validate_fc "$sample" "$out" || die "$sample: FlightCollapse outputs incomplete"
    touch "$(done_flag "$sample" 05_flightcollapse)"
  }
}

stage_joint() {
  local sample=$1 out fc log
  out=$(matrix_root "$sample")/joint/${sample}_joint
  fc=$(fc_dir "$sample")
  log=$(log_dir "$sample")/06_joint_matrix.log
  if [ -f "$(done_flag "$sample" 06_joint)" ] && validate_joint "$out"; then
    say "$sample: [have] joint GENCODE v49 + FlightCollapse matrix"
    return
  fi
  mkdir -p "$(dirname "$out")" "$(cache_dir "$sample")"
  say "$sample: 6/6 joint catalogue and two-pass isoform matrix"
  run_logged "$log" "$MATRIX_PYTHON" -u "$JOINT_PY" \
    "$(barcode_tsv "$sample")" "$(untrim_bam "$sample")" \
    "$fc/$sample.gtf" "$GENCODE_V49" \
    --flightcollapse-models "$fc/$sample.models.tsv" \
    --flightcollapse-support "$fc/$sample.flnc_count.txt" \
    -o "$out" -t "$MATRIX_THREADS" --umi-index "$(umi_index "$sample")" \
    || die "$sample: joint matrix failed; see $log"
  [ "$DRY_RUN" = 1 ] || {
    validate_joint "$out" || die "$sample: joint outputs incomplete"
    touch "$(done_flag "$sample" 06_joint)"
  }
}

one_sample() {
  local sample=$1 status_file
  status_file="$(sample_root "$sample")/status.txt"
  mkdir -p "$(sample_root "$sample")" "$(state_dir "$sample")" \
    "$(log_dir "$sample")" "$(cache_dir "$sample")"
  printf '%s\tRUNNING\tpid=%s\n' "$(date -Is)" "$BASHPID" > "$status_file"
  trap 'rc=$?; if [ "$rc" -ne 0 ]; then printf "%s\tFAILED\texit=%s\n" "$(date -Is)" "$rc" > "$status_file"; fi' EXIT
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
  local sample state last n step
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
    elif [ "$n" -gt 0 ]; then
      state=PARTIAL
    else
      state=PENDING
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
