#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# Build the missing GENCODE v49 and joint matrices for the already-processed
# 10x PacBio retinal-organoid samples.
#
# Deliberately NOT performed:
#   * barcode discovery -- the correct 16-nt 10x barcodes and 12-nt UMIs are
#     already in the dedup-keyed molecule tables;
#   * trimming or deduplication -- the coordinate-sorted input BAMs are already
#     deduplicated, and their read names are molecule/<id>;
#   * FlightCollapse -- validated 0.6.3 catalogues already exist.
#
# Per-sample stages:
#   1. GENCODE v49 best-match gene matrix
#   2. GENCODE v49 two-pass isoform matrix (exact splice chain, then best match)
#   3. GENCODE v49 + FlightCollapse 0.6.3 joint catalogue/matrix
#
# Usage:
#   bash run_10x_pacbio_matrices.sh check
#   bash run_10x_pacbio_matrices.sh run
#   bash run_10x_pacbio_matrices.sh run 10x_FL
#   bash run_10x_pacbio_matrices.sh status
set -Eeuo pipefail

SAMPLES_ALL=(10x_FL 10x_SC)
OUT_ROOT="${OUT_ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_10x_20261012}"
ALIGNED_ROOT="${ALIGNED_ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/aligned}"
FC_ROOT="${FC_ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/runs_063/organoids}"

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
GENE_PY="${GENE_PY:-$SCRIPT_DIR/gene_matrix_builder_10x.py}"
MATRIX_SCRIPT_DIR="${MATRIX_SCRIPT_DIR:-${FLIGHTSEQ_ROOT}/00_preprocessing/05_hybrid_splice_chain_matrix}"
GENCODE_PY="${GENCODE_PY:-$MATRIX_SCRIPT_DIR/isoform_matrix_builder_gencode.py}"
JOINT_PY="${JOINT_PY:-$MATRIX_SCRIPT_DIR/isoform_matrix_builder_joint.py}"
MERGER_PY="${MERGER_PY:-$MATRIX_SCRIPT_DIR/build_merged_catalogue.py}"
MATRIX_PYTHON="${MATRIX_PYTHON:-python}"
FC_PYTHON="${FC_PYTHON:-python}"
FC="${FC:-flightcollapse}"
SAMTOOLS="${SAMTOOLS:-samtools}"
BCCHECK_PY="${BCCHECK_PY:-${FLIGHTSEQ_ROOT}/00_preprocessing/03_barcodes_umis_dedup/check_barcode_match.py}"
GENCODE_V49="${GENCODE_V49:-${FLIGHTSEQ_DATA}/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf}"

SAMPLE_JOBS="${SAMPLE_JOBS:-2}"
MATRIX_THREADS="${MATRIX_THREADS:-4}"
DRY_RUN="${DRY_RUN:-0}"

say()  { printf '[10x-matrix %s] %s\n' "$(date +%H:%M:%S)" "$*"; }
warn() { printf '[10x-matrix] WARNING: %s\n' "$*" >&2; }
die()  { printf '[10x-matrix] ERROR: %s\n' "$*" >&2; exit 1; }

known_sample() { case "$1" in 10x_FL|10x_SC) return 0;; *) return 1;; esac; }
is_uint() { [[ "$1" =~ ^[0-9]+$ ]] && [ "$1" -ge 1 ]; }

input_bam() { printf '%s/%s.dedup.minimap2_allweeks_junc.aligned.bam\n' "$ALIGNED_ROOT" "$1"; }
molecule_tsv() { printf '%s/%s_gtf/%s_dedupkeyed_barcode_umi.tsv\n' "$FLIGHTSEQ_DATA" "$1" "$1"; }
fc_dir() { printf '%s/%s\n' "$FC_ROOT" "$1"; }
sample_root() { printf '%s/samples/%s\n' "$OUT_ROOT" "$1"; }
matrix_root() { printf '%s/matrices\n' "$(sample_root "$1")"; }
log_dir() { printf '%s/logs\n' "$(sample_root "$1")"; }
state_dir() { printf '%s/state\n' "$(sample_root "$1")"; }
cache_dir() { printf '%s/cache\n' "$(sample_root "$1")"; }
umi_index() { printf '%s/%s.chainidx.npz\n' "$(cache_dir "$1")" "$1"; }
done_flag() { printf '%s/%s.done\n' "$(state_dir "$1")" "$2"; }

run_logged() {
  local log=$1; shift
  printf '+ ' > "$log.command"
  printf '%q ' "$@" >> "$log.command"
  printf '\n' >> "$log.command"
  if [ "$DRY_RUN" = 1 ]; then cat "$log.command"; return 0; fi
  "$@" > "$log" 2>&1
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

validate_joint() {
  local p=$1
  validate_isoform "$p" && [ -s "${p}_source_assignment_report.tsv" ] \
    && [ -s "${p}_merged_catalogue.gtf" ] \
    && [ -s "${p}_merged_catalogue_merge_verdicts.tsv" ]
}

validate_fc() {
  local sample=$1 d
  d=$(fc_dir "$sample")
  [ -f "$d/.done" ] && [ -s "$d/$sample.qc.json" ] \
    && [ -s "$d/$sample.config.json" ] && [ -s "$d/$sample.gtf" ] \
    && [ -s "$d/$sample.models.tsv" ] && [ -s "$d/$sample.flnc_count.txt" ] \
    || return 1
  "$MATRIX_PYTHON" - "$sample" "$d/$sample.config.json" \
      "$(input_bam "$sample")" "$(molecule_tsv "$sample")" <<'PY' >/dev/null
import json, sys
sample, path, expected_bam, expected_tsv = sys.argv[1:]
c = json.load(open(path))
assert c["bam"] == expected_bam
assert c["molecules"]["barcode_umi_tsv"] == expected_tsv
assert c["molecules"]["umi_hamming"] == 0
p = c.get("posthoc") or {}
assert p.get("enabled") is True
assert p.get("end3_tolerance") == 200
assert p.get("end5_window") == -1
assert p.get("subchain_filter") is True
assert float(p.get("subchain_ratio")) == 2.0
PY
}

validate_10x_schema() {
  "$MATRIX_PYTHON" - "$1" <<'PY'
import csv, sys
path = sys.argv[1]
with open(path, newline="") as fh:
    rows = csv.DictReader(fh, delimiter="\t")
    required = {"read_name", "cell_barcode", "umi"}
    assert required.issubset(rows.fieldnames or []), (path, rows.fieldnames)
    n = 0
    for row in rows:
        assert len(row["cell_barcode"]) == 16, (path, row["cell_barcode"])
        assert len(row["umi"]) == 12, (path, row["umi"])
        assert row["read_name"].startswith("molecule/"), (path, row["read_name"])
        n += 1
        if n == 10000:
            break
    assert n == 10000, f"too few molecule rows in {path}: {n}"
PY
}

preflight() {
  local rc=0 sample bam tsv order got idx
  local -a required=("$GENE_PY" "$GENCODE_PY" "$JOINT_PY" "$MERGER_PY"
    "$BCCHECK_PY" "$GENCODE_V49")
  for path in "${required[@]}"; do
    [ -s "$path" ] || { warn "missing or empty: $path"; rc=1; }
  done
  for tool in "$MATRIX_PYTHON" "$FC_PYTHON" "$FC" "$SAMTOOLS"; do
    command -v "$tool" >/dev/null || { warn "executable not found: $tool"; rc=1; }
  done
  got=$("$FC" --version 2>/dev/null | awk 'NR==1 {print $2}')
  [ "$got" = 0.6.3 ] || { warn "FlightCollapse is '${got:-unknown}', expected 0.6.3"; rc=1; }
  "$MATRIX_PYTHON" -c 'import intervaltree, numpy, pandas, pysam, scipy' \
    || { warn "matrix Python dependencies are incomplete"; rc=1; }

  for sample in "${SELECTED[@]}"; do
    bam=$(input_bam "$sample"); tsv=$(molecule_tsv "$sample"); idx="$tsv.fcidx.none.npz"
    [ -s "$bam" ] && [ -s "$bam.bai" ] \
      || { warn "$sample: deduplicated aligned BAM or index missing"; rc=1; continue; }
    "$SAMTOOLS" quickcheck -v "$bam" || { warn "$sample: BAM quickcheck failed"; rc=1; }
    order=$("$SAMTOOLS" view -H "$bam" | awk -F '\t' '$1=="@HD" {for(i=1;i<=NF;i++) if($i~/^SO:/) print substr($i,4)}')
    [ "$order" = coordinate ] || { warn "$sample: BAM is not coordinate sorted"; rc=1; }
    [ -s "$tsv" ] && [ -s "$idx" ] \
      || { warn "$sample: dedup-keyed 10x molecule table/index missing"; rc=1; continue; }
    [ "$idx" -nt "$tsv" ] || { warn "$sample: molecule index is stale"; rc=1; }
    validate_10x_schema "$tsv" || { warn "$sample: invalid 16-bp barcode/12-bp UMI schema"; rc=1; }
    "$FC_PYTHON" "$BCCHECK_PY" --bam "$bam" --tsv "$tsv" \
      --label "$sample dedup-keyed" || { warn "$sample: BAM/table read-name mismatch"; rc=1; }
    validate_fc "$sample" || { warn "$sample: FlightCollapse 0.6.3 output/config invalid"; rc=1; }
  done

  is_uint "$SAMPLE_JOBS" && is_uint "$MATRIX_THREADS" \
    || { warn "SAMPLE_JOBS and MATRIX_THREADS must be positive integers"; rc=1; }
  [[ "$OUT_ROOT" = /* ]] && [ "$OUT_ROOT" != / ] \
    || { warn "OUT_ROOT must be an absolute path other than /"; rc=1; }
  [ "$rc" -eq 0 ] || return 1
  say "preflight OK: existing 10x deduplication and FlightCollapse will be reused"
  say "barcodes: 16 nt; UMIs: 12 nt; read-name match: verified"
  say "GENCODE matrices/joint catalogue: $GENCODE_V49"
  say "output root: $OUT_ROOT"
}

prepare_stage_dir() {
  local final=$1
  if [ -d "$final" ] && find "$final" -mindepth 1 -maxdepth 1 -print -quit | grep -q .; then
    die "nonempty partial output directory without a valid checkpoint: $final"
  fi
  rmdir "$final" 2>/dev/null || true
}

stage_gene() {
  local sample=$1 final tmp out log
  final=$(matrix_root "$sample")/gene; out="$final/${sample}_gene"
  log=$(log_dir "$sample")/01_gene_matrix.log
  if validate_gene "$out"; then
    touch "$(done_flag "$sample" 01_gene)"; say "$sample: [have] v49 gene matrix"; return
  fi
  prepare_stage_dir "$final"
  tmp="${final}.partial.$BASHPID"; rm -rf -- "$tmp"; mkdir -p "$tmp"
  say "$sample: 1/3 GENCODE v49 gene matrix (native 10x molecule keys)"
  run_logged "$log" "$MATRIX_PYTHON" -u "$GENE_PY" \
    "$(molecule_tsv "$sample")" "$(input_bam "$sample")" "$GENCODE_V49" \
    -o "$tmp/${sample}_gene" || die "$sample: gene matrix failed; see $log"
  [ "$DRY_RUN" = 1 ] && return
  validate_gene "$tmp/${sample}_gene" || die "$sample: gene outputs incomplete"
  mv -- "$tmp" "$final"; touch "$(done_flag "$sample" 01_gene)"
}

stage_gencode() {
  local sample=$1 final tmp out log
  final=$(matrix_root "$sample")/gencode; out="$final/${sample}_gencode"
  log=$(log_dir "$sample")/02_gencode_matrix.log
  if validate_isoform "$out"; then
    touch "$(done_flag "$sample" 02_gencode)"; say "$sample: [have] v49 two-pass isoform matrix"; return
  fi
  prepare_stage_dir "$final"
  tmp="${final}.partial.$BASHPID"; rm -rf -- "$tmp"; mkdir -p "$tmp"
  say "$sample: 2/3 GENCODE v49 exact splice-chain then best-match matrix"
  run_logged "$log" "$MATRIX_PYTHON" -u "$GENCODE_PY" \
    "$(molecule_tsv "$sample")" "$(input_bam "$sample")" "$GENCODE_V49" \
    -o "$tmp/${sample}_gencode" -t "$MATRIX_THREADS" --fallback-tiers bestmatch \
    --umi-index "$(umi_index "$sample")" \
    || die "$sample: GENCODE isoform matrix failed; see $log"
  [ "$DRY_RUN" = 1 ] && return
  validate_isoform "$tmp/${sample}_gencode" || die "$sample: GENCODE outputs incomplete"
  mv -- "$tmp" "$final"; touch "$(done_flag "$sample" 02_gencode)"
}

stage_joint() {
  local sample=$1 final tmp out log fc
  final=$(matrix_root "$sample")/joint; out="$final/${sample}_joint"
  log=$(log_dir "$sample")/03_joint_matrix.log; fc=$(fc_dir "$sample")
  if validate_joint "$out"; then
    touch "$(done_flag "$sample" 03_joint)"; say "$sample: [have] v49 + FC063 joint matrix"; return
  fi
  prepare_stage_dir "$final"
  tmp="${final}.partial.$BASHPID"; rm -rf -- "$tmp"; mkdir -p "$tmp"
  say "$sample: 3/3 joint GENCODE v49 + existing FlightCollapse 0.6.3 matrix"
  run_logged "$log" "$MATRIX_PYTHON" -u "$JOINT_PY" \
    "$(molecule_tsv "$sample")" "$(input_bam "$sample")" \
    "$fc/$sample.gtf" "$GENCODE_V49" \
    --flightcollapse-models "$fc/$sample.models.tsv" \
    --flightcollapse-support "$fc/$sample.flnc_count.txt" \
    -o "$tmp/${sample}_joint" -t "$MATRIX_THREADS" \
    --umi-index "$(umi_index "$sample")" \
    || die "$sample: joint matrix failed; see $log"
  [ "$DRY_RUN" = 1 ] && return
  validate_joint "$tmp/${sample}_joint" || die "$sample: joint outputs incomplete"
  mv -- "$tmp" "$final"; touch "$(done_flag "$sample" 03_joint)"
}

one_sample() {
  local sample=$1 status
  status="$(sample_root "$sample")/status.txt"
  mkdir -p "$(sample_root "$sample")" "$(log_dir "$sample")" \
    "$(state_dir "$sample")" "$(matrix_root "$sample")" "$(cache_dir "$sample")"
  printf '%s\tRUNNING\tpid=%s\n' "$(date -Is)" "$BASHPID" > "$status"
  trap 'rc=$?; if [ "$rc" -ne 0 ]; then printf "%s\\tFAILED\\texit=%s\\n" "$(date -Is)" "$rc" > "$status"; fi' EXIT
  stage_gene "$sample"
  stage_gencode "$sample"
  stage_joint "$sample"
  if [ "$DRY_RUN" = 1 ]; then
    printf '%s\tDRY_RUN\n' "$(date -Is)" > "$status"
    say "$sample: dry run complete"
  else
    printf '%s\tSUCCEEDED\n' "$(date -Is)" > "$status"
    say "$sample: complete"
  fi
  trap - EXIT
}

show_status() {
  local sample n state detail
  printf '%-8s %-11s %-7s %s\n' SAMPLE STATE STAGES DETAIL
  for sample in "${SAMPLES_ALL[@]}"; do
    n=0; detail=""
    for step in 01_gene 02_gencode 03_joint; do
      [ -f "$(done_flag "$sample" "$step")" ] && n=$((n+1))
    done
    if [ -s "$(sample_root "$sample")/status.txt" ]; then
      detail=$(tail -1 "$(sample_root "$sample")/status.txt")
      state=$(printf '%s' "$detail" | cut -f2)
    elif [ "$n" -gt 0 ]; then state=PARTIAL
    else state=PENDING
    fi
    printf '%-8s %-11s %d/3     %s\n' "$sample" "$state" "$n" "$detail"
  done
}

run_selected() {
  local sample running=0 rc=0
  mkdir -p "$OUT_ROOT"
  exec 9>"$OUT_ROOT/pipeline.lock"
  flock -n 9 || die "another process holds $OUT_ROOT/pipeline.lock"
  printf '%s\n' "$BASHPID" > "$OUT_ROOT/pipeline.pid"
  say "running ${#SELECTED[@]} sample(s), at most $SAMPLE_JOBS concurrently"
  for sample in "${SELECTED[@]}"; do
    one_sample "$sample" & running=$((running+1))
    if [ "$running" -ge "$SAMPLE_JOBS" ]; then
      wait -n || rc=1; running=$((running-1))
    fi
  done
  while [ "$running" -gt 0 ]; do wait -n || rc=1; running=$((running-1)); done
  show_status
  [ "$rc" -eq 0 ] || die "one or more sample pipelines failed"
  say "all selected 10x matrix pipelines complete"
}

usage() { sed -n '2,/^set -Eeuo pipefail$/p' "$0" | sed '$d; s/^# \{0,1\}//'; }
command=${1:-run}
case "$command" in
  run|check) shift || true;;
  status) show_status; exit 0;;
  help|-h|--help) usage; exit 0;;
  *) die "unknown command '$command' (run|check|status|help)";;
esac
if [ "$#" -eq 0 ]; then SELECTED=("${SAMPLES_ALL[@]}"); else SELECTED=("$@"); fi
for sample in "${SELECTED[@]}"; do known_sample "$sample" || die "unknown sample: $sample"; done
preflight
[ "$command" = check ] || run_selected
