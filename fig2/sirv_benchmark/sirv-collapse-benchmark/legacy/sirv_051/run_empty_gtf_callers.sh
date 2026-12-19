#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../../../setup.sh"
fi
set -Eeuo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SIRV="${SIRV_DATA:-$FLIGHTSEQ_DATA/sirv_benchmark}"
LEGACY_RUN="${LEGACY_RUN:-$SIRV/legacy_051}"
RUN="$LEGACY_RUN/runs/annotation_free"
LOG="$LEGACY_RUN/logs"
INPUT="${LEGACY_INPUT:-$SIRV/input}"
BAM="$INPUT/BD144_kin_SIRV.flnc.minimap2.aligned.trim3p.bam"
THREADS=${THREADS:-8}
REFDIR="${REFDIR:-$FLIGHTSEQ_DATA/SIRV/reference}"
source "$HERE/../../config.sh"

run_flames_empty() (
  local out="$RUN/flames_null_gtf"
  mkdir -p "$out/raw"
  use_env "$FLAMES_ENV"
  export BASILISK_EXTERNAL_DIR="$BASILISK_DIR"
  if [[ -n "$BASILISK_CONDA" ]]; then export BASILISK_EXTERNAL_CONDA="$BASILISK_CONDA"; fi
  set +e
  Rscript --vanilla "$CALLERS/run_flames_sirv.R" "$BAM" "$NULL_GTF" "$FASTA" "$out/raw" "$THREADS" \
    >"$LOG/flames_null_gtf.stdout.log" 2>"$LOG/flames_null_gtf.stderr.log"
  status=$?
  set -e
  echo "$status" > "$out/exit_status.txt"
  models=$(find "$out/raw" \( -name 'isoform_annotated.filtered.gff3' -o -name 'isoform_annotated.gff3' \) -size +0 2>/dev/null | head -1)
  if [[ $status -eq 0 && -n "$models" ]]; then
    "$PYBIN" "$REPO/lib/extract_gff3_support.py" "$models" "$out/support.tsv"
    "$PYBIN" "$NORMALIZE" -i "$models" -o "$out/models.gtf" --tool flames_null_gtf \
      --counts "$out/support.tsv" --count-id-col transcript_id --count-val-col n_reads
  fi
)

run_isosceles_empty() (
  local min_reads=$1 out="$RUN/isosceles_min${1}_null_gtf"
  mkdir -p "$out/raw"
  use_env "$ISOSCELES_ENV"
  set +e
  Rscript --vanilla "$CALLERS/run_isosceles_serial.R" "$BAM" "$NULL_GTF" "$FASTA" "$out/raw" "$min_reads" \
    >"$LOG/isosceles_min${min_reads}_null_gtf.stdout.log" 2>"$LOG/isosceles_min${min_reads}_null_gtf.stderr.log"
  status=$?
  set -e
  echo "$status" > "$out/exit_status.txt"
  if [[ $status -eq 0 && -s "$out/raw/isosceles.gtf" ]]; then
    "$PYBIN" "$NORMALIZE" -i "$out/raw/isosceles.gtf" -o "$out/models.gtf" --tool isosceles_null_gtf \
      --counts "$out/raw/counts.tsv" --count-id-col 1 --count-val-col 2
  fi
)

run_pigeon_empty() (
  local collapse="$RUN/isoseq_collapse" cpfx=sirv_isoseq_pbmm2_nogates_051
  local out="$RUN/isoseq_pigeon_null_gtf" ppfx=sirv_pigeon_null_gtf_051
  local pigeon="$PIGEON"
  mkdir -p "$out/raw"
  cp -f "$collapse/$cpfx.gff" "$out/raw/collapsed.gff"
  cp -f "$NULL_GTF" "$out/raw/reference.gtf"
  set +e
  (
    cd "$out/raw"
    "$pigeon" prepare collapsed.gff
    "$pigeon" prepare reference.gtf
    "$pigeon" classify collapsed.sorted.gff reference.sorted.gtf "$FASTA" \
      --fl "$collapse/$cpfx.flnc_count.txt" -o "$ppfx"
    "$pigeon" filter "${ppfx}_classification.txt" --isoforms collapsed.sorted.gff
  ) >"$LOG/pigeon_null_gtf.stdout.log" 2>"$LOG/pigeon_null_gtf.stderr.log"
  status=$?
  set -e
  echo "$status" > "$out/exit_status.txt"
  models=$(find "$out/raw" -name '*filtered_lite.gff' -size +0 2>/dev/null | head -1)
  if [[ $status -eq 0 && -n "$models" ]]; then
    "$PYBIN" "$NORMALIZE" -i "$models" -o "$out/models.gtf" --tool isoseq_pigeon_null_gtf \
      --counts "$collapse/$cpfx.flnc_count.txt" --count-id-col id --count-val-col BD144b
  fi
)

case "${1:-all}" in
  flames) run_flames_empty ;;
  isosceles) run_isosceles_empty 1; run_isosceles_empty 50 ;;
  pigeon) run_pigeon_empty ;;
  all) run_flames_empty; run_isosceles_empty 1; run_isosceles_empty 50; run_pigeon_empty ;;
  *) echo "usage: $0 {flames|isosceles|pigeon|all}" >&2; exit 2 ;;
esac
