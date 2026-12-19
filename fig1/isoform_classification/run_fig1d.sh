#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat >&2 <<'EOF'
Usage:
  run_fig1d.sh from-bam BAM ANNOTATION.sorted.gtf GENOME.fa NEW_RUN_DIR [fix-bounds]
  run_fig1d.sh from-collapse MODELS.sorted.gff FLNC_COUNT ANNOTATION.sorted.gtf GENOME.fa NEW_RUN_DIR

Activate isoseq-analysis first. Set THREADS to change the default of 16.
Use fix-bounds for 10x_FL to reproduce its archived transcript-bound correction.
EOF
  exit 2
}

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
threads="${THREADS:-16}"
mode="${1:-}"
case "$mode" in
  from-bam)
    if [[ $# != 5 && $# != 6 ]]; then usage; fi
    bam="$(realpath -e -- "$2")"
    annotation="$(realpath -e -- "$3")"
    genome="$(realpath -e -- "$4")"
    run_dir="$5"
    fix_bounds="${6:-}"
    if [[ -n "$fix_bounds" && "$fix_bounds" != fix-bounds ]]; then usage; fi
    samtools quickcheck -v "$bam"
    ;;
  from-collapse)
    if [[ $# != 6 ]]; then usage; fi
    sorted_gff="$(realpath -e -- "$2")"
    flnc="$(realpath -e -- "$3")"
    annotation="$(realpath -e -- "$4")"
    genome="$(realpath -e -- "$5")"
    run_dir="$6"
    ;;
  *) usage ;;
esac

require_nonempty() {
  local file
  for file in "$@"; do
    if [[ ! -s "$file" ]]; then
      printf 'Missing or empty file: %s\n' "$file" >&2
      return 1
    fi
  done
}

require_nonempty "$annotation" "$annotation.pgi" "$genome" "$genome.fai"
if [[ "$mode" == from-collapse ]]; then
  require_nonempty "$sorted_gff" "$sorted_gff.pgi" "$flnc"
fi

mkdir -- "$run_dir"
cd -- "$run_dir"
exec > >(tee workflow.log) 2>&1
set -x
date --iso-8601=seconds
isoseq --version
pigeon --version

if [[ "$mode" == from-bam ]]; then
  isoseq collapse \
    --do-not-collapse-extra-5exons \
    --max-fuzzy-junction 5 \
    --max-5p-diff 100 \
    --max-3p-diff 100 \
    --min-aln-coverage 0.99 \
    --min-aln-identity 0.95 \
    --num-threads "$threads" --log-level INFO \
    "$bam" collapse.gff

  gff=collapse.gff
  flnc=collapse.flnc_count.txt
  if [[ "$fix_bounds" == fix-bounds ]]; then
    python "$script_dir/fix_gtf_bounds.py" "$gff" collapse.fixed.gff
    gff=collapse.fixed.gff
  fi
  pigeon prepare --log-level INFO "$gff"
  sorted_gff="${gff%.gff}.sorted.gff"
  require_nonempty "$sorted_gff" "$sorted_gff.pgi" "$flnc"
fi

pigeon classify --num-threads "$threads" --log-level INFO --out-prefix models \
  --fl "$flnc" "$sorted_gff" "$annotation" "$genome"

# Give filter a workspace-local GFF path, including when reusing an archived GFF.
if [[ "$mode" == from-collapse ]]; then
  ln -s -- "$sorted_gff" reclassify.sorted.gff
  ln -s -- "$sorted_gff.pgi" reclassify.sorted.gff.pgi
  sorted_gff=reclassify.sorted.gff
fi
pigeon filter --num-threads "$threads" --log-level INFO --isoforms "$sorted_gff" \
  models_classification.txt
require_nonempty models_classification.filtered_lite_classification.txt \
  models_classification.filtered.summary.txt
date --iso-8601=seconds
touch complete
