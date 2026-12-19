#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -Eeuo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUT_ROOT="${OUT_ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/junctions}"
PYTHON="${PYTHON:-python3}"

mkdir -p "$OUT_ROOT"

args=(
  --sj "BD179_w20=${FLIGHTSEQ_DATA}/fastqs_50k_allweeks/star_junctions/BD179_w20/BD179_w20_SJ.out.tab"
  --sj "BD115_w31=${FLIGHTSEQ_DATA}/fastqs_50k_allweeks/star_junctions/BD115_w31/BD115_w31_SJ.out.tab"
  --sj "BD175_w38=${FLIGHTSEQ_DATA}/fastqs_50k_allweeks/star_junctions/BD175_w38/BD175_w38_SJ.out.tab"
  --sj "bulk_organoids_w28=${FLIGHTSEQ_DATA}/bulk_organoids_alignment/bulk_organoids_SJ.out.tab"
  --sj "FLASHseq_plate841=${FLIGHTSEQ_DATA}/short_read_evidence/flashseq_plate841_SJ.out.tab"
  --sj "FLASHseq_plate842=${FLIGHTSEQ_DATA}/short_read_evidence/flashseq_plate842_SJ.out.tab"
  --sj "FLASHseq_plate854=${FLIGHTSEQ_DATA}/short_read_evidence/flashseq_plate854_SJ.out.tab"
  --sj "FLASHseq_plate855=${FLIGHTSEQ_DATA}/short_read_evidence/flashseq_plate855_SJ.out.tab"
  --star-sjdb ${FLIGHTSEQ_DATA}/references/STAR_index/sjdbList.out.tab
  --star-chr-names ${FLIGHTSEQ_DATA}/references/STAR_index/chrName.txt
  --star-chr-lengths ${FLIGHTSEQ_DATA}/references/STAR_index/chrLength.txt
  --target-header-bam ${FLIGHTSEQ_DATA}/analysis_bcM0001_BD144_kin/BD144_kin.fltnc.minimap2_junc.aligned.bam
  --out-bed "$OUT_ROOT/retinal_allweeks.shared_junctions.GRCh38_ucsc.bed12"
  --out-support "$OUT_ROOT/retinal_allweeks.shared_junctions.support.tsv.gz"
  --out-qc "$OUT_ROOT/retinal_allweeks.shared_junctions.qc.tsv"
  --out-libraries "$OUT_ROOT/retinal_allweeks.shared_junctions.libraries.tsv"
)

if [[ "${FORCE:-0}" == 1 ]]; then
  args+=(--force)
fi

"$PYTHON" "$SCRIPT_DIR/build_retinal_allweeks_junction_db.py" "${args[@]}"
