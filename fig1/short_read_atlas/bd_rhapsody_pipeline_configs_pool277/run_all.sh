#!/bin/bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
CWL="${FLIGHTSEQ_DATA}/short_reads/rhapsody_pipeline/v3.0/rhapsody_pipeline_3.0.cwl"
RESULTS="${FLIGHTSEQ_DATA}/pool277_orgW28_W38_BDpipeline"
CONFIGS="${FLIGHTSEQ_DATA}/pool277_configs"

for yml in "${CONFIGS}"/*.yml; do
  SAMPLE=$(basename "${yml}" .yml)
  OUTDIR="${RESULTS}/${SAMPLE}"
  mkdir -p "${OUTDIR}"
  echo "=== $(date '+%Y-%m-%d %H:%M:%S') Running ${SAMPLE} ==="
  cwl-runner --parallel --outdir "${OUTDIR}" "${CWL}" "${yml}" 2>&1 | tee "${OUTDIR}/${SAMPLE}.log"
  echo "=== $(date '+%Y-%m-%d %H:%M:%S') Finished ${SAMPLE} ==="
done
