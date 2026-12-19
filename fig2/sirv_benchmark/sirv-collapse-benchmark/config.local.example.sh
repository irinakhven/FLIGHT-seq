#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# Copy to config.local.sh (git-ignored) and edit. Sourced by config.sh before its
# defaults, so anything set here wins. These are the values of the published run.

THREADS=16
WORK_ROOT="$FLIGHTSEQ_DATA/sirv_benchmark/work"  # outputs (tens of GB with all callers and three samples)

# -- inputs ----------------------------------------------------------------------------
# Whole-library FLNC BAMs: stage 01 extracts the SIRV molecules.
FLNC_SRC[BD144_HM]="${FLIGHTSEQ_DATA}/analysis_bcM0003_BD144_HM/BD144_HM.fltnc.bam"
FLNC_SRC[BD144_ND]="${FLIGHTSEQ_DATA}/analysis_bcM0004_BD144_ND/BD144_ND.fltnc.bam"
# BD144_kin: no whole-library FLNC BAM was kept; its SIRV reads were selected from the
# segmented reads and re-run through lima + isoseq refine (legacy/kin_read_set/).
PRESELECTED_FLNC[BD144_kin]="$FLIGHTSEQ_DATA/sirv_benchmark/input/sirv_structural.flnc.bam"

# -- references ------------------------------------------------------------------------
# Built by: bash reference/prepare_reference.sh --gtf <Lexogen GTF> --fasta <Lexogen FASTA> --grch38 <GRCh38 FASTA>
REFDIR="$FLIGHTSEQ_DATA/SIRV/reference"
# or reuse a GRCh38+SIRV FASTA you already have (stage 01 human-read check, ~3 GB)
# AUG_FASTA=/path/to/GRCh38_SIRV_Set4.fa

# -- environments (name or prefix path) -------------------------------------------------
# HARNESS_ENV=sirvbench
# FC051_ENV=fc051      # an environment name or its absolute prefix
# FC060_ENV=fc060
# ISOSEQ_ENV=isoseq-analysis
# BAMBU_ENV=bench-bambu  ISOQUANT_ENV=bench-isoquant  FLAIR_ENV=bench-flair
# FLAMES_ENV=bench-flames  ISOSCELES_ENV=bench-isosceles
# BASILISK_CONDA=$HOME/.cache/R/basilisk/1.14.1/0  # reuse FLAMES's basilisk conda
