if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# All paths and settings used by the pipeline. This is the only file to edit.
# Shell scripts source it; Python scripts read it through scripts/pipeline_config.py.

# The package: this folder (scripts, small derived data, figures, tables, report).
PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA=$PKG/data

# Working folder of the heavy steps (FASTQ, BAM, per-read tables). About 430 GB when complete.
PROJECT=${PROJECT:-${FLIGHTSEQ_DATA}/element_runs/FLIGHT_vs_FLASH_vs_10x_organoids}
FASTQ=$PROJECT/fastq            # flash_w18_raw/, tenx_v3_w18/, flight_w20/, tenx_v4_w20/ (see inputs/input_files.tsv)
WORK=$PROJECT/work              # one folder per library
RESULTS=$PROJECT/results        # per-cell tables, count matrices, cell classes
REF=$PROJECT/ref                # gene table and canonical transcripts derived from the GTF
PAPER2022=$PROJECT/paper2022    # Cell Ranger 6.1.1 outputs and Seurat objects of Hahaut et al. 2022

# Reference genome, annotation and tools
CELLRANGER_REF=${CELLRANGER_REF:-${FLIGHTSEQ_DATA}/references/refdata-gex-GRCh38-2024-A}
GTF=$CELLRANGER_REF/genes/genes.gtf
STAR_INDEX=${STAR_INDEX:-${FLIGHTSEQ_DATA}/references/star_GRCh38_2024_rebuilt}
FEATURECOUNTS=${FEATURECOUNTS:-featureCounts}
CELLRANGER_BARCODES=${CELLRANGER_BARCODES:-${FLIGHTSEQ_DATA}/references/cellranger_barcodes}
WHITELIST_10X_V3=$CELLRANGER_BARCODES/3M-february-2018_TRU.txt.gz
WHITELIST_10X_V4=$CELLRANGER_BARCODES/3M-3pgex-may-2023_TRU.txt.gz

# Vendor pipeline outputs used for cell calls and cross-checks
BD_CALLS=$WORK/bd_calls                                   # BD Rhapsody pipeline 3.0 outputs of 174a/b/c, bead whitelist
BD_WHITELIST=$BD_CALLS/Rhapsody_cellBarcodeEnhV2.whitelist.txt
CELLRANGER_1450=$WORK/cellranger/1450_HsOrg_W20/outs      # Cell Ranger 9.0.1 run on sample 1450

THREADS=20

# Side checks
SIRV_FASTA=${FLIGHTSEQ_DATA}/element_runs/polyafilter_bench/ref/sirv/SIRV_ERCC_longSIRV_multi-fasta_20250402.fasta   # Lexogen SIRV Set 4 (spike-in of sample 1450)
PBMC_PROTOCOL_TEST=${FLIGHTSEQ_DATA}/element_runs/Pool282_FLIGHTseq_MsBrain_PBMC_AmpliconSH/analysis/pagedata.json  # PBMC test of the FLIGHT-seq protocol versions
