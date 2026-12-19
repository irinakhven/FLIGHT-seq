#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -Eeuo pipefail

LIMA_BIN="lima"
ISOSEQ_BIN="isoseq"
SAMTOOLS_BIN="samtools"

BD_PRIMERS="${FLIGHTSEQ_DATA}/references/primers_FlashBD.fasta"
TENX_PRIMERS="${FLIGHTSEQ_DATA}/references/primers_10x.fasta"

require_file() {
    [[ -s "$1" ]] || {
        printf 'ERROR: required file is missing or empty: %s\n' "$1" >&2
        exit 1
    }
}

for executable in "$LIMA_BIN" "$ISOSEQ_BIN" "$SAMTOOLS_BIN"; do
    command -v "$executable" >/dev/null || {
        printf 'ERROR: executable not found: %s\n' "$executable" >&2
        exit 1
    }
done

require_file "$BD_PRIMERS"
require_file "$TENX_PRIMERS"

run_sample() {
    local sample_dir="$1"
    local sample_id="$2"
    local primers="$3"
    local primer_pair="$4"
    local lima_bam="${sample_id}.lima.${primer_pair}.bam"
    local flnc_bam="${sample_id}.fltnc.bam"
    local log_file="${sample_id}.pipeline.log"

    [[ -d "$sample_dir" ]] || {
        printf 'ERROR: sample directory not found: %s\n' "$sample_dir" >&2
        exit 1
    }

    cd "$sample_dir"
    require_file "segmented-0.bam"

    {
        printf '\n[%s] Processing %s\n' "$(date --iso-8601=seconds)" "$sample_id"

        if [[ -s "$flnc_bam" && -s "${flnc_bam}.pbi" ]]; then
            "$SAMTOOLS_BIN" quickcheck -u "$flnc_bam"
            printf '[%s] %s is already complete; skipping.\n' \
                "$(date --iso-8601=seconds)" "$sample_id"
            return
        fi

        if [[ -e "$flnc_bam" || -e "${flnc_bam}.pbi" ]]; then
            printf 'ERROR: partial refine output exists for %s; refusing to overwrite it.\n' \
                "$sample_id" >&2
            exit 1
        fi

        if [[ -s "$lima_bam" && -s "${lima_bam}.pbi" ]]; then
            "$SAMTOOLS_BIN" quickcheck -u "$lima_bam"
            printf '[%s] Complete lima output already exists; continuing with refine.\n' \
                "$(date --iso-8601=seconds)"
        elif [[ -e "$lima_bam" || -e "${lima_bam}.pbi" ]]; then
            printf 'ERROR: partial lima output exists for %s; refusing to overwrite it.\n' \
                "$sample_id" >&2
            exit 1
        else
            printf '[%s] Starting lima for %s\n' \
                "$(date --iso-8601=seconds)" "$sample_id"
            "$LIMA_BIN" \
                --isoseq \
                --peek-guess \
                segmented-0.bam \
                "$primers" \
                "${sample_id}.lima.bam"

            require_file "$lima_bam"
            require_file "${lima_bam}.pbi"
            "$SAMTOOLS_BIN" quickcheck -u "$lima_bam"
        fi

        printf '[%s] Starting isoseq refine for %s\n' \
            "$(date --iso-8601=seconds)" "$sample_id"
        "$ISOSEQ_BIN" refine \
            "$lima_bam" \
            "$primers" \
            "$flnc_bam"

        require_file "$flnc_bam"
        require_file "${flnc_bam}.pbi"
        "$SAMTOOLS_BIN" quickcheck -u "$flnc_bam"
        printf '[%s] Completed %s successfully\n' \
            "$(date --iso-8601=seconds)" "$sample_id"
    } 2>&1 | tee -a "$log_file"
}

# bcM0002: BD method
run_sample \
    "${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB573_2_r0964_sreads_bcM0002" \
    "BD182c" \
    "$BD_PRIMERS" \
    "FlashBD_5p--FlashBD_3p"

# bcM0003: BD method
run_sample \
    "${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB573_3_r0965_sreads_bcM0003" \
    "BD186a" \
    "$BD_PRIMERS" \
    "FlashBD_5p--FlashBD_3p"

# bcM0004: 10x protocol
run_sample \
    "${FLIGHTSEQ_DATA}/analysis/Read_Segmentation/PB573_4_r0973_sreads_bcM0004--bcM0004" \
    "1419" \
    "$TENX_PRIMERS" \
    "10x_5p--10x_3p"

printf '\n[%s] All three samples completed successfully.\n' \
    "$(date --iso-8601=seconds)"
