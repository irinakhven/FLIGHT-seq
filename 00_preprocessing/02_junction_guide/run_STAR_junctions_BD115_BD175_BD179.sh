#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
set -Eeuo pipefail

# Junction-only STAR alignment of the transcript-bearing R2 reads from three
# BD Rhapsody retinal-organoid libraries. No SAM/BAM is written.

STAR_BIN="${STAR_BIN:-STAR}"
GENOME_DIR="${GENOME_DIR:-${FLIGHTSEQ_DATA}/references/STAR_index}"
OUT_ROOT="${OUT_ROOT:-${FLIGHTSEQ_DATA}/fastqs_50k_allweeks/star_junctions}"
THREADS="${THREADS:-32}"
READ_CMD="${READ_CMD:-/usr/bin/pigz}"
SAMPLES="${SAMPLES:-BD179_w20 BD115_w31 BD175_w38}"

BD179_R2="${FLIGHTSEQ_DATA}/fastqs_50k_allweeks/1399_BD-179_OrgW20/1399_BD-179_OrgW20_R2.fastq.gz"
BD115_R2="${FLIGHTSEQ_DATA}/fastqs_50k_allweeks/1234_BD_115/1234_BD_115_R2.fastq.gz"
BD175_DIR="${FLIGHTSEQ_DATA}/fastqs_50k_allweeks/1389_BD175"

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

command -v "$STAR_BIN" >/dev/null || die "STAR not found: $STAR_BIN"
command -v "$READ_CMD" >/dev/null || die "pigz not found: $READ_CMD"
[[ -s "$GENOME_DIR/Genome" ]] || die "invalid STAR index: $GENOME_DIR"
[[ -s "$BD179_R2" ]] || die "missing BD179 R2: $BD179_R2"
[[ -s "$BD115_R2" ]] || die "missing BD115 R2: $BD115_R2"

BD175_R2=""
if [[ " $SAMPLES " == *" BD175_w38 "* ]]; then
    # Globus uses *.gstmp while a transfer is incomplete. Do not let STAR read
    # a partial gzip stream. Resolve the final name after transfer completion.
    if find "$BD175_DIR" -maxdepth 1 -type f -name '*.gstmp' -print -quit | grep -q .; then
        die "BD175 is still downloading (*.gstmp present); wait for Globus to finish"
    fi
    mapfile -t bd175_candidates < <(
        find "$BD175_DIR" -maxdepth 1 -type f -name '*R2*.fastq.gz*' ! -name '*.gstmp' -print | sort
    )
    [[ ${#bd175_candidates[@]} -eq 1 ]] \
        || die "expected exactly one completed BD175 R2 FASTQ, found ${#bd175_candidates[@]}"
    BD175_R2=${bd175_candidates[0]}
fi

mkdir -p "$OUT_ROOT"

run_star() {
    local sample=$1
    local week=$2
    local r2=$3
    local sample_dir="$OUT_ROOT/$sample"
    local prefix="$sample_dir/${sample}_"

    [[ -s "$r2" ]] || die "missing or empty R2 for $sample: $r2"
    mkdir -p "$sample_dir"

    if [[ -s "${prefix}SJ.out.tab" && -s "${prefix}Log.final.out" ]]; then
        printf 'SKIP: %s already complete: %sSJ.out.tab\n' "$sample" "$prefix"
        return 0
    fi
    if compgen -G "${prefix}*" >/dev/null; then
        die "$sample has partial STAR outputs at ${prefix}*; inspect/move them before retrying"
    fi

    printf '\n===== %s (%s) =====\n' "$sample" "$week"
    printf 'Started: %s\nR2: %s\nOutput prefix: %s\n' \
        "$(date --iso-8601=seconds)" "$r2" "$prefix"

    "$STAR_BIN" \
        --runThreadN "$THREADS" \
        --genomeDir "$GENOME_DIR" \
        --readFilesIn "$r2" \
        --readFilesCommand "$READ_CMD" -dc \
        --clip3pAdapterSeq AAAAAAAAAAAAAAAAAAAA \
        --seedSearchStartLmax 50 \
        --outFilterScoreMinOverLread 0 \
        --outFilterMatchNminOverLread 0 \
        --outFilterMultimapScoreRange 0 \
        --outFilterMatchNmin 25 \
        --limitOutSJcollapsed 2000000 \
        --outSAMtype None \
        --outSJtype Standard \
        --outFileNamePrefix "$prefix"

    [[ -s "${prefix}SJ.out.tab" ]] || die "$sample did not produce an SJ.out.tab"
    printf 'Finished: %s\nJunctions: %s\nRows: %s\n' \
        "$(date --iso-8601=seconds)" "${prefix}SJ.out.tab" \
        "$(wc -l < "${prefix}SJ.out.tab")"
}

# Run sequentially so only one STAR genome and one large gzip stream are active.
for sample in $SAMPLES; do
    case "$sample" in
        BD179_w20) run_star BD179_w20 week20 "$BD179_R2" ;;
        BD115_w31) run_star BD115_w31 week31 "$BD115_R2" ;;
        BD175_w38) run_star BD175_w38 week38 "$BD175_R2" ;;
        *) die "unknown sample in SAMPLES: $sample" ;;
    esac
done

printf '\nRequested junction-only STAR alignments completed successfully: %s\n' "$SAMPLES"
