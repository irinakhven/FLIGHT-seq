#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../../../setup.sh"
fi
set -Eeuo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INPUT="${KIN_INPUT:-$FLIGHTSEQ_DATA/sirv_benchmark/input}"
REF="${REFDIR:-$FLIGHTSEQ_DATA/SIRV/reference}"
LOGS="${KIN_LOGS:-$FLIGHTSEQ_DATA/sirv_benchmark/kin_read_set/logs}"
THREADS="${THREADS:-24}"

RAW="$INPUT/sirv_structural.raw.bam"
LIMA_OUT="$INPUT/sirv_structural.lima.bam"
LIMA_BAM="$INPUT/sirv_structural.lima.FlashBD_5p--FlashBD_3p.bam"
FLNC="$INPUT/sirv_structural.flnc.bam"
ALIGNED="$INPUT/sirv_structural.flnc.aligned.bam"
PRIMERS="${PRIMERS:-$FLIGHTSEQ_DATA/references/primers_FlashBD.fasta}"
FASTA="$REF/set4_genome.fa"
GTF="$REF/set4_annotation.pigeon.gtf"
ANNOTATION_SORTED="$REF/set4_annotation.pigeon.sorted.gtf"

LIMA="${LIMA:-lima}"
ISOSEQ="${ISOSEQ:-isoseq}"
PBMM2="${PBMM2:-pbmm2}"
PIGEON="${PIGEON:-pigeon}"
SAMTOOLS="${SAMTOOLS:-samtools}"
FC0118="${FC0118:-flightcollapse17}"
FC020="${FC020:-flightcollapse020}"

mkdir -p "$LOGS"
for required in "$RAW" "$PRIMERS" "$FASTA" "$GTF" "$ANNOTATION_SORTED"; do
    test -s "$required" || { echo "missing required file: $required" >&2; exit 1; }
done
[[ "$("$SAMTOOLS" view -c "$RAW")" -eq 110316 ]] || {
    echo "unexpected reconstructed raw-read count" >&2
    exit 1
}

if [[ ! -s "$LIMA_BAM" ]]; then
    /usr/bin/time -v "$LIMA" --isoseq --peek-guess -j "$THREADS" \
        "$RAW" "$PRIMERS" "$LIMA_OUT" \
        >"$LOGS/01_lima.stdout.log" 2>"$LOGS/01_lima.stderr.log"
fi

if [[ ! -s "$FLNC" ]]; then
    /usr/bin/time -v "$ISOSEQ" refine -j "$THREADS" \
        "$LIMA_BAM" "$PRIMERS" "$FLNC" \
        >"$LOGS/02_refine.stdout.log" 2>"$LOGS/02_refine.stderr.log"
fi

if [[ ! -s "$ALIGNED" ]]; then
    /usr/bin/time -v "$PBMM2" align "$FASTA" "$FLNC" "$ALIGNED" \
        --preset ISOSEQ --sort -j "$THREADS" \
        >"$LOGS/03_pbmm2.stdout.log" 2>"$LOGS/03_pbmm2.stderr.log"
fi
[[ -s "$ALIGNED.bai" ]] || "$SAMTOOLS" index -@ "$THREADS" "$ALIGNED"

run_fc() {
    local executable="$1" version="$2" outdir="$3" prefix="$4"
    mkdir -p "$outdir"
    if [[ ! -s "$outdir/$prefix.gff" ]]; then
        /usr/bin/time -v "$executable" run \
            -b "$ALIGNED" -g "$GTF" -f "$FASTA" \
            -o "$outdir" -p "$prefix" --no-strict \
            >"$LOGS/flightcollapse_${version}.stdout.log" \
            2>"$LOGS/flightcollapse_${version}.stderr.log"
    fi
}

run_fc "$FC0118" "0.1.18" "$ROOT/flightcollapse_0118" "sirv_fc0118"
run_fc "$FC020" "0.2.0" "$ROOT/flightcollapse_020" "sirv_fc020"

run_isoseq_pigeon() {
    local label="$1" coverage="$2" outdir="$3" end_mode="$4"
    local prefix="sirv_${label}"
    local gff="$outdir/$prefix.gff"
    local sorted="$outdir/$prefix.sorted.gff"
    local counts="$outdir/$prefix.flnc_count.txt"
    local classification="$outdir/${prefix}_classification.txt"
    local -a end_args=()
    if [[ "$end_mode" == "local100" ]]; then
        end_args+=(--max-5p-diff 100 --max-3p-diff 100)
    fi
    mkdir -p "$outdir"
    if [[ ! -s "$gff" ]]; then
        /usr/bin/time -v "$ISOSEQ" collapse \
            --do-not-collapse-extra-5exons \
            --max-fuzzy-junction 5 "${end_args[@]}" \
            --min-aln-coverage "$coverage" --min-aln-identity 0.95 \
            --num-threads "$THREADS" "$ALIGNED" "$FLNC" "$gff" \
            >"$LOGS/${label}_collapse.stdout.log" \
            2>"$LOGS/${label}_collapse.stderr.log"
    fi
    if [[ ! -s "$sorted" ]]; then
        "$PIGEON" prepare "$gff" \
            >"$LOGS/${label}_prepare.stdout.log" \
            2>"$LOGS/${label}_prepare.stderr.log"
    fi
    if [[ ! -s "$classification" ]]; then
        "$PIGEON" classify --num-threads "$THREADS" \
            --out-dir "$outdir" --out-prefix "$prefix" --fl "$counts" \
            "$sorted" "$ANNOTATION_SORTED" "$FASTA" \
            >"$LOGS/${label}_classify.stdout.log" \
            2>"$LOGS/${label}_classify.stderr.log"
    fi
    if ! find "$outdir" -maxdepth 1 -name '*filtered_lite.gff' -size +0 | grep -q .; then
        (
            cd "$outdir"
            "$PIGEON" filter --num-threads "$THREADS" \
                --isoforms "$sorted" "$classification"
        ) >"$LOGS/${label}_filter.stdout.log" \
          2>"$LOGS/${label}_filter.stderr.log"
    fi
}

# Primary standard arm from the established workstation workflow.
run_isoseq_pigeon "isoseq_standard" "0.99" "$ROOT/isoseq_pigeon/standard" "local100"
# Sensitivity arm matching FlightCollapse's default 90% alignment-coverage gate.
run_isoseq_pigeon "isoseq_cov090" "0.90" "$ROOT/isoseq_pigeon/cov090" "local100"
# Same matched gate with PacBio's documented default 50/100 bp end tolerances.
run_isoseq_pigeon "isoseq_cov090_defaultends" "0.90" \
    "$ROOT/isoseq_pigeon/cov090_defaultends" "official"

echo "benchmark callers completed"
