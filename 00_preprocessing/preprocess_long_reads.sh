#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'HELP'
Usage:
  preprocess_long_reads.sh RUNS.tsv OUT_DIR REFERENCE.mmi JUNCTIONS.bed
  preprocess_long_reads.sh --flnc-only RUNS.tsv OUT_DIR

RUNS.tsv has six tab-separated columns, in this order:
  library  run  input_type  input_bam  primers_fasta  primer_pair
Use input_type "segmented" for lima + isoseq refine or "flnc" to start
from an existing FLNC BAM. For "flnc", write "-" in both primer columns.
Paths in the table are relative to the table's directory or absolute.
Rows for the same library are aligned separately and merged in table order.
Set FASTQ_THREADS, MM_THREADS, SORT_THREADS or SORT_MEM to tune alignment.
HELP
}

die() {
    printf 'Error: %s\n' "$*" >&2
    exit 1
}

input_path() {
    local path=$1 base=$2
    [[ $path = /* ]] || path=$base/$path
    [[ -f $path && -s $path ]] || die "missing or empty input: $path"
    realpath -e -- "$path"
}

check_or_record_inputs() {
    local record=$1 contents=$2
    if [[ -e $record ]]; then
        [[ $(<"$record") == "$contents" ]] ||
            die "inputs changed since $record was recorded; use a new output directory"
    else
        printf '%s\n' "$contents" > "$record.tmp"
        mv -- "$record.tmp" "$record"
    fi
}

finish_bam() {
    local bam=$1
    samtools quickcheck "$bam"
    samtools index -@ "$SORT_THREADS" "$bam"
    samtools idxstats "$bam" >/dev/null
}

[[ ${1:-} != --help && ${1:-} != -h ]] || { usage; exit 0; }
flnc_only=0
if [[ ${1:-} == --flnc-only ]]; then
    flnc_only=1
    shift
fi
if (( $# != 4 - 2 * flnc_only )); then
    usage >&2
    exit 2
fi

manifest=$(input_path "$1" "$PWD")
manifest_dir=$(dirname -- "$manifest")
out=$2
[[ -n $out ]] || die 'set an output directory'
FASTQ_THREADS=${FASTQ_THREADS:-2}
MM_THREADS=${MM_THREADS:-24}
SORT_THREADS=${SORT_THREADS:-4}
SORT_MEM=${SORT_MEM:-2G}

awk -F '\t' 'NF != 6 || /\t\t|^\t|\t\r?$/ { exit 1 }' "$manifest" ||
    die 'expected six nonempty TSV fields per line'
declare -a runs=() libraries=()
declare -A inputs=() primer_files=() primer_pairs=() run_libraries=() library_runs=()
command -v samtools >/dev/null || die 'samtools is required'
signature=$(sha256sum < "$manifest")
{
    IFS= read -r header || die 'empty run table'
    [[ ${header%$'\r'} == $'library\trun\tinput_type\tinput_bam\tprimers_fasta\tprimer_pair' ]] ||
        die 'unexpected TSV header'
    while IFS=$'\t' read -r library run kind bam primers pair || [[ -n ${library:-} ]]; do
        pair=${pair%$'\r'}
        [[ $library =~ ^[[:alnum:]][[:alnum:]_.-]*$ && $run =~ ^[[:alnum:]][[:alnum:]_.-]*$ ]] ||
            die "invalid library or run name: $library / $run"
        [[ ! ${inputs[$run]+present} ]] || die "duplicate run: $run"
        inputs[$run]=$(input_path "$bam" "$manifest_dir")
        samtools quickcheck -u "${inputs[$run]}"
        signature+=$'\n'$(stat -Lc '%n %s %y' -- "${inputs[$run]}")
        case "$kind" in
            segmented)
                command -v lima >/dev/null || die 'lima is required for segmented inputs'
                command -v isoseq >/dev/null || die 'isoseq is required for segmented inputs'
                [[ $pair =~ ^[[:alnum:]_.-]+--[[:alnum:]_.-]+$ ]] ||
                    die "specify the lima primer-pair suffix for $run"
                primer_files[$run]=$(input_path "$primers" "$manifest_dir")
                primer_pairs[$run]=$pair
                signature+=$'\n'$(sha256sum -- "${primer_files[$run]}")
                ;;
            flnc)
                [[ $primers == - && $pair == - ]] || die "use '-' for both primer fields for $run"
                ;;
            *) die "unknown input type '$kind' for $run" ;;
        esac
        runs+=("$run")
        run_libraries[$run]=$library
        if [[ ! ${library_runs[$library]+present} ]]; then
            libraries+=("$library")
        fi
        library_runs[$library]="${library_runs[$library]:-} $run"
    done
} < "$manifest"
(( ${#runs[@]} > 0 )) || die 'the run table has no data rows'

if (( ! flnc_only )); then
    command -v minimap2 >/dev/null || die 'minimap2 is required for alignment'
    reference=$(input_path "$3" "$PWD")
    junctions=$(input_path "$4" "$PWD")
    alignment_signature=$(stat -Lc '%n %s %y' -- "$reference")
    alignment_signature+=$'\n'$(sha256sum -- "$junctions")
fi

mkdir -p -- "$out"/{runs,logs}
out=$(realpath -e -- "$out")
exec 9>"$out/.preprocess.lock"
flock -n 9 || die "another process is using $out"
check_or_record_inputs "$out/.run-inputs" "$signature"
if (( ! flnc_only )); then
    check_or_record_inputs "$out/.alignment-inputs" "$alignment_signature"
fi

staging=
trap 'if [[ -n $staging ]]; then rm -rf -- "$staging"; fi' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
declare -A aligned=()
for run in "${runs[@]}"; do
    library=${run_libraries[$run]}
    run_dir=$out/runs/$run
    mkdir -p -- "$run_dir"
    flnc=${inputs[$run]}
    if [[ ${primer_files[$run]+present} ]]; then
        flnc=$run_dir/refine/$run.fltnc.bam
        if [[ ! -d $run_dir/refine ]]; then
            printf '%s: lima and isoseq refine\n' "$run"
            staging=$(mktemp -d "$run_dir/.refine.XXXXXX")
            demultiplexed=$run.lima.${primer_pairs[$run]}.bam
            if ! (
                cd "$staging" &&
                lima --isoseq --peek-guess --log-level INFO "${inputs[$run]}" "${primer_files[$run]}" "$run.lima.bam" &&
                [[ -s $demultiplexed && -s $demultiplexed.pbi ]] &&
                samtools quickcheck -u "$demultiplexed" &&
                isoseq refine "$demultiplexed" "${primer_files[$run]}" "$run.fltnc.bam" &&
                [[ -s $run.fltnc.bam.pbi && -s $run.fltnc.filter_summary.report.json ]] &&
                samtools quickcheck -u "$run.fltnc.bam"
            ) > "$out/logs/$run.refine.log" 2>&1; then
                die "lima/refine failed for $run; see $out/logs/$run.refine.log"
            fi
            mv -- "$staging" "$run_dir/refine"
            staging=
        fi
        [[ -s $flnc.pbi && -s $run_dir/refine/$run.fltnc.filter_summary.report.json ]] ||
            die "incomplete refine output for $run"
        samtools quickcheck -u "$flnc"
    fi

    (( ! flnc_only )) || continue
    bam_name=$run.fltnc.minimap2_allweeks_junc.aligned.bam
    aligned[$run]=$run_dir/alignment/$bam_name
    if [[ ! -d $run_dir/alignment ]]; then
        printf '%s: junction-guided minimap2\n' "$run"
        staging=$(mktemp -d "$run_dir/.alignment.XXXXXX")
        {
            samtools fastq -@ "$FASTQ_THREADS" -n "$flnc" |
                minimap2 -t "$MM_THREADS" -2 -ax splice:hq -uf --secondary=no --MD \
                    --junc-bed "$junctions" -R "@RG\tID:$run.minimap2_allweeks\tSM:$library\tPL:PACBIO" \
                    "$reference" - |
                samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM" -T "$staging/sort" -o "$staging/$bam_name" -
            finish_bam "$staging/$bam_name"
        } > "$out/logs/$run.alignment.log" 2>&1
        mv -- "$staging" "$run_dir/alignment"
        staging=
    fi
    [[ -s ${aligned[$run]}.bai ]] || die "missing alignment index for $run"
    samtools quickcheck "${aligned[$run]}"
done

(( ! flnc_only )) || exit 0
mkdir -p -- "$out/aligned"
for library in "${libraries[@]}"; do
    library_dir=$out/aligned/$library
    bam_name=$library.fltnc.minimap2_allweeks_junc.aligned.bam
    if [[ ! -d $library_dir ]]; then
        staging=$(mktemp -d "$out/aligned/.merge.XXXXXX")
        read -r -a members <<< "${library_runs[$library]}"
        if (( ${#members[@]} == 1 )); then
            source_bam=${aligned[${members[0]}]}
            ln -- "$source_bam" "$staging/$bam_name"
            ln -- "$source_bam.bai" "$staging/$bam_name.bai"
        else
            printf '%s: merging %d alignments\n' "$library" "${#members[@]}"
            merge_bams=()
            for run in "${members[@]}"; do merge_bams+=("${aligned[$run]}"); done
            {
                samtools merge -@ "$SORT_THREADS" -o "$staging/$bam_name" "${merge_bams[@]}"
                finish_bam "$staging/$bam_name"
            } > "$out/logs/$library.merge.log" 2>&1
        fi
        mv -- "$staging" "$library_dir"
        staging=
    fi
    [[ -s $library_dir/$bam_name.bai ]] || die "missing library index for $library"
    samtools quickcheck "$library_dir/$bam_name"
    printf '%s\n' "$library_dir/$bam_name"
done
