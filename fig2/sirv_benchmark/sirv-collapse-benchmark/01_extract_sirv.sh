#!/usr/bin/env bash
# Stage 01: pull the SIRV molecules out of one whole-library FLNC BAM and build
# every caller input.
#
#   bash 01_extract_sirv.sh BD144_HM
#
# With PRESELECTED_FLNC[S] set (config.local.sh), steps a-c are skipped and that BAM
# is the read set as-is (BD144_kin: reads selected by legacy/kin_read_set); step d
# still runs, for the per-read transcript assignments used by the length analysis.
#
# Shared per sample (in <S>/extract/):
#   a) screen    all FLNC -> minimap2 splice:hq vs SIRV Set 4 genome -> names
#                with a primary SIRV hit (fast: tiny index, one pass over the BAM)
#   b) subset    FLNC records for those names (second pass, PacBio tags intact)
#   c) confirm   candidates -> minimap2 vs GRCh38+SIRV; keep reads whose primary
#                alignment is on a SIRV contig (drops human reads that only hit
#                SIRV in the SIRV-only screen)
#   d) assign    SIRV reads -> SIRV transcript FASTA; kin-identical structural
#                selection + per-read assignments for the length-bias analysis
# Per READ_SET (in <S>/<READ_SET>/input/), identical to sirv_051:
#   e) minimap2 -ax splice:hq -uf --secondary=no --MD  (untrimmed; FlightCollapse)
#   f) 3' soft-clip trim (barcode/UMI/polyA) + FASTQ (other minimap2 callers)
#   g) pbmm2 --preset ISOSEQ on the FLNC subset (Iso-Seq collapse / Pigeon)
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.sh"

S=${1:?usage: $0 SAMPLE}
PRE=${PRESELECTED_FLNC[$S]:-}
SRC=${FLNC_SRC[$S]:-$PRE}
[[ -n "$SRC" ]] || die "no FLNC_SRC (or PRESELECTED_FLNC) entry for $S -- set it in config.local.sh"
X="$WORK_ROOT/$S/extract"
D="$(sample_dir "$S")"
IN="$D/input"
LOG="$WORK_ROOT/$S/logs"
mkdir -p "$X" "$IN" "$LOG" "$(dirname "$SIRV_TX_FA")"

say() { echo "[$(date '+%F %T')] [$S] $*"; }
[[ -s "$SRC" ]] || { echo "missing $SRC" >&2; exit 1; }

# -- 0. SIRV transcript FASTA (once) --------------------------------------------
if [[ ! -s "$SIRV_TX_FA" ]]; then
  "$PYBIN" "$HERE/lib/make_transcript_fasta.py" --gtf "$REF_ANN" --fasta "$FASTA" --out "$SIRV_TX_FA"
fi

if [[ -n "$PRE" ]]; then
  # pre-selected read set: it IS the SIRV-primary set; no screen, no GRCh38 check
  [[ -s "$X/sirv_primary.flnc.bam" ]] || ln -sf "$(readlink -f "$PRE")" "$X/sirv_primary.flnc.bam"
  [[ -s "$X/sirv_primary.names" ]] || "$SAMTOOLS" view "$PRE" | cut -f1 | sort -u > "$X/sirv_primary.names"
  cp -f "$X/sirv_primary.names" "$X/screen.names"
  : > "$X/augmented.primary.tsv"
fi

# -- a. SIRV-only screen ----------------------------------------------------------
if [[ -z "$PRE" && ! -s "$X/screen.names" ]]; then
  say "screen: $SRC -> minimap2 vs SIRV Set 4"
  "$SAMTOOLS" fastq -@ 4 "$SRC" 2>"$LOG/01a_screen.samtools.log" \
    | "$MINIMAP2" -t "$THREADS" -ax splice:hq -uf --secondary=no "$FASTA" - 2>"$LOG/01a_screen.minimap2.log" \
    | "$SAMTOOLS" view -F 0x904 - \
    | awk -F'\t' '$3 ~ /^SIRV/ {print $1}' > "$X/screen.names.partial"
  sort -u "$X/screen.names.partial" > "$X/screen.names" && rm -f "$X/screen.names.partial"
fi
say "screen candidates: $(wc -l < "$X/screen.names")"

# -- b. FLNC subset for candidates ----------------------------------------------------
if [[ -z "$PRE" && ! -s "$X/screen.flnc.bam" ]]; then
  say "subset FLNC records for candidates (second pass over $SRC)"
  "$SAMTOOLS" view -@ 8 -b -N "$X/screen.names" -o "$X/screen.flnc.bam.partial" "$SRC"
  mv "$X/screen.flnc.bam.partial" "$X/screen.flnc.bam"
fi

# -- c. confirm against GRCh38 + SIRV ---------------------------------------------------
if [[ -z "$PRE" && ! -s "$X/augmented.primary.tsv" ]]; then
  say "confirm: candidates vs GRCh38+SIRV ($AUG_FASTA)"
  "$SAMTOOLS" fastq "$X/screen.flnc.bam" 2>/dev/null \
    | "$MINIMAP2" -t "$THREADS" -ax splice:hq -uf --secondary=no "$AUG_FASTA" - 2>"$LOG/01c_augmented.minimap2.log" \
    | "$SAMTOOLS" view -F 0x904 - | cut -f1,3 > "$X/augmented.primary.tsv.partial"
  mv "$X/augmented.primary.tsv.partial" "$X/augmented.primary.tsv"
fi
[[ -n "$PRE" ]] || awk -F'\t' '$2 ~ /^SIRV/ {print $1}' "$X/augmented.primary.tsv" | sort -u > "$X/sirv_primary.names"
say "SIRV-primary after GRCh38 check: $(wc -l < "$X/sirv_primary.names")"

if [[ ! -s "$X/sirv_primary.flnc.bam" ]]; then
  "$SAMTOOLS" view -b -N "$X/sirv_primary.names" -o "$X/sirv_primary.flnc.bam" "$X/screen.flnc.bam"
fi

# -- d. transcript-level assignment + kin-identical structural selection -----------
if [[ ! -s "$X/sirv_assignments.tsv" ]]; then
  say "assign reads to SIRV transcripts"
  "$SAMTOOLS" fastq "$X/sirv_primary.flnc.bam" 2>/dev/null \
    | "$MINIMAP2" -t "$THREADS" -ax map-hifi --secondary=no "$SIRV_TX_FA" - 2>"$LOG/01d_tx.minimap2.log" \
    | "$SAMTOOLS" view -b -o "$X/sirv_tx.bam" -
  "$PYBIN" "$HERE/lib/select_sirv_reads.py" --bam "$X/sirv_tx.bam" --gtf "$REF_ANN" \
    --assignments "$X/sirv_assignments.tsv.partial" \
    --structural-names "$X/structural.names" --all-names "$X/tx_assigned.names" \
    > "$X/selection_summary.tsv"
  mv "$X/sirv_assignments.tsv.partial" "$X/sirv_assignments.tsv"
fi
cp -f "$X/sirv_primary.names" "$X/all.names"

# -- e. per read set: FLNC subset + minimap2 (exact sirv_051 command) ---------------------
FLNC="$IN/${S}_SIRV.${READ_SET}.flnc.bam"
MM2_UNTRIM="$IN/${S}_SIRV.flnc.minimap2.aligned.untrimmed.bam"
MM2_TRIM="$IN/${S}_SIRV.flnc.minimap2.aligned.trim3p.bam"
MM2_FQ="$IN/${S}_SIRV.flnc.minimap2.aligned.trim3p.fastq.gz"
PBMM2_BAM="$IN/${S}_SIRV.flnc.pbmm2.aligned.bam"

if [[ ! -s "$FLNC" && -n "$PRE" ]]; then
  cp "$PRE" "$FLNC"
  [[ -x "$PBINDEX" ]] && "$PBINDEX" "$FLNC" || true
elif [[ ! -s "$FLNC" ]]; then
  "$SAMTOOLS" view -b -N "$X/${READ_SET}.names" -o "$FLNC" "$X/sirv_primary.flnc.bam"
  [[ -x "$PBINDEX" ]] && "$PBINDEX" "$FLNC" || true
fi
if [[ ! -s "$MM2_UNTRIM" ]]; then
  say "minimap2 (READ_SET=$READ_SET)"
  "$SAMTOOLS" fastq "$FLNC" 2>/dev/null \
    | "$MINIMAP2" -t "$THREADS" -ax splice:hq -uf --secondary=no --MD \
        -R "@RG\tID:${S}_SIRV\tSM:${S}\tPL:PACBIO" \
        "$FASTA" - 2>"$LOG/01e_minimap2.${READ_SET}.log" \
    | "$SAMTOOLS" sort -@ 8 -o "$MM2_UNTRIM" -
  "$SAMTOOLS" index "$MM2_UNTRIM"
fi

# -- f. 3' trim (barcode/UMI/polyA soft clip only) -------------------------------------------
if [[ ! -s "$MM2_TRIM" ]]; then
  say "3' soft-clip trim"
  "$PYBIN" "$TRIM" --in "$MM2_UNTRIM" --out "$MM2_TRIM" --threads 8 --no-trim-5p \
    --qc "$IN/${S}_SIRV.flnc.minimap2.aligned.trim3p.qc.tsv" --index
fi
if [[ ! -s "$MM2_FQ" ]]; then
  "$SAMTOOLS" fastq -F 0x900 "$MM2_TRIM" 2>/dev/null | gzip -c > "$MM2_FQ"
fi

# -- g. pbmm2 for the PacBio pipeline -----------------------------------------------------------
if [[ ! -s "$PBMM2_BAM" ]]; then
  say "pbmm2 (Iso-Seq/Pigeon input)"
  "$PBMM2" align "$FASTA" "$FLNC" "$PBMM2_BAM" --preset ISOSEQ --sort -j "$THREADS" \
    >"$LOG/01g_pbmm2.${READ_SET}.stdout.log" 2>"$LOG/01g_pbmm2.${READ_SET}.stderr.log"
  [[ -s "$PBMM2_BAM.bai" ]] || "$SAMTOOLS" index "$PBMM2_BAM"
fi

# -- summary -----------------------------------------------------------------------------------------
n_primary=$("$SAMTOOLS" view -c -F 0x900 "$MM2_UNTRIM")
echo "$n_primary" > "$IN/n_primary.txt"
{
  printf 'metric\tvalue\n'
  printf 'sample\t%s\n' "$S"
  printf 'read_set\t%s\n' "$READ_SET"
  printf 'source_flnc\t%s\n' "$SRC"
  printf 'screen_candidates\t%s\n' "$(wc -l < "$X/screen.names")"
  printf 'augmented_primary_sirv\t%s\n' "$(wc -l < "$X/sirv_primary.names")"
  printf 'augmented_primary_nonsirv\t%s\n' "$(awk -F'\t' '$2 !~ /^SIRV/' "$X/augmented.primary.tsv" | cut -f1 | sort -u | wc -l)"
  printf 'structural_selected\t%s\n' "$(wc -l < "$X/structural.names")"
  printf 'read_set_flnc\t%s\n' "$("$SAMTOOLS" view -c "$FLNC")"
  printf 'minimap2_primary_alignments\t%s\n' "$n_primary"
  printf 'minimap2_version\t%s\n' "$("$MINIMAP2" --version)"
  cat "$X/selection_summary.tsv" | sed 's/^/selection:/'
} > "$IN/extraction_summary.tsv"
say "done: $n_primary primary SIRV alignments in $MM2_UNTRIM"
