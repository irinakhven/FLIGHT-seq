#!/usr/bin/env bash
# SIRV caller comparison on the retina / organoid libraries.
#
#   bash run.sh --check                        # tools, envs, inputs; runs nothing
#   nohup bash run.sh > run.log 2>&1 &        # every sample, every phase (finished steps are skipped)
#   SAMPLES="BD206a" bash run.sh               # one sample
#   bash run.sh BD206a evaluate                # one phase of one sample
#   bash run.sh compare                        # cross-sample comparison tables only
#   nohup bash run.sh downsample > ds.log 2>&1 &   # depth-matched copies <S>_ds of $DS_SAMPLES, all phases
#   bash run.sh Lib1471_ds callers             # one phase of one depth-matched copy
#   bash run.sh --stop                         # stop a running pipeline and everything it started
#   nohup bash run.sh browser > browser.log 2>&1 &  # SIRV read-browser bundles for $BROWSER_SAMPLES
#
# Phases per sample (as in the BD144 benchmark, 01_extract_sirv.sh + 02_benchmark.sh):
#   extract   reads -> minimap2 screen vs SIRV genome -> GRCh38+SIRV check -> transcript-level
#             assignment + structural selection (aligned >= min(300, 0.8 x target), identity >= 0.95)
#             -> minimap2 splice:hq untrimmed (FlightCollapse) + 3'-trimmed BAM and FASTQ (others)
#   fc        FlightCollapse 0.6.3, annotation supplied / none, N = $FC_TOLS
#   callers   Bambu (both arms), IsoQuant (both), FLAIR correct+collapse (annotation) and
#             transcriptome with long-read junctions (none), FLAMES, Isosceles min1/min50
#   nullgtf   FLAMES and Isosceles against a null GTF (their annotation-free outcome)
#   evaluate  exact (junctions +-5 bp, ends +-50 bp) and chain matching vs the 84 SIRV models,
#             native output and >= 1/2/5/10/20/50 reads
#   fidelity  read classes vs truth
#   export    evaluation JSONs, models, fidelity tables -> $EXPORT/<S>/
#   browser   (not part of "all") read-browser bundle: reads + read classes + every caller's
#             models -> $EXPORT/browser/<S>.b64
# A failing caller never stops the run: it is logged to $WORK/<S>/caller_failures.tsv and
# scored as zero models.
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.sh"

# =============================================================================================
check() {
  local f e ok=1
  for f in "$FC" "$PYBIN" "$MINIMAP2" "$SAMTOOLS"; do command -v "$f" >/dev/null || { warn "not available: $f"; ok=0; }; done
  for f in "$FASTA" "$TRUTH" "$REF_ANN" "$REF_FC" "$REF_GENERIC" "$EMPTY" "$NULL_GTF"; do [[ -s "$f" ]] || { warn "missing: $f"; ok=0; }; done
  [[ "$CONFIRM_GRCH38" == 1 && ! -s "$AUG_FASTA" ]] && { warn "missing $AUG_FASTA (or set CONFIRM_GRCH38=0)"; ok=0; }
  "$PYBIN" -c "import pysam, numpy" 2>/dev/null || { warn "$PYBIN lacks pysam/numpy"; ok=0; }
  for e in "$BAMBU_ENV" "$ISOQUANT_ENV" "$FLAIR_ENV" "$FLAMES_ENV" "$ISOSCELES_ENV"; do
    env_prefix "$e" >/dev/null 2>&1 && say "env $e -> $(env_prefix "$e")" || { warn "conda env not found: $e"; ok=0; }
  done
  "$FC" --version 2>&1 | grep -q '0\.6\.' || { warn "$FC is not FlightCollapse 0.6.x"; ok=0; }
  local S
  for S in $SAMPLES; do f=$(source_bam "$S"); [[ -s "$f" ]] || { warn "[$S] missing reads: $f"; ok=0; }; done
  (( ok )) || die "fix the items above (paths live in config.sh)"
  say "OK: $("$FC" --version 2>&1 | head -1) · minimap2 $("$MINIMAP2" --version) · $("$SAMTOOLS" --version | head -1) · READ_SOURCE=$READ_SOURCE"
}

source_bam() {
  if [[ "$READ_SOURCE" == fltnc ]]; then
    awk -F'\t' -v s="$1" 'NR==1{for(i=1;i<=NF;i++) if($i=="fltnc_bam") c=i; next} $1==s{print $c}' "$RECOVERY_SUMMARY"
  else
    echo "$RECOVERY/$1/$1.Set4.primary_alignments.bam"
  fi
}

# GRCh38 + SIRV splice index, built once (minimap2 would otherwise rebuild it per sample)
aug_index() {
  local mmi="$WORK/ref/GRCh38_SIRV_Set4.splice.mmi"
  if [[ ! -s "$mmi" ]]; then
    mkdir -p "$WORK/ref"; say "building GRCh38+SIRV splice index (once)" >&2   # stdout is the return value
    "$MINIMAP2" -t "$THREADS" -x splice:hq -d "$mmi.partial" "$AUG_FASTA" 2>"$WORK/ref/index.log" && mv "$mmi.partial" "$mmi"
  fi
  echo "$mmi"
}

# =============================================================================================
setup_sample() {
  S=$1
  D="$WORK/$S"; X="$D/extract"; IN="$D/input"; RUN="$D/runs"; LOG="$D/logs"; EVAL="$D/evaluation"; FILT="$EVAL/filtered"
  MM2_UNTRIM="$IN/${S}_SIRV.minimap2.untrimmed.bam"
  MM2_TRIM="$IN/${S}_SIRV.minimap2.trim3p.bam"
  MM2_FQ="$IN/${S}_SIRV.minimap2.trim3p.fastq.gz"
  mkdir -p "$X" "$IN" "$RUN" "$LOG" "$EVAL"
}
normalize() { "$PYBIN" "$HERE/lib/normalize_gtf.py" "$@"; }
zero_gtf() { printf '##zero-model outcome: %s\n' "$2" > "$1"; }
safe() {
  say "[$S] $*"
  "$@" & local pid=$!
  if ! wait "$pid"; then
    printf '%s\t%s\t%s\n' "$(date '+%F %T')" "$S" "$*" >> "$D/caller_failures.tsv"
    warn "[$S] FAILED: $* (logs in $LOG)"
  fi
}

# --- extract ---------------------------------------------------------------------------------
# filter_fastq IN.fastq.gz NAMES OUT.fastq.gz : keep the records whose name is listed
filter_fastq() {
  "$PYBIN" - "$1" "$2" "$3" <<'PY'
import gzip, sys
names = set(open(sys.argv[2]).read().split())
with gzip.open(sys.argv[1], "rt") as fin, gzip.open(sys.argv[3] + ".partial", "wt", compresslevel=1) as fout:
    while True:
        rec = [fin.readline() for _ in range(4)]
        if not rec[0]:
            break
        if rec[0][1:].split()[0] in names:
            fout.writelines(rec)
PY
  mv "$3.partial" "$3"
}

# the benchmark's alignment of $IN/<S>_SIRV.structural.fastq.gz; 3' trim for the other callers
align_selected() {
  if [[ ! -s "$MM2_UNTRIM.bai" ]]; then
    say "[$S] minimap2 splice:hq (selected reads)"
    "$MINIMAP2" -t "$THREADS" -ax splice:hq -uf --secondary=no --MD -R "@RG\tID:${S}_SIRV\tSM:${S}\tPL:PACBIO" \
      "$FASTA" "$IN/${S}_SIRV.structural.fastq.gz" 2>"$LOG/minimap2.log" \
      | "$SAMTOOLS" sort -@ 4 -o "$MM2_UNTRIM" - && "$SAMTOOLS" index "$MM2_UNTRIM"
  fi
  if [[ ! -s "$MM2_TRIM.bai" ]]; then
    say "[$S] 3' soft-clip trim"
    "$PYBIN" "$HERE/lib/trim_softclips_fast.py" --in "$MM2_UNTRIM" --out "$MM2_TRIM" --threads 8 --no-trim-5p \
      --qc "$IN/${S}_SIRV.trim3p.qc.tsv" --index > "$LOG/trim.log" 2>&1
  fi
  [[ -s "$MM2_FQ" ]] || "$SAMTOOLS" fastq -F 0x900 "$MM2_TRIM" 2>/dev/null | gzip -c > "$MM2_FQ"
  # never hand an empty read set to the callers
  local n; n=$("$SAMTOOLS" view -c -F 0x900 "$MM2_UNTRIM")
  (( n >= MIN_SIRV_READS )) || die "[$S] only $n SIRV reads after extraction; check $LOG/*.log and $X/, then rm -rf $D and rerun"
}

# --- depth-matched copies of the deep samples ------------------------------------------------
# <S>_ds = a seeded random subset of <S>'s selected reads, sized to the median (or mean) number
# of selected reads in $DS_REFERENCE. Everything downstream is the normal pipeline.
ds_parent() { [[ "$1" == *_ds ]] && echo "${1%_ds}"; return 0; }
ds_target() {
  if [[ "$DS_TARGET" =~ ^[0-9]+$ ]]; then echo "$DS_TARGET"; return; fi
  local r f; local -a counts=()
  for r in $DS_REFERENCE; do
    f="$WORK/$r/extract/structural.names"
    [[ -s "$f" ]] || die "reference sample $r has no selected reads yet ($f); run it first"
    counts+=("$(wc -l < "$f")")
  done
  "$PYBIN" -c 'import statistics, sys; v=[int(x) for x in sys.argv[2:]]; print(round(statistics.median(v) if sys.argv[1]=="median" else statistics.mean(v)))' "$DS_TARGET" "${counts[@]}"
}
phase_extract_ds() {
  local P; P=$(ds_parent "$S")
  local PX="$WORK/$P/extract" PIN="$WORK/$P/input" target n
  [[ -s "$PX/structural.names" && -s "$PIN/${P}_SIRV.structural.fastq.gz" ]] \
    || die "[$S] parent $P has not been extracted yet (run: bash run.sh $P extract)"
  if [[ ! -s "$X/structural.names" ]]; then
    target=$(ds_target); n=$(wc -l < "$PX/structural.names")
    say "[$S] downsampling $P: $n -> $(( target < n ? target : n )) selected reads (DS_TARGET=$DS_TARGET of: $DS_REFERENCE; seed $DS_SEED)"
    "$PYBIN" - "$PX/structural.names" "$target" "$DS_SEED" "$X/structural.names.partial" <<'PY'
import random, sys
names = sorted(set(open(sys.argv[1]).read().split()))
k = min(int(sys.argv[2]), len(names))
keep = random.Random(int(sys.argv[3])).sample(names, k)
open(sys.argv[4], "w").write("\n".join(sorted(keep)) + "\n")
PY
    mv "$X/structural.names.partial" "$X/structural.names"
    { printf 'parent\tparent_selected\ttarget\tkept\tds_target\tds_reference\tseed\n'
      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$P" "$n" "$target" "$(wc -l < "$X/structural.names")" "$DS_TARGET" "$DS_REFERENCE" "$DS_SEED"
    } > "$X/downsample.tsv"
  fi
  [[ -s "$IN/${S}_SIRV.structural.fastq.gz" ]] || filter_fastq "$PIN/${P}_SIRV.structural.fastq.gz" "$X/structural.names" "$IN/${S}_SIRV.structural.fastq.gz"
  align_selected
  {
    printf 'metric\tvalue\n'
    printf 'sample\t%s\ndownsampled_from\t%s\n' "$S" "$P"
    awk -F'\t' 'NR==2{printf "parent_selected\t%s\ntarget\t%s\nstructural_selected\t%s\nds_rule\t%s of %s (seed %s)\n",$2,$3,$4,$5,$6,$7}' "$X/downsample.tsv"
    printf 'primary_alignments\t%s\n' "$("$SAMTOOLS" view -c -F 0x900 "$MM2_UNTRIM")"
  } > "$IN/extraction_summary.tsv"
}

phase_extract() {
  if [[ -n "$(ds_parent "$S")" ]]; then phase_extract_ds; return; fi
  local src tx_fa="$WORK/ref/set4_transcripts.fa"
  src=$(source_bam "$S")
  mkdir -p "$WORK/ref"
  [[ -s "$tx_fa" ]] || "$PYBIN" "$HERE/lib/make_transcript_fasta.py" --gtf "$REF_ANN" --fasta "$FASTA" --out "$tx_fa"

  # a. candidate reads (primary records only), then a spliced screen vs the SIRV genome
  if [[ ! -s "$X/candidates.fastq.gz" ]]; then
    say "[$S] candidate reads from $src"
    "$SAMTOOLS" view -b -F 0x900 "$src" | "$SAMTOOLS" fastq - 2>"$LOG/candidates.fastq.log" | gzip -1 > "$X/candidates.fastq.gz.partial"
    mv "$X/candidates.fastq.gz.partial" "$X/candidates.fastq.gz"
  fi
  if [[ ! -s "$X/screen.names" ]]; then
    say "[$S] screen: minimap2 splice:hq vs SIRV Set 4 genome"
    "$MINIMAP2" -t "$THREADS" -ax splice:hq -uf --secondary=no "$FASTA" "$X/candidates.fastq.gz" 2>"$LOG/screen.minimap2.log" \
      | "$SAMTOOLS" view -F 0x904 - | awk -F'\t' '$3 ~ /^SIRV/ {print $1}' | sort -u > "$X/screen.names.partial"
    mv "$X/screen.names.partial" "$X/screen.names"
  fi
  # b. GRCh38 + SIRV check: keep reads whose primary hit is a SIRV contig
  if [[ ! -s "$X/sirv_primary.names" ]]; then
    if [[ "$CONFIRM_GRCH38" == 1 ]]; then
      local mmi; mmi=$(aug_index)
      say "[$S] GRCh38+SIRV check"
      [[ -s "$X/screen.fastq.gz" ]] || filter_fastq "$X/candidates.fastq.gz" "$X/screen.names" "$X/screen.fastq.gz"
      "$MINIMAP2" -t "$THREADS" -ax splice:hq -uf --secondary=no "$mmi" "$X/screen.fastq.gz" 2>"$LOG/grch38_check.minimap2.log" \
        | "$SAMTOOLS" view -F 0x904 - | cut -f1,3 > "$X/augmented.primary.tsv"
      awk -F'\t' '$2 ~ /^SIRV/ {print $1}' "$X/augmented.primary.tsv" | sort -u > "$X/sirv_primary.names.partial"
    else
      cp "$X/screen.names" "$X/sirv_primary.names.partial"
    fi
    mv "$X/sirv_primary.names.partial" "$X/sirv_primary.names"
  fi
  # c. transcript-level assignment + structural selection (the benchmark's rule)
  if [[ ! -s "$X/structural.names" ]]; then
    say "[$S] transcript assignment + structural selection"
    [[ -s "$X/sirv_primary.fastq.gz" ]] || filter_fastq "$X/candidates.fastq.gz" "$X/sirv_primary.names" "$X/sirv_primary.fastq.gz"
    "$MINIMAP2" -t "$THREADS" -ax map-hifi --secondary=no "$tx_fa" "$X/sirv_primary.fastq.gz" 2>"$LOG/tx.minimap2.log" \
      | "$SAMTOOLS" view -b -o "$X/sirv_tx.bam" -
    "$PYBIN" "$HERE/lib/select_sirv_reads.py" --bam "$X/sirv_tx.bam" --gtf "$REF_ANN" \
      --assignments "$X/sirv_assignments.tsv" --structural-names "$X/structural.names.partial" \
      --all-names "$X/tx_assigned.names" > "$X/selection_summary.tsv"
    mv "$X/structural.names.partial" "$X/structural.names"
  fi
  # d. reads of the selected set, then the benchmark's alignment (align_selected)
  [[ -s "$IN/${S}_SIRV.structural.fastq.gz" ]] || filter_fastq "$X/sirv_primary.fastq.gz" "$X/structural.names" "$IN/${S}_SIRV.structural.fastq.gz"
  align_selected
  {
    printf 'metric\tvalue\n'
    printf 'sample\t%s\nread_source\t%s\nsource_bam\t%s\n' "$S" "$READ_SOURCE" "$(source_bam "$S")"
    printf 'candidates\t%s\n' "$(( $(zcat "$X/candidates.fastq.gz" | wc -l) / 4 ))"
    printf 'sirv_screen\t%s\n' "$(wc -l < "$X/screen.names")"
    printf 'sirv_primary_after_grch38\t%s\n' "$(wc -l < "$X/sirv_primary.names")"
    printf 'structural_selected\t%s\n' "$(wc -l < "$X/structural.names")"
    printf 'primary_alignments\t%s\n' "$("$SAMTOOLS" view -c -F 0x900 "$MM2_UNTRIM")"
    sed 's/^/selection:/' "$X/selection_summary.tsv"
  } > "$IN/extraction_summary.tsv"
}

# --- FlightCollapse 0.6.3 ------------------------------------------------------------------------
fc_one() {
  local arm=$1 n=$2 ann out pfx
  [[ "$arm" == reference_supplied ]] && ann=$REF_FC || ann=$EMPTY
  out="$RUN/$arm/flightcollapse/N$n"; pfx="fc_${arm}_N$n"; mkdir -p "$out"
  if [[ ! -s "$out/$pfx.gff" ]]; then
    # shellcheck disable=SC2086
    "$FC" run -b "$MM2_UNTRIM" -g "$ann" -f "$FASTA" -o "$out" -p "$pfx" $FC_EXTRA \
      --end3-tolerance "$n" --set parallel.workers="$FC_WORKERS" >"$LOG/$pfx.log" 2>&1
  fi
  normalize -i "$out/$pfx.gff" -o "$out/models.gtf" --tool flightcollapse >>"$LOG/$pfx.log" 2>&1
}
phase_fc() { local arm n; for arm in reference_supplied annotation_free; do for n in $FC_TOLS; do safe fc_one "$arm" "$n"; done; done; }

# --- comparators (commands as in 02_benchmark.sh) -----------------------------------------------
run_bambu() (
  local arm=$1 out="$RUN/$1/bambu"; mkdir -p "$out/raw"
  use_env "$BAMBU_ENV"
  export BIOCONDUCTOR_ONLINE_VERSION_DIAGNOSIS=FALSE R_BIOC_VERSION=3.22
  if [[ ! -s "$out/raw/extended_annotations.gtf" ]]; then
    if [[ "$arm" == reference_supplied ]]; then
      Rscript --vanilla "$HERE/callers/run_bambu_serial.R" "$MM2_TRIM" "$REF_GENERIC" "$FASTA" "$out/raw" \
        >"$LOG/bambu_${arm}.stdout.log" 2>"$LOG/bambu_${arm}.stderr.log"
    else
      Rscript --vanilla "$HERE/callers/run_bambu_denovo.R" "$MM2_TRIM" "$FASTA" "$out/raw" \
        >"$LOG/bambu_${arm}.stdout.log" 2>"$LOG/bambu_${arm}.stderr.log"
    fi
  fi
  normalize -i "$out/raw/extended_annotations.gtf" -o "$out/models.gtf" \
    --tool bambu_denovo --counts "$out/raw/counts_transcript.txt" --count-id-col TXNAME --count-val-col sum
)

iq_polya_args() {
  local help; help=$("$1" --help 2>&1 || true)
  [[ "$IQ_POLYA" != auto ]] && { echo "$IQ_POLYA"; return; }
  if grep -q -- "--polya_trimmed" <<<"$help"; then
    local choices; choices=$(grep -A2 -- "--polya_trimmed" <<<"$help" | grep -o "{[^}]*}" | head -1)
    if [[ -n "$choices" ]]; then
      for c in all stranded; do [[ "$choices" == *"$c"* ]] && { echo "--polya_trimmed $c"; return; }; done
    else echo "--polya_trimmed"; return; fi
  fi
  grep -q -- "--polya_requirement" <<<"$help" && echo "--polya_requirement never"
}
make_iq_gtf() {   # one gene record per SIRV locus and strand, gene_id identical on every row
  local out="$RUN/reference_supplied/isoquant/set4.isoquant.gtf"
  mkdir -p "$(dirname "$out")"
  "$PYBIN" - "$REF_GENERIC" "$out" <<'PY'
import re, sys
from collections import defaultdict
src, dst = sys.argv[1], sys.argv[2]
G = re.compile(r'gene_id "([^"]+)"'); T = re.compile(r'transcript_id "([^"]+)"')
rows, span, strand = [], defaultdict(lambda: [10**12, 0]), {}
for line in open(src):
    if line.startswith("#"): continue
    f = line.rstrip("\n").split("\t")
    if len(f) != 9 or f[2] not in ("transcript", "exon"): continue
    g = G.search(f[8]).group(1); t = T.search(f[8]).group(1)
    gid = f"{g}__{'plus' if f[6] == '+' else 'minus'}"
    f[8] = f'gene_id "{gid}"; transcript_id "{t}";'
    rows.append(f); s = span[(f[0], gid)]; s[0] = min(s[0], int(f[3])); s[1] = max(s[1], int(f[4])); strand[(f[0], gid)] = f[6]
with open(dst, "w") as out:
    done = set()
    for f in rows:
        key = (f[0], re.search(r'gene_id "([^"]+)"', f[8]).group(1))
        if key not in done:
            done.add(key); a, b = span[key]
            out.write("\t".join([f[0], "sirv", "gene", str(a), str(b), ".", strand[key], ".", f'gene_id "{key[1]}";']) + "\n")
        out.write("\t".join(f) + "\n")
PY
  echo "$out"
}
run_isoquant() (
  local arm=$1 out="$RUN/$1/isoquant" label="${S}_SIRV_${1}"; mkdir -p "$out/raw"
  use_env "$ISOQUANT_ENV"
  local bin models counts polya gtf
  bin=$(command -v isoquant.py || command -v isoquant)
  polya=$(iq_polya_args "$bin"); echo "$polya" > "$out/polya_args.txt"
  models=$(find "$out/raw" -name '*transcript_models.gtf' -size +0 2>/dev/null | head -1)
  if [[ -z "$models" ]]; then
    local -a extra=()
    if [[ "$arm" == reference_supplied ]]; then gtf=$(make_iq_gtf); extra=(--genedb "$gtf" --complete_genedb --genedb_output "$out/raw"); fi
    # shellcheck disable=SC2086
    NUMBA_CACHE_DIR="$D/numba_cache" "$bin" --reference "$FASTA" "${extra[@]}" \
      --bam "$MM2_TRIM" --data_type pacbio_ccs --fl_data $polya --threads "$THREADS" \
      --labels "$label" --output "$out/raw" \
      >"$LOG/isoquant_${arm}.stdout.log" 2>"$LOG/isoquant_${arm}.stderr.log"
    models=$(find "$out/raw" -name '*transcript_models.gtf' -size +0 | head -1)
  fi
  counts=$(find "$out/raw" \( -name '*discovered_transcript_counts.tsv' -o -name '*transcript_model_counts.tsv' \) -size +0 | head -1)
  normalize -i "$models" -o "$out/models.gtf" --tool "isoquant_$arm" --counts "$counts" --count-id-col 1 --count-val-col sum
)

run_flair_ref() (   # FLAIR correct + collapse with the annotation
  local out="$RUN/reference_supplied/flair" prefix="$RUN/reference_supplied/flair/flair"; mkdir -p "$out"
  use_env "$FLAIR_ENV"
  [[ -s "$out/reads.bed12" ]] || bedtools bamtobed -bed12 -i "$MM2_TRIM" > "$out/reads.bed12"
  # flair correct aborts the whole run on a single read it cannot convert to junctions
  # ("Read skipped: Conversion of <read> ... failed", then a TypeError in correctReads).
  # Drop the reads it names and retry; the dropped reads are listed in flair_dropped_reads.txt.
  local query="$out/reads.bed12" try bad
  for try in 1 2 3 4 5; do
    [[ -s "${prefix}_all_corrected.bed" ]] && break
    ( cd "$out" && flair correct -q "$query" -f "$REF_GENERIC" -t "$THREADS" -o "$prefix" \
        >"$LOG/flair_ref.correct.stdout.log" 2>"$LOG/flair_ref.correct.stderr.log" ) && continue
    bad=$(grep -o 'Conversion of [^ ]*' "$LOG/flair_ref.correct.stderr.log" | awk '{print $3}' | sort -u)
    [[ -n "$bad" ]] || { echo "flair correct failed (see $LOG/flair_ref.correct.stderr.log)" >&2; return 1; }
    echo "$bad" >> "$out/flair_dropped_reads.txt"
    echo "[flair] correct failed on $(echo "$bad" | wc -l) read(s); dropping them and retrying ($try)" >&2
    awk 'NR==FNR{x[$1]; next} !($4 in x)' "$out/flair_dropped_reads.txt" "$out/reads.bed12" > "$out/reads.filtered.bed12"
    query="$out/reads.filtered.bed12"
  done
  [[ -s "${prefix}_all_corrected.bed" ]] || { echo "flair correct failed after retries" >&2; return 1; }
  if [[ ! -s "${prefix}.isoforms.gtf" ]]; then
    cd "$out" && flair collapse -g "$FASTA" -f "$REF_GENERIC" -r "$MM2_FQ" -q "${prefix}_all_corrected.bed" -t "$THREADS" -o "$prefix" --generate_map \
      >"$LOG/flair_ref.collapse.stdout.log" 2>"$LOG/flair_ref.collapse.stderr.log"
  fi
  awk -F'\t' 'BEGIN{OFS="\t"; print "id","count"} {n=split($2,a,","); id=$1; sub(/_SIRV.*$/, "", id); print id,n}' \
    "${prefix}.isoform.read.map.txt" > "$out/counts.tsv"
  normalize -i "${prefix}.isoforms.gtf" -o "$out/models.gtf" --tool flair --counts "$out/counts.tsv" --count-id-col 1 --count-val-col 2
)
run_flair_noref() (  # FLAIR 3 transcriptome with a junction BED from the long reads, no annotation
  local out="$RUN/annotation_free/flair_transcriptome" prefix="$RUN/annotation_free/flair_transcriptome/flair"; mkdir -p "$out"
  [[ -s "$out/lr_junctions.bed" ]] || "$PYBIN" "$HERE/lib/lr_junctions_bed.py" --bam "$MM2_TRIM" --out "$out/lr_junctions.bed" > "$out/lr_junctions.summary.txt"
  use_env "$FLAIR_ENV"
  if [[ ! -s "${prefix}.isoforms.gtf" ]]; then
    flair transcriptome -b "$MM2_TRIM" -g "$FASTA" -o "$prefix" -t "$THREADS" \
      --junction_bed "$out/lr_junctions.bed" --junction_support "$FLAIR_LR_JUNC_SUPPORT" \
      >"$LOG/flair_transcriptome.stdout.log" 2>"$LOG/flair_transcriptome.stderr.log"
  fi
  local rmap; rmap=$(find "$out" -name '*isoform.read.map.txt' -size +0 | head -1)
  awk -F'\t' 'BEGIN{OFS="\t"; print "id","count"} {n=split($2,a,","); id=$1; sub(/_[^_]*:[0-9]+$/, "", id); print id,n}' "$rmap" > "$out/counts.tsv"
  normalize -i "${prefix}.isoforms.gtf" -o "$out/models.gtf" --tool flair_transcriptome --counts "$out/counts.tsv" --count-id-col 1 --count-val-col 2
)

flames_env() {
  use_env "$FLAMES_ENV"
  mkdir -p "$BASILISK_DIR"; export BASILISK_EXTERNAL_DIR="$BASILISK_DIR"
  [[ -d "$BASILISK_CONDA" ]] && export BASILISK_EXTERNAL_CONDA="$BASILISK_CONDA"
  return 0
}
run_flames() (   # run_flames ANNOTATION OUTDIR
  local gtf=$1 out=$2 tag; tag=$(basename "$out"); mkdir -p "$out/raw"
  flames_env
  if ! find "$out/raw" \( -name 'isoform_annotated.filtered.gff3' -o -name 'isoform_annotated.gff3' \) -size +0 | grep -q .; then
    Rscript --vanilla "$HERE/callers/run_flames_sirv.R" "$MM2_TRIM" "$gtf" "$FASTA" "$out/raw" "$THREADS" \
      >"$LOG/$tag.stdout.log" 2>"$LOG/$tag.stderr.log"
  fi
  local models
  models=$(find "$out/raw" -name 'isoform_annotated.filtered.gff3' -size +0 | head -1)
  [[ -n "$models" ]] || models=$(find "$out/raw" -name 'isoform_annotated.gff3' -size +0 | head -1)
  "$PYBIN" "$HERE/lib/extract_gff3_support.py" "$models" "$out/support.tsv"
  normalize -i "$models" -o "$out/models.gtf" --tool flames --counts "$out/support.tsv" --count-id-col transcript_id --count-val-col n_reads
)
run_isosceles() (   # run_isosceles MIN_READS ANNOTATION OUTDIR
  local mr=$1 gtf=$2 out=$3 tag; tag=$(basename "$out"); mkdir -p "$out/raw"
  use_env "$ISOSCELES_ENV"
  if [[ ! -s "$out/raw/isosceles.gtf" ]]; then
    Rscript --vanilla "$HERE/callers/run_isosceles_serial.R" "$MM2_TRIM" "$gtf" "$FASTA" "$out/raw" "$mr" \
      >"$LOG/$tag.stdout.log" 2>"$LOG/$tag.stderr.log"
  fi
  normalize -i "$out/raw/isosceles.gtf" -o "$out/models.gtf" --tool isosceles --counts "$out/raw/counts.tsv" --count-id-col 1 --count-val-col 2
)

phase_callers() {
  safe run_bambu reference_supplied; safe run_bambu annotation_free
  safe run_isoquant reference_supplied; safe run_isoquant annotation_free
  safe run_flair_ref; safe run_flair_noref
  safe run_flames "$REF_GENERIC" "$RUN/reference_supplied/flames"
  safe run_isosceles 1 "$REF_GENERIC" "$RUN/reference_supplied/isosceles_min1"
  safe run_isosceles 50 "$REF_GENERIC" "$RUN/reference_supplied/isosceles_min50"
}
# Callers that need an annotation, given a parser-safe null GTF: their annotation-free outcome.
# Expected to fail or return nothing (as for BD144); the exit status is recorded, never fatal.
phase_nullgtf() {
  local A="$RUN/annotation_free" spec tag st
  for spec in "flames|flames_null_gtf" "isosceles 1|isosceles_min1_null_gtf" "isosceles 50|isosceles_min50_null_gtf"; do
    tag=${spec#*|}
    if [[ ! -e "$A/$tag/models.gtf" ]]; then
      set +e
      case "${spec%%|*}" in
        flames) run_flames "$NULL_GTF" "$A/$tag" >>"$LOG/$tag.wrapper.log" 2>&1 ;;
        "isosceles 1") run_isosceles 1 "$NULL_GTF" "$A/$tag" >>"$LOG/$tag.wrapper.log" 2>&1 ;;
        "isosceles 50") run_isosceles 50 "$NULL_GTF" "$A/$tag" >>"$LOG/$tag.wrapper.log" 2>&1 ;;
      esac
      st=$?; set -e
      mkdir -p "$A/$tag"; echo "$st" > "$A/$tag/exit_status.txt"
      say "[$S] $tag (null GTF): exit $st -- expected to yield no models, as for BD144"
      [[ $st -eq 0 && -s "$A/$tag/models.gtf" ]] || zero_gtf "$A/$tag/models.gtf" "$tag exit=$st"
    fi
  done
}

# --- evaluation ------------------------------------------------------------------------------
# label|run dir ; FlightCollapse labels added per tolerance
REF_SPECS=("Bambu|reference_supplied/bambu" "IsoQuant|reference_supplied/isoquant" "FLAIR|reference_supplied/flair"
           "FLAMES|reference_supplied/flames" "Isosceles_min1|reference_supplied/isosceles_min1"
           "Isosceles_min50|reference_supplied/isosceles_min50")
FREE_SPECS=("Bambu|annotation_free/bambu" "IsoQuant|annotation_free/isoquant" "FLAIR|annotation_free/flair_transcriptome"
            "FLAMES_nullGTF|annotation_free/flames_null_gtf" "Isosceles_min1_nullGTF|annotation_free/isosceles_min1_null_gtf"
            "Isosceles_min50_nullGTF|annotation_free/isosceles_min50_null_gtf")
eval_arm() {   # eval_arm ARM SUPPORT SPEC...
  local arm=$1 sup=$2; shift 2
  local -a preds=(); local spec label src dst n
  local -a specs=("$@")
  for n in $FC_TOLS; do specs+=("FlightCollapse_063_N$n|$arm/flightcollapse/N$n"); done
  for spec in "${specs[@]}"; do
    label=${spec%%|*}; src="$RUN/${spec#*|}/models.gtf"
    if [[ ! -e "$src" ]]; then
      mkdir -p "$(dirname "$src")"; zero_gtf "$src" "$label produced no output"
      printf '%s\t%s\n' "$arm" "$label" >> "$D/missing_outputs.tsv"
    fi
    if [[ "$sup" == native ]]; then dst=$src
    else dst="$FILT/$sup/$arm/$label.gtf"; mkdir -p "$(dirname "$dst")"
      "$PYBIN" "$HERE/lib/filter_normalized_gtf.py" "$src" "$dst" --min-reads "${sup#ge}" >/dev/null; fi
    preds+=(--prediction "$label=$dst")
  done
  "$PYBIN" "$HERE/lib/evaluate_structures.py" --truth "$TRUTH" --bam "$MM2_TRIM" --fuzzy 5 "${preds[@]}" \
    --out-prefix "$EVAL/$arm.$sup" > /dev/null
}
phase_evaluate() {
  rm -f "$D/missing_outputs.tsv"
  local sup
  for sup in native $(printf 'ge%s ' $SUPPORT_THRESHOLDS); do
    say "[$S] evaluate support=$sup"
    eval_arm reference_supplied "$sup" "${REF_SPECS[@]}"
    eval_arm annotation_free "$sup" "${FREE_SPECS[@]}"
  done
}
phase_fidelity() {
  local rf="$EVAL/read_fidelity/${S}.trim3p"
  [[ -s "$rf.read_detail.tsv" ]] && return 0
  say "[$S] read classes vs truth"
  "$PYBIN" "$HERE/lib/classify_sirv_read_fidelity.py" --bam "$MM2_TRIM" --truth "$TRUTH" --fuzzy 5 --out-prefix "$rf" > "$LOG/fidelity.log" 2>&1
}
phase_export() {
  local O="$EXPORT/$S" f
  rm -rf "$O"; mkdir -p "$O"
  ( cd "$D"
    for f in evaluation/*.summary.json evaluation/read_fidelity/*.summary.tsv evaluation/read_fidelity/*.target_summary.tsv \
             input/extraction_summary.tsv input/*.trim3p.qc.tsv caller_failures.tsv missing_outputs.tsv \
             runs/*/*/exit_status.txt runs/*/isoquant/polya_args.txt runs/*/flair_transcriptome/lr_junctions.summary.txt; do
      [[ -s "$f" ]] && { mkdir -p "$O/$(dirname "$f")"; cp "$f" "$O/$f"; }
    done
    for f in runs/*/*/models.gtf runs/*/flightcollapse/*/models.gtf; do
      [[ -e "$f" ]] && { mkdir -p "$O/$(dirname "$f")"; gzip -9nc "$f" > "$O/$f.gz"; }
    done ) || true
  {
    printf 'field\tvalue\n'
    printf 'sample\t%s\n' "$S"
    printf 'flightcollapse\t%s\n' "$("$FC" --version 2>&1 | head -1)"
    printf 'minimap2\t%s\n' "$("$MINIMAP2" --version)"
    printf 'fc_settings\t%s --end3-tolerance {%s} parallel.workers=%s\n' "$FC_EXTRA" "$FC_TOLS" "$FC_WORKERS"
    printf 'read_source\t%s\n' "$READ_SOURCE"
    printf 'grch38_check\t%s\n' "$CONFIRM_GRCH38"
  } > "$O/methods_manifest.tsv"
  say "[$S] exported -> $O ($(du -sh "$O" | cut -f1))"
}

phase_browser() {
  local rf="$EVAL/read_fidelity/${S}.trim3p" O="$EXPORT/browser" spec n f
  [[ -s "$MM2_UNTRIM.bai" && -s "$rf.read_detail.tsv" ]] || die "[$S] needs the extract and fidelity phases first (bash run.sh $S all)"
  mkdir -p "$O"
  local -a models=()
  for n in $FC_TOLS; do
    models+=(--model "reference_supplied:FC060_N$n=$RUN/reference_supplied/flightcollapse/N$n/models.gtf")
    models+=(--model "annotation_free:FC060_N$n=$RUN/annotation_free/flightcollapse/N$n/models.gtf")
  done
  for spec in "${REF_SPECS[@]}"; do models+=(--model "reference_supplied:${spec%%|*}=$RUN/${spec#*|}/models.gtf"); done
  for spec in "${FREE_SPECS[@]}"; do
    f="$RUN/${spec#*|}/models.gtf"
    # FLAMES / Isosceles given a null GTF return no SIRV models: an empty track, not a missing one
    [[ ! -e "$f" && "${spec%%|*}" == *_nullGTF ]] && f=$EMPTY
    models+=(--model "annotation_free:${spec%%|*}=$f")
  done
  say "[$S] read-browser bundle"
  "$PYBIN" "$HERE/lib/browser_bundle.py" --name "$S" --bam "$MM2_UNTRIM" --read-detail "$rf.read_detail.tsv" --truth "$TRUTH" \
    "${models[@]}" --out "$O/$S.b64.partial" 2> "$LOG/browser_bundle.log" \
    || die "[$S] browser bundle failed (see $LOG/browser_bundle.log)"
  mv "$O/$S.b64.partial" "$O/$S.b64"
  {
    printf 'metric\tvalue\n'
    printf 'sample\t%s\n' "$S"
    printf 'selected_sirv_reads\t%s\n' "$("$SAMTOOLS" view -c -F 0x900 "$MM2_UNTRIM")"
    printf 'flightcollapse\t%s\n' "$("$FC" --version 2>&1 | head -1)"
    printf 'minimap2\t%s\n' "$("$MINIMAP2" --version)"
    printf 'read_source\t%s\n' "$READ_SOURCE"
  } > "$O/$S.manifest.tsv"
  say "[$S] bundle -> $O/$S.b64 ($(du -h "$O/$S.b64" | cut -f1))"
}

one_sample() {
  setup_sample "$1"
  local phase=${2:-all}
  case "$phase" in
    extract) phase_extract ;;
    fc) phase_fc ;;
    callers) phase_callers ;;
    nullgtf) phase_nullgtf ;;
    evaluate) phase_evaluate ;;
    fidelity) phase_fidelity ;;
    export) phase_export ;;
    browser) phase_browser ;;
    all) phase_extract; phase_fc; phase_callers; phase_nullgtf; phase_evaluate; phase_fidelity; phase_export ;;
    *) die "unknown phase $phase (extract fc callers nullgtf evaluate fidelity export browser all)" ;;
  esac
  say "[$S] phase=$phase done"
}

# =============================================================================================
mkdir -p "$WORK" "$EXPORT"
# One run at a time. The lock is held on this script file itself, which nobody deletes, so
# a second copy (e.g. after a restart while the first is still alive) refuses to start.
exec 9<"$HERE/run.sh"
if [[ "${1:-}" != --stop ]]; then
  flock -n 9 || die "another run of this pipeline is active (pid $(cat "$WORK/run.pid" 2>/dev/null)) -- stop it first: bash run.sh --stop"
  echo $$ > "$WORK/run.pid"
fi
kill_tree() { local c; for c in $(pgrep -P "$1" 2>/dev/null); do kill_tree "$c"; done; kill "$1" 2>/dev/null || true; }
if [[ "${1:-}" == --stop ]]; then
  if [[ -s "$WORK/run.pid" ]] && kill -0 "$(cat "$WORK/run.pid")" 2>/dev/null; then
    say "stopping run $(cat "$WORK/run.pid") and all its children"; kill_tree "$(cat "$WORK/run.pid")"
  else say "no recorded run is alive"; fi
  sleep 3
  left=$(pgrep -af "run.sh|isoquant|flair|Rscript|flightcollapse|minimap2" | grep -v -e pgrep -e "run.sh --stop" || true)
  [[ -n "$left" ]] && { warn "still running (check whether these belong to this pipeline):"; echo "$left" >&2; }
  exit 0
fi
case "${1:-}" in
  --check) check; exit 0 ;;
  compare) "$PYBIN" "$HERE/lib/compare.py" --export "$EXPORT"; exit 0 ;;
  browser)
      mkdir -p "$EXPORT/browser"
      for S in $BROWSER_SAMPLES; do ( one_sample "$S" browser ) || warn "[$S] no bundle -- see $WORK/$S/logs/browser_bundle.log"; done
      for S in $BROWSER_SAMPLES; do printf '%s\n' "${BROWSER_TABLE[@]}" | awk -F'|' -v s="$S" '$1==s'; done > "$EXPORT/browser/samples.tsv"
      say "browser bundles: $EXPORT/browser" ;;
  downsample)
      check
      for S in $DS_SAMPLES; do ( one_sample "${S}_ds" all ) || warn "[${S}_ds] stopped -- see $WORK/${S}_ds/logs"; done
      "$PYBIN" "$HERE/lib/compare.py" --export "$EXPORT" ;;
  "") check
      for S in $SAMPLES; do ( one_sample "$S" all ) || warn "[$S] stopped -- see $WORK/$S/logs"; done
      "$PYBIN" "$HERE/lib/compare.py" --export "$EXPORT" ;;
  *)  check; one_sample "$1" "${2:-all}" ;;
esac
