#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# =============================================================================
# Settle every input question before anything expensive starts.
#
#   bash 00_preflight.sh
#   REF_CANDIDATES="/path/a.fa /path/b.fa" bash 00_preflight.sh
#
# WHAT IT DECIDES, AND WHY IT IS A SEPARATE STAGE
#
# 1. WHICH GENOME. The last whole-genome round died nine times, ~90 minutes
#    each, because the BAMs were aligned against a UCSC-named reference while
#    data/references/GRCh38.primary_assembly.genome.fa names its scaffolds the
#    Ensembl way (chr1..chrM, then GL000008.2 -- 194 sequences, only 25 of them
#    spelled the way the BAM spells them). Isosceles was the only caller that
#    crashed on it; the rest silently carried reads no annotation could cover.
#    This checks each candidate genome against each BAM's ACTUAL READ-BEARING
#    contigs and writes the winner to work/.reference_ok. Every later stage
#    refuses to start without that file.
#
# 2. WHERE CELLS COME FROM. The reproducibility grid needs a cell count per
#    junction chain. Either the BAM carries a CB tag, or cell identity has to
#    be joined from the barcode/UMI table by read name. Which one is a fact
#    about these files, not a preference, so it is measured here and recorded
#    in work/.cells_source rather than assumed by the counting pass.
#
# 3. WHETHER THE INPUTS EXIST AT ALL -- BAMs, indexes, annotation, the
#    flightcollapse 0.5.1 output we are not re-running, the tool environments,
#    and enough disk for what is about to be written.
#
# It reads nothing it does not need and writes only two marker files plus a log.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"

PROBE_READS=${PROBE_READS:-200000}
LOG=$WORK/preflight.log
exec > >(tee "$LOG") 2>&1

say "bench_050 preflight   $(date -Is)"
echo "   bench:   $BENCH"
echo "   samples: $SAMPLES"
echo "   tools:   $TOOLS"

rc=0
note() { printf '   %-14s %s\n' "$1" "$2"; }
bad()  { printf '   %-14s %s\n' "FAIL" "$*" >&2; rc=1; }

use_env "$PREP_ENV"
need samtools

# ---------------------------------------------------------------- 1. inputs
say "inputs"
declare -a BAMS=()
for s in $SAMPLES; do
  p=$(_prefix "$s"); b=$(c_bam "$s")
  if [[ ! -s "$b" ]]; then bad "$s: no BAM at $b"; continue; fi
  if [[ ! -s "$b.bai" && ! -s "$b.csi" && ! -s "${b%.bam}.bai" ]]; then
    bad "$s: $b is not indexed -- samtools index it first"; continue
  fi
  BAMS+=("$s=$b")
  note "$s" "$(numfmt --to=iec --suffix=B "$(stat -c%s "$b")" 2>/dev/null || stat -c%s "$b")  $(basename "$b")"
done
(( ${#BAMS[@]} )) || die "no usable BAM -- nothing else can be checked"

for f in "$C_GTF" "${C_GTF%.gtf}.sorted.gtf"; do :; done
[[ -s "$C_GTF" ]] && note "annotation" "$C_GTF" || bad "no annotation at $C_GTF"
PIGEON_GTF=${PIGEON_GTF:-${FLIGHTSEQ_DATA}/references/gencode.v44.annotation.sorted.gtf}
[[ -s "$PIGEON_GTF" ]] && note "pigeon ref" "$PIGEON_GTF$([[ -s "$PIGEON_GTF.pgi" ]] && echo '  (prepared)')" \
  || warn "no pigeon-sorted annotation at $PIGEON_GTF -- pigeon prepare will have to build it"

say "flightcollapse 0.5.1 output (not re-run, only read)"
for s in $SAMPLES; do
  p=$(_prefix "$s"); d=$(fc050_dir "$s")
  if [[ -s "$d/$p.gtf" ]]; then
    note "$s" "$(ntx "$d/$p.gtf") models   $d/$p.gtf"
  else
    bad "$s: no 0.5.1 GTF at $d/$p.gtf"
  fi
  # the collapse must have read the same BAM this tree hands the other callers,
  # or the comparison is between two different read sets wearing one label
  if [[ -s "$d/$p.config.json" ]]; then
    cbam=$("$PYBIN" -c "import json,sys;print(json.load(open(sys.argv[1])).get('bam',''))" "$d/$p.config.json" 2>/dev/null)
    if [[ "$cbam" != "$(c_bam "$s")" ]]; then
      bad "$s: 0.5.1 collapsed a DIFFERENT bam
        its config.json says : $cbam
        this tree will use   : $(c_bam "$s")"
    else
      note "" "config.bam matches the alignment the other callers get"
    fi
  fi
done

# ------------------------------------------------------- 2. which genome
say "genome: which FASTA do these BAMs actually speak?"
CANDS=${REF_CANDIDATES:-"
${FLIGHTSEQ_DATA}/flightcollapse_dev/wg_models/work/GRCh38.no_alt.namesonly.fa
${FLIGHTSEQ_DATA}/references/GRCh38.primary_assembly.genome.fa
${FLIGHTSEQ_DATA}/flightcollapse_dev/wg_models/work/genome.namesonly.fa
"}

# contigs that carry at least one mapped read, per sample, unioned
readbearing=$WORK/.probe.readbearing
: > "$readbearing"
for e in "${BAMS[@]}"; do
  samtools idxstats "${e#*=}" | awk -F'\t' '$1!="*" && $3>0 {print $1}'
done | sort -u > "$readbearing"
note "read-bearing" "$(wc -l < "$readbearing") contigs carry reads across $SAMPLES"

gtf_seqs=$WORK/.probe.gtfseq
awk -F'\t' '!/^#/ {print $1}' "$C_GTF" | sort -u > "$gtf_seqs" 2>/dev/null || : > "$gtf_seqs"
note "annotation" "$(wc -l < "$gtf_seqs") sequence names in the GTF"

best=""; best_missing=999999
for fa in $CANDS; do
  [[ -s "$fa" ]] || { note "-" "absent: $fa"; continue; }
  if [[ ! -s "$fa.fai" ]]; then
    echo "   indexing $(basename "$fa") (one-off)"
    samtools faidx "$fa" || { bad "cannot index $fa"; continue; }
  fi
  n_fa=$(wc -l < "$fa.fai")
  miss=$(comm -23 "$readbearing" <(cut -f1 "$fa.fai" | sort) | wc -l)
  gmiss=$(comm -23 "$gtf_seqs" <(cut -f1 "$fa.fai" | sort) | wc -l)
  printf '   %-14s %s\n' "candidate" "$fa"
  printf '   %-14s %s sequences | %s read-bearing contigs missing | %s GTF names missing\n' \
         "" "$n_fa" "$miss" "$gmiss"
  if (( miss )); then
    printf '   %-14s e.g. %s\n' "" \
      "$(comm -23 "$readbearing" <(cut -f1 "$fa.fai" | sort) | head -4 | tr '\n' ' ')"
  fi
  # A genome missing GTF names is worse than one missing scaffold reads: the
  # first breaks annotation-aware callers, the second only loses scaffold reads.
  score=$(( miss + 1000 * gmiss ))
  if (( score < best_missing )); then best_missing=$score; best=$fa; fi
done

if [[ -z "$best" ]]; then
  bad "no candidate genome exists. Set REF_CANDIDATES=..."
elif (( best_missing == 0 )); then
  printf '%s\n' "$best" > "$REF_OK"
  note "CHOSEN" "$best"
  note "" "every read-bearing contig and every GTF name has a sequence"
else
  printf '%s\n' "$best" > "$REF_OK"
  warn "best candidate still has gaps (score $best_missing): $best"
  warn "reads on unmatched contigs are unusable by every caller here, and"
  warn "Isosceles will CRASH on them ~90 minutes in. Either align against the"
  warn "matching reference, or restrict the BAMs first:"
  warn "    bash $SRC/14_prep_bams.sh --check"
fi

# ------------------------------------------------- 3. where cells come from
say "cells: CB tag in the BAM, or a join on read name?"
src="none"; detail=""
for e in "${BAMS[@]}"; do
  s=${e%%=*}; b=${e#*=}
  n_cb=$(samtools view "$b" 2>/dev/null | head -"$PROBE_READS" | grep -c 'CB:Z:' || true)
  rn=$(samtools view "$b" 2>/dev/null | head -1 | cut -f1)
  note "$s" "CB:Z: on $n_cb of the first $PROBE_READS reads"
  note "" "first read name: $rn"
  u=$(sample_field "$s" umi)
  if [[ -s "$u" ]]; then
    note "" "barcode/UMI table: $(numfmt --to=iec --suffix=B "$(stat -c%s "$u")" 2>/dev/null) $u"
    head -2 "$u" | sed 's/^/     | /'
    # does the table key on the same read names the BAM uses?
    if head -200000 "$u" | cut -f1 | grep -qxF "$rn"; then
      note "" "that read name IS a key in the table -- the join works"
      [[ "$src" == "none" ]] && { src="umi_tsv"; detail="$u"; }
    else
      warn "$s: the BAM's first read name is not in the first 200k rows of the"
      warn "     table. It may still join (the table is not sorted like the BAM);"
      warn "     20_cells.sh reports the real join rate before it counts anything."
      [[ "$src" == "none" ]] && { src="umi_tsv"; detail="$u"; }
    fi
  else
    bad "$s: no barcode/UMI table at $u"
  fi
  if (( n_cb > PROBE_READS / 2 )); then src="cb_tag"; detail="CB:Z:"; fi
done
printf '%s\t%s\n' "$src" "$detail" > "$WORK/.cells_source"
note "CHOSEN" "$src  ($detail)"
[[ "$src" == "none" ]] && bad "no way to attribute a read to a cell -- the cells axis cannot be built"

# ------------------------------------------------------------ 4. tooling
say "tool environments"
# EVERY PROBE RUNS IN A SUBSHELL.
#
# try_env() calls `conda activate`, which mutates the CALLING shell. The first
# version of this loop probed six environments in the current shell and then
# asked whether `isoseq` was on PATH -- by which point it was standing in
# bench-isosceles and reported a perfectly good isoseq install as missing.
# A checker that changes the thing it is checking is worse than no checker.
probe_env() { ( try_env "$1" >/dev/null 2>&1 ); }

# And TOOL_ENV is read by SOURCING the adapter, not by parsing it. The previous
# regex turned `TOOL_ENV=${PIGEON_ENV:-${ISOSEQ_ENV:-isoseq-analysis}}` into the
# literal string "ISOSEQ_ENV:-isoseq-analysis" and then reported that it did not
# resolve -- which was true, and meaningless.
adapter_env() { ( set +u; . "$SRC/tools.d/$1.sh" >/dev/null 2>&1; echo "${TOOL_ENV:-}" ); }

for t in $TOOLS; do
  a=$SRC/tools.d/$t.sh
  [[ -f "$a" ]] || { bad "no adapter at $a"; continue; }
  env=$(adapter_env "$t")
  if [[ -z "$env" ]]; then note "$t" "no environment needed"
  elif probe_env "$env"; then note "$t" "env '$env' resolves"
  else warn "$t: env '$env' did not resolve -- run_wg.sh will report it as SKIP"
  fi
done

# The harness's own binaries, checked in a subshell that activates PREP_ENV
# itself so the answer does not depend on which shell you happened to launch
# this from, or on what the loop above just activated. `which` is printed
# because "not on PATH" and "on PATH from somewhere unexpected" are different
# problems with the same symptom.
say "harness binaries in $PREP_ENV"
bin_report=$( (
  try_env "$PREP_ENV" >/dev/null 2>&1
  for b in isoseq pigeon samtools; do
    if p=$(command -v "$b" 2>/dev/null); then
      printf 'OK\t%s\t%s\t%s\n' "$b" "$p" "$("$b" --version 2>&1 | head -1)"
    else
      printf 'MISSING\t%s\t-\t-\n' "$b"
    fi
  done
) )
while IFS=$'\t' read -r st b p v; do
  if [[ "$st" == OK ]]; then note "$b" "$v"; note "" "$p"
  elif [[ "$b" == pigeon ]]; then warn "pigeon is not on PATH in $PREP_ENV -- 10_pigeon_all.sh needs it"
  else bad "$b is not on PATH in $PREP_ENV"
  fi
done <<< "$bin_report"

# ------------------------------------------------------------- 5. disk
say "disk"
avail=$(df -BG --output=avail "$BENCH" 2>/dev/null | tail -1 | tr -dc '0-9')
# isoseq collapse writes a GFF a bit larger than flightcollapse's (~0.7 GB) plus
# read_stat/group files several GB each, per sample; IsoQuant builds a 3 GB
# annotation db per sample; pigeon copies every caller's GFF.
note "available" "${avail:-?} GB at $BENCH"
(( ${avail:-0} >= 300 )) || warn "under 300 GB free. isoseq collapse alone writes
     several GB per sample and IsoQuant builds a 3 GB annotation database each."

echo
if (( rc )); then
  die "preflight FAILED -- fix the lines marked FAIL above. Nothing was started."
fi
say "preflight PASSED"
echo "   genome recorded in : $REF_OK"
echo "   cells source       : $WORK/.cells_source"
echo "   log                : $LOG"
cat <<EOF

Next, in order:

  bash 01_isoseq_collapse.sh          # ~15 min per sample
  bash 02_fc_link.sh                  # seconds
  B50_TOOLS="isoseq isoseq_pigeon" bash run_wg.sh start    # the fast pass
EOF
