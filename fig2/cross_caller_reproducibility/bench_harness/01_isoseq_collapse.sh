#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# =============================================================================
# Run `isoseq collapse` on the new dedup BAMs.
#
#   bash 01_isoseq_collapse.sh
#   bash 01_isoseq_collapse.sh kin          # one sample
#   SMOKE_ONLY=1 bash 01_isoseq_collapse.sh # just prove it will work
#
# WHY THIS STAGE EXISTS
#
# Both isoseq arms in chr1_bench/tools.d read a collapse GFF that already
# exists; in the old tree that file was built months ago from the pbmm2
# alignment. Reusing it here would put the OLD alignment's isoseq models next
# to every other caller's NEW ones and call the difference a method effect.
#
# WHY THERE IS A SMOKE TEST, AND WHAT IT ACTUALLY CAUGHT
#
# The suspicion was pbbam: these alignments came from minimap2 and flightcollapse's
# dedup re-materialisation rather than pbmm2, so whether pbbam would accept them
# was unknown. That guess was wrong, and the test found the real problem instead.
#
# `isoseq collapse` admits a read on aligned_qlen/qlen, default 0.99. On these
# untrimmed alignments the 3' soft clip holds the barcode, the UMI and the
# poly(A) -- median 101 bp against a 6 bp 5' clip -- so coverage sits at ~0.92
# and the gate admitted 34 of 120,000 reads. collapse then exits 0 and writes a
# GFF containing two header lines. It is the same gate the dedup step hits, for
# the same reason, and it fails silently in both places.
#
# So the test is not "does it crash" but "did it produce models". The first
# version checked only the exit code and printed PASS 0 models three times.
# lib/aln_coverage.py is run automatically on failure so the next person reads
# the coverage distribution rather than another guess.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"
require_reference

WANT=${*:-$SAMPLES}
# How the smoke-test subsample is built.
#   regions  first PER_CONTIG reads of each probe contig, via the index. Fast.
#   scatter  a uniform sample of the whole file. Correct but reads all 15 GB.
SMOKE_MODE=${SMOKE_MODE:-regions}
SMOKE_CONTIGS=${SMOKE_CONTIGS:-"chr1 chr7 chr14 chr19 chrX chrM"}
PER_CONTIG=${PER_CONTIG:-20000}
FRACTION=${FRACTION:-0.002}
THREADS=${ISOSEQ_COLLAPSE_THREADS:-8}
SMOKE=$WORK/isoseq_smoke

# ---------------------------------------------------------------------------
# HOW THE ADAPTER PROBLEM IS HANDLED. Both knobs default to "isoseq as shipped",
# so the arm is only ever non-default because someone said so on the command
# line and it is recorded in work/isoseq.provenance.txt.
#
#   ISOSEQ_INPUT=untrimmed|trim3p
#       trim3p builds <prefix>.softclip_trimmed.bam with lib/trim_softclips_fast.py:
#       the 3' soft clip (barcode + UMI + polyA) is removed and the 5' clip is
#       kept. Reference start and the aligned blocks are untouched, so this is
#       the SAME alignment with a shorter query -- not a different input.
#   ISOSEQ_MIN_COV=<float>
#       passed as --min-aln-coverage. Empty means isoseq's own default (0.99).
# ---------------------------------------------------------------------------
ISOSEQ_INPUT=${ISOSEQ_INPUT:-untrimmed}
ISOSEQ_MIN_COV=${ISOSEQ_MIN_COV:-}
COLLAPSE_OPTS=()
[[ -n "$ISOSEQ_MIN_COV" ]] && COLLAPSE_OPTS+=(--min-aln-coverage "$ISOSEQ_MIN_COV")
TRIMDIR=$WORK/trimmed

# The BAM this stage actually feeds to collapse, per sample.
collapse_bam() {
  if [[ "$ISOSEQ_INPUT" == "trim3p" ]]; then
    echo "$TRIMDIR/$(_prefix "$1").softclip_trimmed.bam"
  else
    c_bam "$1"
  fi
}

# Build the trimmed copy on demand. ~1-2 h and ~15 GB per sample, so it is
# never built unless ISOSEQ_INPUT asks for it.
ensure_trimmed() {
  local s=$1 p src dst
  [[ "$ISOSEQ_INPUT" == "trim3p" ]] || return 0
  p=$(_prefix "$s"); src=$(c_bam "$s"); dst=$TRIMDIR/$p.softclip_trimmed.bam
  [[ -s "$dst" && "$dst" -nt "$src" ]] && { echo "   [have] $dst"; return 0; }
  # trim_softclips_fast.py refuses to overwrite, by design. A stale or half-written
  # output would therefore stop the run with "refusing to overwrite" rather
  # than rebuilding, so clear it here where the staleness is what we just
  # decided.
  if [[ -e "$dst" ]]; then
    warn "$p: $dst is older than its source -- rebuilding"
    rm -f "$dst" "$dst.bai" "$dst.partial"
  fi
  mkdir -p "$TRIMDIR"
  local py=$PYBIN
  "$py" -c 'import pysam' 2>/dev/null || py=${TRIM_PYBIN:-python}
  "$py" -c 'import pysam' 2>/dev/null || die "trimming needs pysam.
  Neither $PYBIN nor $py can import it. Set TRIM_PYBIN to an interpreter that can."
  say "$s: building the 3'-trimmed copy (this is the slow part, ~1-2 h)"
  "$py" "$HERE/lib/trim_softclips_fast.py" --in "$src" --out "$dst" \
      --threads "$THREADS" --no-trim-5p --index \
      --qc "$TRIMDIR/$p.trim.qc.tsv" || die "$s: trimming failed"
}

use_env "${ISOSEQ_ENV:-$PREP_ENV}"
need samtools
command -v isoseq >/dev/null 2>&1 || die "isoseq is not on PATH in this environment"

say "isoseq collapse   $(isoseq --version 2>&1 | head -1)"
echo "   threads: $THREADS   samples: $WANT"

# ------------------------------------------------------------- smoke test
# Keyed to the BAM, so editing or replacing an alignment invalidates the pass.
smoke_one() {
  local s=$1 b p key marker
  # THE SMOKE TEST TRIMS THE SUBSAMPLE, NOT THE WHOLE BAM.
  #
  # Calling ensure_trimmed here would build the full 15 GB trimmed copy before
  # testing anything -- turning a two-minute check into a two-hour one, which
  # is the opposite of what this stage is for. The subsample is cut from the
  # untrimmed BAM and trimmed afterwards: a few thousand records, seconds, and
  # it exercises exactly the same code path on exactly the same kind of record.
  b=$(c_bam "$s"); p=$(_prefix "$s")
  [[ -s "$b" ]] || { warn "$s: no BAM at $b"; return 1; }
  marker=$SMOKE/.ok.$p
  # The key covers the POLICY as well as the file. Without it a pass obtained
  # with ISOSEQ_MIN_COV=0.5 would vouch for a later run at the default, which
  # is precisely the gap that let a stale Isosceles marker clear a run it had
  # never tested.
  key="$(stat -c '%s %Y' "$b") in=$ISOSEQ_INPUT cov=${ISOSEQ_MIN_COV:-default}"
  if [[ -s "$marker" ]] && [[ "$(cat "$marker")" == "$key" ]]; then
    echo "   [have] smoke test already passed for $p"
    return 0
  fi
  mkdir -p "$SMOKE"
  local small=$SMOKE/$p.sub.bam
  if [[ ! -s "$small" || "$b" -nt "$small" ]]; then
    case "$SMOKE_MODE" in
      regions)
        # WHAT THIS TEST IS FOR, AND THEREFORE HOW IT MAY CUT CORNERS.
        #
        # The question is whether pbbam accepts these alignments at all --
        # whether the header and the per-read tags look like something isoseq
        # will read. That is a property of the header and of any read, so it
        # does not need a uniform sample of the file.
        #
        # `samtools view -s` would give one, but it decompresses all 15 GB to
        # do it, which is minutes of pure I/O per sample. Taking the first N
        # alignments of a few contigs goes through the INDEX -- seeks, not a
        # scan -- and still spans the genome rather than sitting entirely in
        # chr1 the way a plain `head` of a coordinate-sorted BAM would.
        #
        # What it does NOT test: anything that depends on seeing most of the
        # reads, and any contig not in the list. Use SMOKE_MODE=scatter for the
        # uniform sample if a failure ever looks contig-specific.
        echo "   sampling the first $PER_CONTIG reads of each probe contig (index seeks)"
        local present=() c
        for c in $SMOKE_CONTIGS; do
          samtools idxstats "$b" 2>/dev/null | awk -F'\t' -v c="$c" '$1==c && $3>0{print $1}'
        done > "$SMOKE/$p.contigs"
        mapfile -t present < "$SMOKE/$p.contigs"
        (( ${#present[@]} )) || die "$p: none of the probe contigs ($SMOKE_CONTIGS) carry reads"
        {
          samtools view -H "$b"
          for c in "${present[@]}"; do
            # head closes the pipe, so samtools takes SIGPIPE and the pipeline
            # reports failure under pipefail. That is expected here, not an error.
            samtools view "$b" "$c" 2>/dev/null | head -n "$PER_CONTIG" || true
          done
        } | samtools sort -@ 4 -o "$small.tmp" - 2>/dev/null || die "could not build the subsample for $p"
        echo "   probe contigs: ${present[*]}"
        ;;
      scatter)
        echo "   subsampling $FRACTION of $p across the whole file (full scan, slow)"
        samtools view -@ 4 -b -s "42$FRACTION" "$b" > "$small.tmp" || die "samtools view failed on $b"
        ;;
      *) die "SMOKE_MODE must be 'regions' or 'scatter', got '$SMOKE_MODE'" ;;
    esac
    mv "$small.tmp" "$small"
    samtools index "$small"
  fi

  # Apply the same input policy the real run will use, to the subsample.
  if [[ "$ISOSEQ_INPUT" == "trim3p" ]]; then
    local trimmed=$SMOKE/$p.sub.trim3p.bam
    if [[ ! -s "$trimmed" || "$small" -nt "$trimmed" ]]; then
      rm -f "$trimmed" "$trimmed.bai" "$trimmed.partial"
      local tpy=$PYBIN
      "$tpy" -c 'import pysam' 2>/dev/null || tpy=${TRIM_PYBIN:-python}
      "$tpy" -c 'import pysam' 2>/dev/null || die "the 3' trim needs pysam.
  Neither $PYBIN nor $tpy can import it. Set TRIM_PYBIN to an interpreter that can,
  e.g. TRIM_PYBIN=python"
      echo "   trimming the subsample's 3' clips"
      "$tpy" "$HERE/lib/trim_softclips_fast.py" --in "$small" --out "$trimmed" \
          --threads 2 --no-trim-5p --index >/dev/null 2>&1 \
        || die "$p: trimming the subsample failed"
    fi
    small=$trimmed
    "$PYBIN" "$HERE/lib/aln_coverage.py" --bam "$small" --thresholds "0.99" \
      2>/dev/null | sed -n '3,4p' | sed 's/^/   /'
  fi

  echo "   $(samtools view -c "$small") reads -> isoseq collapse ${COLLAPSE_OPTS[*]}"
  rm -f "$SMOKE/$p.gff"*
  local rc=0
  isoseq collapse -j 4 "${COLLAPSE_OPTS[@]}" "$small" "$SMOKE/$p.gff" \
      > "$SMOKE/$p.log" 2>&1 || rc=$?
  local n; n=$(ntx "$SMOKE/$p.gff")

  # AN EMPTY OUTPUT IS NOT A PASS.
  #
  # The first version of this gate checked only the exit code, and isoseq
  # collapse exits 0 while writing a GFF containing nothing but two header
  # lines -- so the smoke test reported "PASS 0 models" three times and would
  # have sent three full-length runs after it. A test whose success condition
  # does not include "produced the thing we came for" is not a test.
  if (( rc == 0 )) && (( n > 0 )); then
    printf '%s' "$key" > "$marker"
    echo "   PASS  $n models from the subsample"
    return 0
  fi

  {
    if (( rc != 0 )); then
      echo "isoseq collapse FAILED on $p (exit $rc). Last lines of its log:"
    else
      echo "isoseq collapse ran cleanly on $p and produced ZERO models."
    fi
    tail -20 "$SMOKE/$p.log" | sed 's/^/    /'
    echo
    echo "Alignment coverage in this subsample -- isoseq admits a read on"
    echo "aligned_qlen/qlen and defaults that to 0.99:"
    echo
    "$PYBIN" "$HERE/lib/aln_coverage.py" --bam "$small" 2>&1 | sed 's/^/    /'
    echo
    echo "If the 0.99 column is near zero, the gate is measuring the 3' adapter."
    echo "Two ways out, and they are not equivalent:"
    echo "    ISOSEQ_MIN_COV=0.5  bash 01_isoseq_collapse.sh"
    echo "        no new files, one documented non-default flag, and the"
    echo "        coverage filter no longer does anything useful"
    echo "    ISOSEQ_INPUT=trim3p bash 01_isoseq_collapse.sh"
    echo "        builds a 3'-trimmed copy of each BAM (same alignments, the"
    echo "        barcode/UMI/polyA clip removed) so the filter keeps working"
  } >&2
  return 1
}

say "smoke test"
fail=0
for s in $WANT; do smoke_one "$s" || fail=1; done
(( fail )) && die "isoseq collapse cannot read at least one alignment -- nothing started"
[[ "${SMOKE_ONLY:-0}" == "1" ]] && { say "smoke only -- stopping here"; exit 0; }

# ------------------------------------------------------------- the real run
for s in $WANT; do
  p=$(_prefix "$s")
  out=$WORK/$p.isoseq.gff
  cnt=$WORK/$p.isoseq.flnc_count.txt
  if [[ -s "$out" && -s "$cnt" ]]; then
    say "$s: [have] $(ntx "$out") models"
    continue
  fi
  ensure_trimmed "$s" || die "$s: could not prepare the input"
  say "$s: collapsing $(basename "$(collapse_bam "$s")") ${COLLAPSE_OPTS[*]}"
  t0=$SECONDS
  if ! isoseq collapse -j "$THREADS" "${COLLAPSE_OPTS[@]}" \
        "$(collapse_bam "$s")" "$out.partial.gff" \
        > "$WORK/$p.isoseq.log" 2>&1; then
    tail -20 "$WORK/$p.isoseq.log" | sed 's/^/    /' >&2
    die "$s: isoseq collapse failed -- see $WORK/$p.isoseq.log"
  fi
  # collapse writes its siblings next to the output name it was given, so move
  # the whole family rather than just the GFF
  for ext in gff abundance.txt group.txt read_stat.txt flnc_count.txt; do
    [[ -s "$out.partial.$ext" ]] && mv -f "$out.partial.$ext" "$WORK/$p.isoseq.$ext"
  done
  [[ -s "$out.partial.gff" ]] && mv -f "$out.partial.gff" "$out"
  [[ -s "$out" ]] || die "$s: collapse produced no GFF at $out"
  [[ -s "$cnt" ]] || warn "$s: no flnc_count.txt -- both isoseq arms will report n_reads -1"
  say "$s: $(ntx "$out") models in $(( (SECONDS-t0)/60 ))m"
done

# RECORD WHAT THIS ARM ACTUALLY IS. If the isoseq arm was run at anything other
# than isoseq's own defaults, that belongs in the report, and a file on disk
# next to the output is the only version of that fact which cannot be forgotten
# between now and the writing up.
{
  echo "isoseq arm provenance   $(date -Is)"
  echo "  isoseq version   : $(isoseq --version 2>&1 | head -1)"
  echo "  input            : $ISOSEQ_INPUT"
  for s in $WANT; do echo "      $s -> $(collapse_bam "$s")"; done
  echo "  --min-aln-coverage: ${ISOSEQ_MIN_COV:-(isoseq default, 0.99)}"
  echo "  other options    : ${COLLAPSE_OPTS[*]:-none}"
  if [[ "$ISOSEQ_INPUT" != "untrimmed" || -n "$ISOSEQ_MIN_COV" ]]; then
    echo
    echo "  NOT isoseq's shipped defaults. The reason: on these untrimmed"
    echo "  alignments the 3' soft clip holds the barcode, UMI and poly(A)"
    echo "  (median 101 bp), so aligned_qlen/qlen sits at ~0.92 and the default"
    echo "  0.99 gate admitted 0.03% of reads and produced zero models. This"
    echo "  must be stated wherever the isoseq arm is reported."
  fi
} > "$WORK/isoseq.provenance.txt"
cat "$WORK/isoseq.provenance.txt"

say "done"
printf '   %-22s %s\n' "collapse GFF" "$WORK/<prefix>.isoseq.gff"
printf '   %-22s %s\n' "support" "$WORK/<prefix>.isoseq.flnc_count.txt"
printf '   %-22s %s\n' "provenance" "$WORK/isoseq.provenance.txt"
echo
echo "Next:  bash 02_fc_link.sh   then   B50_TOOLS=\"isoseq isoseq_pigeon\" bash run_wg.sh start"
