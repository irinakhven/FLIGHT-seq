#!/usr/bin/env bash
# =============================================================================
# Cells per junction chain, from the BAM, identically for every caller.
#
#   bash 20_cells.sh                  # all samples, one at a time
#   bash 20_cells.sh kin              # one sample
#   CELLS_PAR=2 bash 20_cells.sh      # two at once, if you have the memory
#
# SAFE TO RUN ALONGSIDE THE CALLERS. It reads only the BAMs and the barcode
# tables, so it does not wait on any caller's output and nothing waits on it
# until the figures are built.
#
# WHAT IT COSTS
#
# Pass 1 streams the whole BAM through Python (~50M alignments) and holds one
# dict entry per distinct chain -- budget 3-4 GB of RAM and 30-60 minutes.
# Pass 2 streams the 16-19 GB barcode table. Do not run three of these
# concurrently with bambu; that is how the last round got a process OOM-killed
# two hours in.
#
# WHY THE READ COUNT HERE IS NOT THE ONE IN THE FIGURES
#
# chains.tsv.gz carries n_reads per chain, which is what the alignment says.
# The figures threshold on each CALLER's own n_reads, because that is the knob
# a user of that tool actually turns. The two disagree, and that disagreement
# is itself worth looking at -- it is the difference between what a caller
# claims supports a model and what the BAM shows.
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.wg.sh"
require_reference

WANT=${*:-$SAMPLES}
OUTDIR=$WORK/cells
PAR=${CELLS_PAR:-1}
mkdir -p "$OUTDIR"

use_env "$PREP_ENV"
need samtools
"$PYBIN" -c 'import numpy' 2>/dev/null || die "numpy is not importable by $PYBIN
  This stage is the one piece of the harness that needs it. Either install it
  ($PYBIN -m pip install numpy) or point PYBIN at an interpreter that has it."

[[ -s "$WORK/.cells_source" ]] || warn "no $WORK/.cells_source -- run 00_preflight.sh"
src=$(cut -f1 "$WORK/.cells_source" 2>/dev/null || echo umi_tsv)
if [[ "$src" == "cb_tag" ]]; then
  warn "the preflight found CB tags in the BAM, but this stage joins on read
     name against the barcode table. That is not wrong -- the table is the
     source flightcollapse itself used -- but if you would rather trust the
     tag, say so and I will add that path."
fi

one() {
  local s=$1 p out
  p=$(_prefix "$s"); out=$OUTDIR/$p
  local bam; bam=$(c_bam "$s")
  local umi; umi=$(sample_field "$s" umi)
  [[ -s "$bam" ]] || { warn "$s: no BAM at $bam"; return 1; }
  [[ -s "$umi" ]] || { warn "$s: no barcode table at $umi"; return 1; }

  say "$s: chains from $(basename "$bam")"
  if [[ -s "$out.reads.npz" && "$out.reads.npz" -nt "$bam" ]]; then
    echo "   [have] $out.reads.npz"
  else
    "$PYBIN" "$HERE/lib/cells.py" chains --bam "$bam" --out "$out" \
        --contigs "$PRIMARY_CONTIGS" --threads 4 || return 1
  fi

  say "$s: joining $(basename "$umi")"
  if [[ -s "$out.chaincells.npz" && "$out.chaincells.npz" -nt "$out.reads.npz" ]]; then
    echo "   [have] $out.chaincells.npz"
  else
    "$PYBIN" "$HERE/lib/cells.py" cells --out "$out" --umi "$umi" || return 1
  fi

  say "$s: report"
  "$PYBIN" "$HERE/lib/cells.py" report --out "$out" | tee "$out.report.txt"
}

rc=0
if (( PAR > 1 )); then
  pids=()
  for s in $WANT; do
    one "$s" > "$OUTDIR/$(_prefix "$s").log" 2>&1 &
    pids+=($!)
    while (( $(jobs -rp | wc -l) >= PAR )); do sleep 5; done
  done
  for pid in "${pids[@]}"; do wait "$pid" || rc=1; done
  for s in $WANT; do echo; say "$s"; cat "$OUTDIR/$(_prefix "$s").log"; done
else
  for s in $WANT; do one "$s" || rc=1; done
fi

echo
say "outputs under $OUTDIR"
printf '   %-28s %s\n' "<prefix>.chains.tsv.gz"    "chain_id, contig, strand, kind, key, n_reads"
printf '   %-28s %s\n' "<prefix>.chaincount.tsv.gz" "chain_id, n_cells   <- what the figures read"
printf '   %-28s %s\n' "<prefix>.chaincells.npz"    "the distinct (chain, cell) pairs themselves"
printf '   %-28s %s\n' "<prefix>.report.txt"        "join rate -- read this before trusting any of it"
(( rc )) && die "at least one sample failed"
exit 0
