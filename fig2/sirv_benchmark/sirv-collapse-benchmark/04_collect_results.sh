#!/usr/bin/env bash
# Collect local benchmark outputs from $WORK_ROOT under results/ (git-ignored).
# These include evaluation JSONs, read-fidelity tables, normalized model GTFs
# (gzipped) and the run manifests. No reads, no BAMs. The page builders in pages/
# read only from results/.
#
#   bash 04_collect_results.sh                    # every sample in $SAMPLES
#   bash 04_collect_results.sh BD144_HM           # one sample
#   bash 04_collect_results.sh --holdout          # leg 2 (05_holdout.sh) results
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.sh"
OUT=${RESULTS_DIR:-$REPO/results}
shopt -s nullglob

# copy SRC_ROOT/REL to DST_ROOT/REL, gzipping GTFs
put() {
  local src=$1/$3 dst=$2/$3
  mkdir -p "$(dirname "$dst")"
  if [[ "$src" == *.gtf ]]; then gzip -9nc "$src" > "$dst.gz"; else cp -f "$src" "$dst"; fi
}

SAMPLE_PATTERNS=(
  "runs/*/*/models.gtf" "runs/*/flightcollapse_0*/*/models.gtf" "runs/*/*/exit_status.txt"
  "runs/*/flair_transcriptome/method.tsv" "runs/*/flair_transcriptome/lr_junctions.summary.txt"
  "runs/*/isoquant_v2/polya_args.txt"
  "posthoc_3p/*/*/models.gtf" "posthoc_3p/*/*/stats.tsv"
  "evaluation/*.summary.json"
  "evaluation/read_fidelity/*.summary.tsv" "evaluation/read_fidelity/*.target_summary.tsv"
  "evaluation/read_fidelity/sirv_length_artifacts_*.tsv"
  "input/extraction_summary.tsv" "input/*.trim3p.qc.tsv"
  "methods_manifest.tsv" "caller_failures.tsv" "null_gtf_exit_status.tsv" "missing_outputs.tsv"
)

collect_sample() {
  local S=$1 D n=0 p f
  D=$(sample_dir "$S")
  [[ -d "$D" ]] || { warn "[$S] no output folder $D"; return 0; }
  rm -rf "${OUT:?}/$S"
  pushd "$D" >/dev/null
  for p in "${SAMPLE_PATTERNS[@]}"; do for f in $p; do [[ -s "$f" ]] && { put "$D" "$OUT/$S" "$f"; n=$((n+1)); }; done; done
  popd >/dev/null
  say "[$S] $n files -> $OUT/$S ($(du -sh "$OUT/$S" | cut -f1))"
}

collect_holdout() {
  local H="$WORK_ROOT/holdout" n=0 f
  [[ -d "$H" ]] || die "no hold-out outputs in $H (run 05_holdout.sh first)"
  rm -rf "${OUT:?}/holdout"
  pushd "$H" >/dev/null
  for f in refs/*/hidden_transcripts.txt */*/evaluation/holdout.summary.json \
           */*/runs/reference_supplied/*/models.gtf */*/runs/reference_supplied/flightcollapse_0*/*/models.gtf; do
    [[ -s "$f" ]] && { put "$H" "$OUT/holdout" "$f"; n=$((n+1)); }
  done
  popd >/dev/null
  cp -f "$HOLDOUT_FOLDS_TSV" "$OUT/holdout/holdout_folds.tsv"
  say "[holdout] $n files -> $OUT/holdout ($(du -sh "$OUT/holdout" | cut -f1))"
}

if [[ "${1:-}" == --holdout ]]; then collect_holdout; exit; fi
[[ $# -gt 0 ]] || set -- $SAMPLES
for S in "$@"; do collect_sample "$S"; done
