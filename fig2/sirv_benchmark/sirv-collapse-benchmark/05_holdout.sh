#!/usr/bin/env bash
# Hold-out benchmark: hide SIRV transcripts from the annotation, run every
# reference-guided caller with the reduced annotation, and measure how many of
# the hidden transcripts each caller recovers from the reads.
#
#   nohup bash 05_holdout.sh > holdout.log 2>&1 &                       # all samples x all folds
#   HOLDOUT_SAMPLES="BD144_kin" HOLDOUT_FOLDS="f1" bash 05_holdout.sh   # a subset
#
# Needs stage 02 to have run for each sample (Pigeon reuses the sample's Iso-Seq collapse).
#
# Folds: reference/holdout_folds.tsv (lib/design_holdout_folds.py; 3 folds,
# 2 transcripts per SIRV1-7 gene where enough are well expressed, none hidden
# twice). Outputs: $WORK_ROOT/holdout/refs/<fold>/ (reduced annotations) and
# $WORK_ROOT/holdout/<sample>/<fold>/{runs,logs,evaluation}.
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.sh"
mkdir -p "$WORK_ROOT"
exec 9>"$WORK_ROOT/.run_all.lock"
flock -n 9 || { echo "another pipeline run holds $WORK_ROOT/.run_all.lock; not starting" >&2; exit 1; }

FOLDS_TSV="$HOLDOUT_FOLDS_TSV"
HO_SAMPLES=${HOLDOUT_SAMPLES:-$SAMPLES}
HO_FOLDS=${HOLDOUT_FOLDS:-$(awk -F'\t' 'NR>1{print $1}' "$FOLDS_TSV" | sort -u | tr '\n' ' ')}

for f in $HO_FOLDS; do
  "$PYBIN" "$HERE/lib/make_holdout_refs.py" --folds "$FOLDS_TSV" --fold "$f" \
    --out-dir "$WORK_ROOT/holdout/refs/$f" "$REF_FC" "$REF_GENERIC"
done

for S in $HO_SAMPLES; do
  for f in $HO_FOLDS; do
    echo "=== holdout $S $f $(date '+%F %T') ==="
    HOLDOUT=$f bash "$HERE/02_benchmark.sh" "$S" holdout || echo "[holdout] $S $f exited with $?" >&2
  done
done

echo "=== holdout finished $(date '+%F %T'); collect with: bash 04_collect_results.sh --holdout ==="
