#!/usr/bin/env bash
# One entry point for legs 1 and 3 (stages 01 + 02 for every sample).
#
#   nohup bash run_all.sh > run_all.log 2>&1 &
#   SAMPLES="BD144_HM" bash run_all.sh          # one sample
#   READ_SET=all bash run_all.sh                # unfiltered SIRV read set (written to <S>/all/)
#   bash run_all.sh BD144_ND evaluate           # one phase of 02 for one sample
#
# Leg 2 (hold-out) is 05_holdout.sh, after this has finished.
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/config.sh"

# one pipeline at a time: two concurrent runs write the same output folders and logs
mkdir -p "$WORK_ROOT"
exec 9>"$WORK_ROOT/.run_all.lock"
flock -n 9 || die "a pipeline run is already active (lock $WORK_ROOT/.run_all.lock); not starting a second copy"

if [[ $# -ge 1 ]]; then
  bash "$HERE/02_benchmark.sh" "$1" "${2:-all}"
  exit
fi

for S in $SAMPLES; do
  echo "=== $S  READ_SET=$READ_SET  threads=$THREADS  $(date '+%F %T') ==="
  bash "$HERE/01_extract_sirv.sh" "$S"
  bash "$HERE/02_benchmark.sh" "$S" all
  touch "$(sample_dir "$S")/DONE"
done
echo "=== all samples finished $(date '+%F %T') ==="
