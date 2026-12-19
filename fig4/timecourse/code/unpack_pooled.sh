#!/usr/bin/env bash
# Join and extract the pooled bundle; link the Harmony exports' count matrices to the uncorrected ones.
#   cd data/BD_SR_analysis/LR_isoform_timecourse_pooled && bash unpack_pooled.sh
set -euo pipefail
cd "$(dirname "$0")"
want=$(cat transfer/pooled_bundle.md5)
cat transfer/pooled_bundle.tar.part* > transfer/pooled_bundle.tar
got=$(md5sum transfer/pooled_bundle.tar | cut -d' ' -f1)
[[ "$got" == "$want" ]] || { echo "md5 MISMATCH ($got vs $want)"; exit 1; }
tar -xf transfer/pooled_bundle.tar && rm transfer/pooled_bundle.tar
for g in std11 std13 std19; do
  for u in "$g"/r_export_lr_harmony/*/; do
    u=$(basename "$u")
    for f in counts.mtx.gz matrix.mtx.gz; do
      [[ -e "$g/r_export_lr_harmony/$u/$f" ]] || ln -s "../../r_export_lr/$u/$f" "$g/r_export_lr_harmony/$u/$f"
    done
  done
done
echo "ok: md5 $got; results/, r_export_lr*/, trajectories*/ for std11 std13 std19, annotation/, comparison/"
