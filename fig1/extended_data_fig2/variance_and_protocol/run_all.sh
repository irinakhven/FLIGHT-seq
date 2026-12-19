#!/usr/bin/env bash
# Run the whole MOFAcell + LIANA analysis, both versions (nonint, harmony).
#
#   bash run_all.sh                     # every step
#   STEPS="s04 s05" bash run_all.sh     # only some steps (they are resumable)
#   MOFALIANA_CONFIG=config_ds3000.py bash run_all.sh   # depth-matched run
#
# Logs go to logs/<step>_<timestamp>.log. Every step reads config.py.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python}
STEPS=${STEPS:-"s01 s02 s03 s04 s05 s06"}
mkdir -p logs
declare -A MOD=( [s01]=s01_cache [s02]=s02_embed [s03]=s03_pseudobulk
                 [s04]=s04_mofacell [s05]=s05_liana [s06]=s06_report )
for s in $STEPS; do
  log="logs/${s}_$(date +%Y%m%d_%H%M%S).log"
  echo "== ${s} (${MOD[$s]})  -> ${log}"
  $PY -m "mofaliana.${MOD[$s]}" 2>&1 | tee "$log"
done
echo "done. Start with results/REPORT.md"
