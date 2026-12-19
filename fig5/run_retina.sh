#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../setup.sh"
fi
# Organoid novel splice junctions vs adult human retina (all19 atlas).
#
#   bash run_retina.sh                 # names + retina comparison (+ page data if PAGE core.json exists)
#   bash run_retina.sh retina          # one step: names | retina | page
#   PY=/path/to/python bash run_retina.sh            # needs pandas, numpy, scipy
#   RV_DIR=/path/to/all19_retina_validation bash run_retina.sh
#
# Inputs (not copied here): ../novel_isoforms_all19 (steps 0-2 of the novel-isoform atlas) and the retina
# validation folder (RV_DIR). Outputs: results/ (tables), page/retina.json.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
export ROOT="${ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063}"
export ANALYSIS_DIR="${ANALYSIS_DIR:-$ROOT/organoid_vs_retina_all19}"
export OUT_DIR="${OUT_DIR:-$ROOT/novel_isoforms_all19}"
export RES_DIR="${RES_DIR:-$ANALYSIS_DIR/results}"
export PAGE_OUT="${PAGE_OUT:-$ANALYSIS_DIR/page}"
export RV_DIR=${RV_DIR:-${FLIGHTSEQ_DATA}/all19_retina_validation}
PY=${PY:-python}
STEP=${1:-all}
mkdir -p "$ANALYSIS_DIR/logs"
run() { echo "== $(date +%H:%M) $1"; "$PY" -u "$HERE/scripts/$2" 2>&1 | tee "$ANALYSIS_DIR/logs/$1.log"; }

[[ $STEP == all || $STEP == names ]]  && run names nova_names.py
[[ $STEP == all || $STEP == retina ]] && run retina nova04_retina.py
if [[ $STEP == all || $STEP == page ]]; then
  if [[ -s "$PAGE_OUT/core.json" ]]; then run page build_retina_data.py
  else echo "== page: no $PAGE_OUT/core.json (atlas page data) - skipped"; fi
fi
echo "== done. Summary: $RES_DIR/SUMMARY_retina.md"
