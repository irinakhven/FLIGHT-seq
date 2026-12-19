#!/usr/bin/env bash
# Novel (NIC/NNC) splice chains in the all19 hybrid splice-chain atlas.
#
#   bash run_novel_all19.sh              # all available steps (finished steps are skipped)
#   bash run_novel_all19.sh counts       # one step: structures | counts | novel | names | export | retina
#   FORCE=1 bash run_novel_all19.sh counts
#   PY=/path/to/python bash run_novel_all19.sh     # needs pandas, numpy, scipy
#
# Outputs go to this folder. Steps 0-1 produce compact files (~100-300 MB) that the analysis step reads.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
export OUT_DIR="$HERE"
PY=${PY:-python}
FORCE=${FORCE:-0}
STEP=${1:-all}
mkdir -p "$HERE/logs"
todo() { [[ $FORCE == 1 || ! -s "$1" ]]; }
run() { echo "== $(date +%H:%M) $1"; $PY -u "$HERE/$2" 2>&1 | tee "$HERE/logs/$1.log"; }

if [[ $STEP == all || $STEP == structures ]]; then
  todo "$HERE/chain_structures.tsv.gz" && run structures nova00_structures.py
fi
if [[ $STEP == all || $STEP == counts ]]; then
  todo "$HERE/pb_lib_celltype.npz" && run counts nova01_counts.py
fi
if [[ $STEP == all || $STEP == novel ]]; then
  todo "$HERE/novel_chains.tsv" && run novel nova02_novel.py
fi
if [[ $STEP == all || $STEP == names ]]; then
  todo "$HERE/chain_names.tsv" && run names nova_names.py          # GENE_NIC1-style chain names
fi
if [[ $STEP == all || $STEP == export ]]; then
  todo "$HERE/page/feat_index.json" && run export nova03_export.py   # needs anndata (reads the atlas UMAP)
fi
if [[ $STEP == all || $STEP == retina ]]; then
  todo "$HERE/retina/retina_summary.json" && run retina nova04_retina.py   # needs RV_DIR (retina validation folder) + resources/
fi
echo "== done. Summary: $HERE/SUMMARY.md"
