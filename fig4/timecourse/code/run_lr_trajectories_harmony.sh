#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# ---------------------------------------------------------------------------
# run_lr_trajectories_harmony.sh
#
# Slingshot + Monocle3 on the HARMONY-corrected long-read lineage exports
# (r_export_lr_harmony/, written by lr_trajectories_harmony.py).
#
#   0  link     the count matrices are identical to r_export_lr/ (same cells, same
#               genes; only the embedding differs), so they are linked from there
#               instead of copied. cells.txt is compared first.
#   1  scanpy   run_r_trajectories_113.sh, both tools on the exported Harmony PCA /
#               UMAP / leiden  -> <unit>/results/          (Slingshot is read from here)
#   2  harmony  trajectories.R --from-scratch --harmony: R rebuilds HVGs / PCA itself
#               and runs Harmony on 'batch' before UMAP / k-means / fitting
#               -> <unit>/results_fromscratch_harmony/     (Monocle3 is read from here)
#               Needs the R package harmony in the rtraj environment; if it is
#               missing this stage stops with the install command, and the page
#               falls back to Monocle3 from results/.
#   3  verify
#
# Usage, from the scanpy environment (as run_lr_trajectories.sh):
#   conda activate scanpy
#   HERE=data/BD_SR_analysis/LR_isoform_timecourse_pooled/std13 bash data/BD_SR_analysis/LR_isoform_timecourse_pooled/run_lr_trajectories_harmony.sh
#   STAGES="harmony verify" bash .../run_lr_trajectories_harmony.sh      # resume
# ---------------------------------------------------------------------------
set -uo pipefail

HERE="${HERE:-${FLIGHTSEQ_DATA}/BD_SR_analysis/LR_isoform_timecourse_pooled/std13}"   # one grouping
SRC_DIR="${SRC_DIR:-$HERE/r_export_lr}"
EXPORT_DIR="${EXPORT_DIR:-$HERE/r_export_lr_harmony}"
SR_ROOT="${SR_ROOT:-${FLIGHTSEQ_DATA}/BD_SR_analysis}"
CODE_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
DRIVER="${DRIVER:-$CODE_DIR/run_r_trajectories_113.sh}"
TRAJ="${TRAJ:-$CODE_DIR/trajectories.R}"
R_ENV="${R_ENV:-rtraj}"
RSCRIPT="${RSCRIPT:-}"
STAGES="${STAGES:-link scanpy harmony verify}"
UNITS=(Photoreceptor_lineage Progenitor_glia Interneurons)
LINKED=(matrix.mtx.gz counts.mtx.gz genes.txt counts_genes.txt)     # what trajectories.R reads
has_stage() { [[ " $STAGES " == *" $1 "* ]]; }
hr() { echo "----------------------------------------------------------------"; }

# ------------------------------------------------------------------ 0. link
if has_stage link; then
  hr; echo "== link the unchanged matrices from $SRC_DIR"
  for u in "${UNITS[@]}"; do
    [[ -d "$EXPORT_DIR/$u" ]] || { echo "  MISSING $EXPORT_DIR/$u (copy the harmony export first)"; exit 1; }
    if ! cmp -s "$SRC_DIR/$u/cells.txt" "$EXPORT_DIR/$u/cells.txt"; then
      echo "  $u: cells.txt differs from $SRC_DIR/$u - the matrices cannot be shared"; exit 1
    fi
    for f in "${LINKED[@]}"; do
      [[ -f "$EXPORT_DIR/$u/$f" && ! -L "$EXPORT_DIR/$u/$f" ]] && continue   # written by the python export here
      [[ -f "$SRC_DIR/$u/$f" ]] || { echo "  MISSING $SRC_DIR/$u/$f (run run_lr_trajectories.sh first)"; exit 1; }
      ln -sfn "$SRC_DIR/$u/$f" "$EXPORT_DIR/$u/$f"
    done
    echo "  ok  $u (${#LINKED[@]} files linked, cells identical)"
  done
fi

# ------------------------------------------------ 1. both tools on the export
if has_stage scanpy; then
  hr; echo "== R on the exported Harmony embedding via $DRIVER"
  ( cd "$SR_ROOT" && STAGES="scanpy" EXPORT_DIR="$EXPORT_DIR" ROOT="$SR_ROOT" bash "$DRIVER" ) || exit 1
fi

# --------------------------------------- 2. from scratch in R, with Harmony
if has_stage harmony; then
  hr; echo "== R from scratch with Harmony"
  TEST='for (p in c("slingshot","monocle3","harmony")) {
    ok <- tryCatch({suppressMessages(library(p, character.only=TRUE)); "ok"},
                   error=function(e) paste("FAIL:", conditionMessage(e)))
    cat(p, ok, "\n")}'
  cands=()
  [[ -n "$RSCRIPT" ]] && cands+=("$RSCRIPT")
  for base in "${CONDA_PREFIX:-}/envs" "$(dirname "${CONDA_PREFIX:-/nonexistent}")" \
              "$HOME/miniconda3/envs" "$HOME/micromamba/envs" "$HOME/.conda/envs" \
              "$HOME/mambaforge/envs" "$HOME/anaconda3/envs"; do
    [[ -x "$base/$R_ENV/bin/Rscript" ]] && cands+=("$base/$R_ENV/bin/Rscript")
  done
  while IFS= read -r p; do [[ -x "$p" ]] && cands+=("$p"); done < <(
    { conda env list 2>/dev/null || true; } | awk '/^[^#]/ && NF>1 {print $NF"/bin/Rscript"}')
  command -v Rscript >/dev/null && cands+=("$(command -v Rscript)")
  found=""; last=""
  for rs in "${cands[@]}"; do
    out=$("$rs" -e "$TEST" 2>&1)
    if echo "$out" | grep -q FAIL; then last="$rs: $(echo "$out" | grep -m1 FAIL)"; continue; fi
    found="$rs"; break
  done
  if [[ -z "$found" ]]; then
    echo "  No Rscript here loads slingshot + monocle3 + harmony. Last try: $last"
    echo "  Install harmony into the R environment once, then resume:"
    echo "      conda install -n $R_ENV -c conda-forge r-harmony"
    echo "      STAGES=\"harmony verify\" bash $0"
    echo "  (without it, the page reads Monocle3 from results/ instead)"
    exit 1
  fi
  echo "  Rscript: $found"
  "$found" "$TRAJ" "$EXPORT_DIR" --methods slingshot monocle3 --from-scratch --harmony \
      --units "${UNITS[@]}" 2>&1 | tee "$EXPORT_DIR/r_fromscratch_harmony.log"
  grep -q "Harmony on" "$EXPORT_DIR/r_fromscratch_harmony.log" || {
    echo "  WARNING: the log has no 'Harmony on ...' line - Harmony may have been skipped"; }
fi

# ---------------------------------------------------------------- 3. verify
if has_stage verify; then
  hr; echo "== verify"
  bad=0
  for f in trajectory_summary.csv trajectory_summary_fromscratch_harmony.csv; do
    if [[ -f "$EXPORT_DIR/$f" ]]; then echo "  $f: $(( $(wc -l < "$EXPORT_DIR/$f") - 1 )) branches"
    else echo "  MISSING $f"; bad=$((bad+1)); fi
  done
  for u in "${UNITS[@]}"; do
    for d in results results_fromscratch_harmony; do
      for tool in slingshot monocle3; do
        if [[ -f "$EXPORT_DIR/$u/$d/${tool}_pseudotime.csv" ]]; then echo "  ok       $u / $d / $tool"
        else echo "  missing  $u / $d / $tool"; fi
      done
    done
  done
  [[ $bad -eq 0 ]] && echo "  done. The page is rebuilt from $EXPORT_DIR" || exit 1
fi
