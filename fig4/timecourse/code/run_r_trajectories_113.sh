#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# run_r_trajectories_113.sh
#
# Slingshot and Monocle3 over the 113-sample joint object.
#
#   1  export    per-lineage matrices, coordinates and raw counts for R
#   2  scanpy    both tools on scanpy's PCA / UMAP / leiden
#   3  scratch   both tools on an embedding R computes for itself
#   4  verify    every unit produced a summary for both tools
#
# Two passes on purpose. Given scanpy's coordinates the tools are comparable to
# the DPT result and to each other but not independent of it; from scratch they
# rebuild HVGs, PCA, UMAP and clusters in R, so where they still agree, they
# agree independently. The page shows Slingshot from the first and Monocle3
# from the second, which is how the 97-sample version read.
#
# Usage
#   ./run_r_trajectories_113.sh                  # everything, logs to logs/
#   STAGES="scratch verify" ./run_r_trajectories_113.sh
#   UNITS="Photoreceptor_lineage" ./run_r_trajectories_113.sh
#   DRY_RUN=1 ./run_r_trajectories_113.sh
#
# Run it from the python environment that has scanpy — the export stage needs
# that, and the R stages need slingshot and monocle3, which live in a different
# conda environment (rtraj). Rather than making you switch between them, this
# looks for an Rscript that can actually LOAD both packages and uses that one.
# Override with RSCRIPT=/path/to/Rscript if it picks the wrong one.
# ---------------------------------------------------------------------------
set -uo pipefail

CODE_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$CODE_DIR/../../../setup.sh"
export PYTHONPATH="$FLIGHTSEQ_ROOT/fig1/short_read_atlas${PYTHONPATH:+:$PYTHONPATH}"
ROOT="${ROOT:-$FLIGHTSEQ_DATA/BD_SR_analysis}"
EXPORT_DIR="${EXPORT_DIR:-$ROOT/raw/comparison/r_export_113}"
RSCRIPT="${RSCRIPT:-}"
R_ENV="${R_ENV:-rtraj}"
TRAJ="${TRAJ:-$CODE_DIR/trajectories.R}"
LOGDIR="${LOGDIR:-$ROOT/logs}"
STAGES="${STAGES:-export scanpy scratch verify}"
UNITS="${UNITS:-}"
CELLS="${CELLS:-8000}"
DRY_RUN="${DRY_RUN:-0}"
PY="${PY:-python}"

UNIT_LIST=(Photoreceptor_lineage Progenitor_glia Interneurons)
[[ -n "$UNITS" ]] && read -r -a UNIT_LIST <<< "$UNITS"

cd "$ROOT" || { echo "cannot cd to $ROOT"; exit 1; }
mkdir -p "$LOGDIR"
STAMP=$(date +%Y%m%d_%H%M%S)
MAIN_LOG="$LOGDIR/rtraj_$STAMP.log"
: > "$MAIN_LOG"

say() { printf '%s | %s\n' "$(date +%H:%M:%S)" "$*" | tee -a "$MAIN_LOG"; }
hr()  { printf '%s\n' "----------------------------------------------------------------" | tee -a "$MAIN_LOG"; }
has_stage() { [[ " $STAGES " == *" $1 "* ]]; }

stage() {
  local name="$1"; shift
  local log="$LOGDIR/${name}_$STAMP.log"
  hr; say "STAGE $name -> $log"; say "  $*"
  if [[ "$DRY_RUN" == "1" ]]; then say "  [dry run]"; return 0; fi
  local t0=$SECONDS
  ( "$@" ) 2>&1 | tee "$log"
  local rc=${PIPESTATUS[0]}
  say "  $([[ $rc -eq 0 ]] && echo done || echo FAILED rc=$rc) in $(( (SECONDS-t0)/60 )) min"
  return $rc
}
die() { hr; say "STOPPED. $1"; say "Resume with:  STAGES=\"$2\" $0"; exit 1; }

hr
say "R trajectories over the 113-sample joint object"
say "  export dir : $EXPORT_DIR"
say "  units      : ${UNIT_LIST[*]}"
say "  stages     : $STAGES"

# ------------------------------------------- preflight: python, then Rscript
PKG_TEST='for (p in c("slingshot","monocle3","igraph","Matrix")) {
    ok <- tryCatch({suppressMessages(library(p, character.only=TRUE)); "ok"},
                   error=function(e) paste("FAIL:", conditionMessage(e)))
    cat(p, ok, "\n")}'

if [[ "$DRY_RUN" != "1" ]]; then
  if ! "$PY" -c "import bd_retorg, scanpy, anndata" 2>/dev/null; then
    die "'$PY' cannot import bd_retorg/scanpy. Run this from the environment that has them (conda activate scanpy) - the R packages are found separately below, so you do not need to switch." "$STAGES"
  fi
  say "  python ok: $("$PY" -c 'import sys;print(sys.executable)')"

  # candidate Rscripts, most specific first. 'installed' is not the same as
  # 'loads' - each candidate is judged by whether the packages actually load.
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

  found=""
  declare -A seen=()
  for rs in "${cands[@]}"; do
    [[ -n "${seen[$rs]:-}" ]] && continue
    seen[$rs]=1
    pk=$("$rs" -e "$PKG_TEST" 2>&1)
    if echo "$pk" | grep -q FAIL; then
      say "  no  $rs  ($(echo "$pk" | grep -m1 FAIL | sed 's/.*FAIL: //'))"
    else
      say "  yes $rs"
      echo "$pk" | sed 's/^/    /' | tee -a "$MAIN_LOG" >/dev/null
      found="$rs"; break
    fi
  done

  if [[ -z "$found" ]]; then
    hr
    say "No Rscript on this machine can load slingshot and monocle3."
    say "Create the environment once, then rerun this script as you did:"
    say "    conda env create -f $CODE_DIR/../environment.trajectories.yml    # creates '$R_ENV'"
    say "If '$R_ENV' exists but a package is missing:"
    say "    conda install -n $R_ENV -c conda-forge -c bioconda r-monocle3 bioconductor-slingshot r-igraph"
    say "Do NOT 'conda activate $R_ENV' and rerun - the export stage needs scanpy."
    say "If your R lives somewhere unusual:  RSCRIPT=/path/to/Rscript $0"
    die "no usable R found." "$STAGES"
  fi
  RSCRIPT="$found"
else
  RSCRIPT="${RSCRIPT:-Rscript}"
fi

# ------------------------------------------------------------- 1. export ----
if has_stage export; then
  stage export "$PY" -m bd_retorg.export_for_r --depth raw \
      --output-root "$ROOT" --out "$EXPORT_DIR" \
      --units "${UNIT_LIST[@]}" --cells "$CELLS" --counts \
    || die "the export failed." "export scanpy scratch verify"
else
  say "skipping stage: export"
fi

# ----------------------------------------------- 2. on scanpy's coordinates --
if has_stage scanpy; then
  stage scanpy "$RSCRIPT" "$TRAJ" "$EXPORT_DIR" \
      --methods slingshot monocle3 --units "${UNIT_LIST[@]}" \
    || die "the scanpy-coordinate run failed." "scanpy scratch verify"
else
  say "skipping stage: scanpy"
fi

# ------------------------------------------------------ 3. from scratch -----
if has_stage scratch; then
  stage scratch "$RSCRIPT" "$TRAJ" "$EXPORT_DIR" \
      --methods slingshot monocle3 --units "${UNIT_LIST[@]}" --from-scratch \
    || die "the from-scratch run failed." "scratch verify"
else
  say "skipping stage: scratch"
fi

# ------------------------------------------------------------- 4. verify ----
if has_stage verify; then
  hr; say "STAGE verify"
  if [[ "$DRY_RUN" == "1" ]]; then
    say "  [dry run]"
  else
    bad=0
    for f in trajectory_summary.csv trajectory_summary_fromscratch.csv; do
      if [[ -f "$EXPORT_DIR/$f" ]]; then
        say "  $f: $(( $(wc -l < "$EXPORT_DIR/$f") - 1 )) branches"
      else
        say "  MISSING  $f"; bad=$((bad+1))
      fi
    done
    for u in "${UNIT_LIST[@]}"; do
      for tool in slingshot monocle3; do
        hit=$(find "$EXPORT_DIR/$u" -maxdepth 2 -name "${tool}_pseudotime.csv" 2>/dev/null | wc -l)
        if [[ "$hit" -eq 0 ]]; then
          say "  NO RESULT  $u / $tool"; bad=$((bad+1))
        else
          say "  ok         $u / $tool  ($hit result dir(s))"
        fi
      done
    done
    [[ "$bad" -eq 0 ]] || die "$bad expected output(s) are missing." "verify"
    say "  all units produced both tools"
  fi
else
  say "skipping stage: verify"
fi

hr
say "finished. logs in $LOGDIR"
say "trajectory results are under $EXPORT_DIR"
exit 0
