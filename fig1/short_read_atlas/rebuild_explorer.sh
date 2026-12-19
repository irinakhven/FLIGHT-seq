#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
# ---------------------------------------------------------------------------
# rebuild_explorer.sh
#
# The whole rerun, start to finished HTML. Set it going and leave it.
#
#   1  all-sample runs   raw + ds3000   over all 133 samples
#   2  sheet-2 runs      raw + ds3000   over the 31 standard-condition samples
#   3  verify            every expected sample actually reached the joint table
#   4  artifact          the combined four-dataset explorer
#
# The 97 samples already processed are not reprocessed; only the 16 new ones
# go through the per-sample pipeline. The joint step reruns over everything,
# because the PCA/UMAP is fitted on all samples together.
#
# Usage
#   ./rebuild_explorer.sh                    # everything, logs to logs/
#   nohup ./rebuild_explorer.sh &            # same, survives a closed terminal
#   STAGES="verify artifact" ./rebuild_explorer.sh     # resume from a stage
#   JOINT_MAX_CELLS=200000 ./rebuild_explorer.sh       # if the joint step OOMs
#   DRY_RUN=1 ./rebuild_explorer.sh          # print the commands, run nothing
#
# It stops at the first failure rather than carrying a half-finished run into
# the next stage, and says which stage to resume from.
# ---------------------------------------------------------------------------
set -uo pipefail

ROOT="${ROOT:-${FLIGHTSEQ_DATA}/BD_SR_analysis}"
STD_ROOT="${STD_ROOT:-${FLIGHTSEQ_DATA}/BD_SR_analysis_std}"
CODE_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
STD_LIST="${STD_LIST:-$CODE_DIR/std_samples.txt}"
# How many samples the all-sample run must see before it is worth starting.
# 113 up to the Sept 2026 sheet, 133 with pool274 + pool277 + BD_112 linked in.
EXPECT_SAMPLES="${EXPECT_SAMPLES:-133}"
OUT_HTML="${OUT_HTML:-$ROOT/embedding_explorer_combined.html}"
LOGDIR="${LOGDIR:-$ROOT/logs}"
STAGES="${STAGES:-all std verify artifact}"
DRY_RUN="${DRY_RUN:-0}"
JOINT_MAX_CELLS="${JOINT_MAX_CELLS:-}"
MAX_CELLS="${MAX_CELLS:-60000}"
MAX_MARKER_CELLS="${MAX_MARKER_CELLS:-25000}"
PY="${PY:-python}"

NEW_SAMPLES=(BD_33 BD_182a BD_182b BD_182c BD_183a BD_183b BD_183c
             BD_184a BD_184b BD_184c BD_81 BD_82 BD_84 BD_85 BD_87 BD_88)

cd "$CODE_DIR" || exit 1;
mkdir -p "$LOGDIR"
STAMP=$(date +%Y%m%d_%H%M%S)
MAIN_LOG="$LOGDIR/rebuild_$STAMP.log"

say() { printf '%s | %s\n' "$(date +%H:%M:%S)" "$*" | tee -a "$MAIN_LOG"; }
hr()  { printf '%s\n' "----------------------------------------------------------------" \
        | tee -a "$MAIN_LOG"; }
has_stage() { [[ " $STAGES " == *" $1 "* ]]; }

# run a command, tee its output to its own log, keep the command's exit status
# (not tee's) and report how long it took
stage() {
  local name="$1"; shift
  local log="$LOGDIR/${name}_$STAMP.log"
  hr
  say "STAGE $name -> $log"
  say "  $*"
  if [[ "$DRY_RUN" == "1" ]]; then say "  [dry run, not executed]"; return 0; fi
  local t0=$SECONDS
  ( "$@" ) 2>&1 | tee "$log"
  local rc=${PIPESTATUS[0]}
  local mins=$(( (SECONDS - t0) / 60 ))
  if [[ $rc -ne 0 ]]; then
    say "  FAILED after ${mins} min (exit $rc). Full output: $log"
    return $rc
  fi
  say "  done in ${mins} min"
  return 0
}

die() {
  hr
  say "STOPPED. $1"
  say "Resume with:  STAGES=\"$2\" $0"
  exit 1
}

hr
say "rebuild starting"
say "  all-sample root : $ROOT"
say "  sheet-2 root    : $STD_ROOT"
say "  stages          : $STAGES"
say "  main log        : $MAIN_LOG"

# ------------------------------------------------------------ preflight -----
n_found=$("$PY" -m bd_retorg.run_analysis --dry-run 2>/dev/null \
          | sed -n 's/.*found \([0-9]\+\) samples.*/\1/p' | head -1)
say "  samples visible : ${n_found:-unknown}"
if [[ "${n_found:-0}" -lt "$EXPECT_SAMPLES" ]]; then
  die "only ${n_found:-0} samples are visible, expected $EXPECT_SAMPLES. Check the input sample directories against the 133-library roster." "$STAGES"
fi
if [[ ! -f "$STD_LIST" ]]; then
  die "the sheet-2 sample list is missing: $STD_LIST" "$STAGES"
fi
# '#' starts a comment, so a candidate can sit in the file switched off with a
# note about why, instead of only in someone's memory.
STD_SAMPLES=$(sed -e 's/#.*//' -e 's/[[:space:]]\+/ /g' "$STD_LIST" | tr '\n' ' ')
say "  sheet-2 samples : $(echo "$STD_SAMPLES" | wc -w)"

JOINT_ARG=()
[[ -n "$JOINT_MAX_CELLS" ]] && JOINT_ARG=(--joint-max-cells "$JOINT_MAX_CELLS")

# ------------------------------------------------------------ 1. all --------
if has_stage all; then
  stage all "$PY" -m bd_retorg.run_analysis --depths raw 3000 \
      --output-root "$ROOT" --rebuild-metadata "${JOINT_ARG[@]}" \
    || die "the all-sample run failed." "all std verify artifact"
else
  say "skipping stage: all"
fi

# ------------------------------------------------------------ 2. sheet-2 ----
if has_stage std; then
  # shellcheck disable=SC2086
  stage std "$PY" -m bd_retorg.run_analysis --depths raw 3000 \
      --output-root "$STD_ROOT" --rebuild-metadata "${JOINT_ARG[@]}" \
      --samples $STD_SAMPLES \
    || die "the sheet-2 run failed." "std verify artifact"
else
  say "skipping stage: std"
fi

# ------------------------------------------------------------ 3. verify -----
if has_stage verify; then
  hr
  say "STAGE verify"
  if [[ "$DRY_RUN" == "1" ]]; then
    say "  [dry run, not executed]"
  else
    NEW_LIST="${NEW_SAMPLES[*]}" ROOT="$ROOT" STD_ROOT="$STD_ROOT" \
    "$PY" - <<'EOF' 2>&1 | tee -a "$MAIN_LOG"
import os, sys, pandas as pd

want = os.environ["NEW_LIST"].split()
bad = []
for root, label, expect_new in ((os.environ["ROOT"], "all", True),
                                (os.environ["STD_ROOT"], "sheet-2", False)):
    for depth in ("raw", "ds3000"):
        p = os.path.join(root, depth, "comparison", "joint", "pseudobulk_table.csv")
        if not os.path.exists(p):
            print(f"  MISSING  {label}/{depth}: {p}")
            bad.append(p); continue
        df = pd.read_csv(p, index_col=0)
        s = set(df.index.astype(str))
        note = ""
        if expect_new:
            gone = [x for x in want if x not in s]
            note = "  new samples missing: " + ", ".join(gone) if gone else ""
            if gone:
                bad.append(f"{label}/{depth}")
        mk = os.path.join(root, depth, "comparison", "joint", "marker_expression.npz")
        has_mk = "markers ok" if os.path.exists(mk) else "NO MARKER FILE"
        print(f"  {label:8s} {depth:7s} {len(s):4d} samples   {has_mk}{note}")
        if not os.path.exists(mk):
            bad.append(f"{label}/{depth} markers")
        # the metadata fix, checked where it actually has to land
        if "BD_46_ribodpl" in s:
            r = df.loc["BD_46_ribodpl"]
            age = r.get("age_week_nominal")
            bat = r.get("organoid_batch")
            ok = str(bat) == "LU-30" and float(age or 0) == 29.0
            print(f"           BD_46_ribodpl: batch={bat} age={age} "
                  f"{'ok' if ok else '<< NOT INHERITED'}")
            if not ok:
                bad.append("BD_46_ribodpl metadata")
sys.exit(1 if bad else 0)
EOF
    rc=${PIPESTATUS[0]}
    [[ $rc -eq 0 ]] || die "the joint tables are not complete (see above)." "verify artifact"
    say "  all joint tables complete"
  fi
else
  say "skipping stage: verify"
fi

# ------------------------------------------------------------ 4. artifact ---
if has_stage artifact; then
  stage artifact "$PY" -m bd_retorg.make_artifact \
      --max-cells "$MAX_CELLS" --max-marker-cells "$MAX_MARKER_CELLS" \
      --dataset "raw:all:$ROOT/raw/comparison/joint" \
      --dataset "raw:sheet2:$STD_ROOT/raw/comparison/joint" \
      --dataset "ds3000:all:$ROOT/ds3000/comparison/joint" \
      --dataset "ds3000:sheet2:$STD_ROOT/ds3000/comparison/joint" \
      --out "$OUT_HTML" \
    || die "building the page failed." "artifact"
else
  say "skipping stage: artifact"
fi

hr
if [[ "$DRY_RUN" == "1" ]]; then
  say "dry run complete, nothing was executed"
  exit 0
fi
if [[ -f "$OUT_HTML" ]]; then
  say "PAGE: $OUT_HTML  ($(du -h "$OUT_HTML" | cut -f1))"
fi
say "finished. logs in $LOGDIR"
exit 0
