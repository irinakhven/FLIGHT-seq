#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# Start the PB601 retinal-organoid pipeline in a persistent tmux session.
# The pipeline window runs the workflow; the monitor window refreshes health,
# checkpoint status, and recent master-log output every 30 seconds.
set -Eeuo pipefail

THIS_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PIPE="$THIS_DIR/run_retinal_organoid_9samples.sh"
OUT_ROOT="${OUT_ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_PB601_9samples_20261121}"
MASTER_LOG="$OUT_ROOT/pipeline.master.log"
SESSION="${TMUX_SESSION:-retinal9}"
SOCKET_NAME="${TMUX_SOCKET_NAME:-retinal9}"

command -v tmux >/dev/null 2>&1 || {
  printf 'ERROR: tmux is not installed or is not on PATH\n' >&2
  exit 1
}

if tmux -L "$SOCKET_NAME" has-session -t "$SESSION" 2>/dev/null; then
  printf 'ERROR: tmux session %s already exists; refusing to start a duplicate pipeline\n' "$SESSION" >&2
  printf 'Attach with: tmux -L %q attach -t %q\n' "$SOCKET_NAME" "$SESSION" >&2
  exit 2
fi

mkdir -p "$OUT_ROOT"

printf -v pipeline_command \
  'set -o pipefail; bash %q run 2>&1 | tee -a %q; rc=${PIPESTATUS[0]}; printf "\\nPipeline command exited rc=%%s at %%s\\n" "$rc" "$(date -Is)" | tee -a %q; bash %q health 2>&1 | tee -a %q || true; exit "$rc"' \
  "$PIPE" "$MASTER_LOG" "$MASTER_LOG" "$PIPE" "$MASTER_LOG"

printf -v monitor_command \
  'MONITOR_SECONDS=30 bash %q monitor' "$PIPE"

tmux -L "$SOCKET_NAME" new-session -d -s "$SESSION" -n pipeline "bash -lc $(printf %q "$pipeline_command")"
tmux -L "$SOCKET_NAME" set-option -t "$SESSION" remain-on-exit on >/dev/null
tmux -L "$SOCKET_NAME" new-window -d -t "$SESSION" -n monitor "bash -lc $(printf %q "$monitor_command")"
tmux -L "$SOCKET_NAME" select-window -t "$SESSION:monitor"

printf 'Started pipeline in persistent tmux session: %s\n' "$SESSION"
printf 'Attach live:  tmux -L %q attach -t %q\n' "$SOCKET_NAME" "$SESSION"
printf 'One snapshot: tmux -L %q capture-pane -p -t %q:monitor -S -35\n' "$SOCKET_NAME" "$SESSION"
printf 'Detach safely: press Ctrl-b, then d\n'
