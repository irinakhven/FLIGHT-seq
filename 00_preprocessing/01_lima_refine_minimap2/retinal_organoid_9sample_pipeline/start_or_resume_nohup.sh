#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../../setup.sh"
fi
# Start the PB601 retinal-organoid workflow as a detached nohup process.
# This returns immediately to the normal shell; monitoring is independent.
set -Eeuo pipefail

THIS_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PIPE="$THIS_DIR/run_retinal_organoid_9samples.sh"
OUT_ROOT="${OUT_ROOT:-${FLIGHTSEQ_DATA}/retinal_organoid_minimap2/postprocess_PB601_9samples_20261121}"
MASTER_LOG="$OUT_ROOT/pipeline.master.log"
LOCK_FILE="$OUT_ROOT/pipeline.lock"
LAUNCH_PID_FILE="$OUT_ROOT/nohup.launcher.pid"

mkdir -p "$OUT_ROOT"

if ! flock -n "$LOCK_FILE" true 2>/dev/null; then
  printf 'ERROR: the pipeline lock is already held; refusing to start a duplicate run.\n' >&2
  bash "$PIPE" status || true
  exit 2
fi

printf '\n[nohup-launcher %s] starting/resuming pipeline\n' "$(date -Is)" >> "$MASTER_LOG"
nohup setsid bash "$PIPE" run >> "$MASTER_LOG" 2>&1 < /dev/null &
launch_pid=$!
printf '%s\n' "$launch_pid" > "$LAUNCH_PID_FILE"

started=0
for _ in $(seq 1 15); do
  if ! kill -0 "$launch_pid" 2>/dev/null; then
    printf 'ERROR: pipeline process exited during startup; recent log follows:\n' >&2
    tail -n 25 "$MASTER_LOG" >&2 || true
    exit 1
  fi
  if ! flock -n "$LOCK_FILE" true 2>/dev/null; then
    started=1
    break
  fi
  sleep 1
done

if [ "$started" -ne 1 ]; then
  printf 'ERROR: process %s is alive but did not acquire the pipeline lock within 15 seconds.\n' "$launch_pid" >&2
  printf 'Check: tail -n 50 %s\n' "$MASTER_LOG" >&2
  exit 1
fi

printf 'Pipeline started in the background (launcher PID %s).\n' "$launch_pid"
printf 'Live monitor: bash %q monitor\n' "$PIPE"
printf 'Stop only the monitor with Ctrl-C; the pipeline will continue.\n'
printf 'Master log: tail -F %q\n' "$MASTER_LOG"

