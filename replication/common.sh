#!/usr/bin/env bash
# Sourced by the run.sh of every step: paths, the full/quick mode, the log file and the matlab call.
# A step script sets STEP_DIR before sourcing this file.

REPL_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$REPL_DIR/.." && pwd)"

MODE_SUFFIX=""
if [ -n "${QUICK:-}" ] && [ "${QUICK}" != "0" ]; then
  MODE_SUFFIX="_quick"
fi

LOG="$STEP_DIR/bash_script_output${MODE_SUFFIX}.txt"
: > "$LOG"

say() {
  echo "$@" | tee -a "$LOG"
}

# run_matlab <function>: runs replication/<step>/<function>.m, which returns 0 when every check passed
# and 2 when some failed; the step then exits with that code
run_matlab() {
  local fn="$1" rc
  if ! command -v matlab >/dev/null 2>&1; then
    say "matlab is not on the path"
    exit 1
  fi
  set +e
  ( cd "$STEP_DIR" && matlab -batch "addpath('$REPL_DIR/code'); addpath('$STEP_DIR'); status = $fn(); exit(status)" ) 2>&1 | tee -a "$LOG"
  rc=${PIPESTATUS[0]}
  set -e
  if [ "$rc" -eq 0 ]; then
    say "$fn: all checks passed"
  elif [ "$rc" -eq 2 ]; then
    say "$fn: finished, some checks failed (see checks.csv in replication/out)"
  else
    say "$fn: stopped with an error (exit code $rc)"
  fi
  exit "$rc"
}
