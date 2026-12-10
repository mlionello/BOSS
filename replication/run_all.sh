#!/usr/bin/env bash
# Runs the replication steps in order and prints one line per step at the end.
#   QUICK=1 bash run_all.sh          smoke test: 3 participants, 250 null draws
#   STEPS="03 04" bash run_all.sh    only these steps
#   CONTINUE=1 bash run_all.sh       go on after a step stopped with an error
# Exit code: 0 when every check of every step passed, 2 when some check failed, 1 after an error.

set -uo pipefail

REPL_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
steps=(01_features 02_setup 03_group_tests 04_voxel_exclusion 05_tables 06_calibration 07_participants)

summary=()
worst=0
for step in "${steps[@]}"; do
  if [ -n "${STEPS:-}" ] && [[ " ${STEPS} " != *" ${step%%_*} "* ]]; then
    continue
  fi
  echo
  echo "=================== ${step}"
  bash "$REPL_DIR/$step/run.sh"
  rc=$?
  case $rc in
    0) summary+=("${step}: all checks passed") ;;
    2) summary+=("${step}: some checks failed"); [ "$worst" -eq 0 ] && worst=2 ;;
    *) summary+=("${step}: stopped with an error (exit code $rc)"); worst=1 ;;
  esac
  if [ "$rc" -ne 0 ] && [ "$rc" -ne 2 ] && [ -z "${CONTINUE:-}" ]; then
    break
  fi
done

echo
echo "=================== replication summary"
printf '%s\n' "${summary[@]}"
exit $worst
