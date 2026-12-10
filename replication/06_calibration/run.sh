#!/usr/bin/env bash
# Replicates: the calibration of the npc test on the participants' empirical nulls (Methods 2.7, Results 3.4) --
# the whole circular-shift null of all 25 participants at 198 sampled centres of the right TPOJ1 seed (channel "left"),
# every retained shift in turn taken as the real alignment, 10,000 circular block bootstraps over the shifts.
# Published: false-positive rate 0.051-0.054 at alpha = .05 (95% confidence limits 0.027-0.089) and 0.010-0.012 at
# alpha = .01; participant-level u-values below .05 / .01 / .001 in 5.5-6.0% / 2.3-3.0% / 0.9-1.4% of the cases.
#
# Prerequisite: 03_group_tests (the first level and the models of the participants) and the derivatives, whose images
# are read again for the nulls (about 1-2 h per family). The centres are another random sample than the published one.
# REPL_SOURCE=reference uses the nulls of the reference results folder instead (validate_null_shape files, minutes).
#
# Usage: bash run.sh      (QUICK=1 bash run.sh: 3 participants, 40 centres)

set -euo pipefail

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$STEP_DIR/../common.sh"

run_matlab run_calibration
