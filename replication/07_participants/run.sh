#!/usr/bin/env bash
# Replicates: the contribution of the individual participants to the maps of one seed (Results 3.7, Table 11, Figure 8) --
#   - seed locking: whether a family accounts for the participant's own seed signal at the real alignment, tested
#     against every circular shift (Pillai's trace), per participant and across participants, in each run, with its
#     Bayesian prevalence; each participant's share of the npc statistic and the centres lost without the largest one
#   - the map-wide shift test: whether aligning a family shifts or widens the participant's whole map
#   - the aggregated participant tables (participant_influence)
# Published (right TPOJ1 seed): seed locking of rated emotion in 16 of 25 participants (group p = 0.0002), loudness
# in 7 of 25; the participant with the largest share of the rated-emotion statistic is sub-07 (29%).
# The comparisons across seeds (carrier scores, seed x family interactions) need two seeds and are not run here.
#
# Prerequisite: 03_group_tests (and 04_voxel_exclusion for the shares after the exclusion); the derivatives, whose images
# are read once more for the seed time series (about an hour).
# REPL_SOURCE=reference reads the reference results folder (nothing is written there); REPL_STAGE=seeds,qc takes the seed
# time series of reference.seed_series_dir and the voxel quality control of reference.voxel_qc_dir, so no image is read.
#
# Usage: bash run.sh      (QUICK=1 bash run.sh: the first 3 participants)

set -euo pipefail

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$STEP_DIR/../common.sh"

run_matlab run_participants
