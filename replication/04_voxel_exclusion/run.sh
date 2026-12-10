#!/usr/bin/env bash
# Replicates: the voxel exclusion of the manuscript (Methods 2.3 and 2.5, Results 3.1) --
#   - per participant, the voxels whose noise exceeds the participant's own empirical null (FDR 0.05), and the voxels
#     flagged by at least k participants, k from the chance-agreement rule (k = 5 of 25; 13,836 voxels = 5.3% of the
#     common mask; 0.8-4.8% of each participant's voxels flagged)
#   - the npc and npcstd tests repeated without the centres whose sphere holds an excluded voxel (2.0% of the centres);
#     published (right TPOJ1 seed): npc loudness 1,759 centres (331.97), rated 30,297 (247.46);
#     npcstd loudness 240 (784.17), rated 54 (314.46)
#
# Prerequisite: 03_group_tests (the accumulators of the first level) and the derivatives, whose images are read once per
# participant (the slow part); REPL_STAGE=qc takes the quality control of reference.voxel_qc_dir instead.
# REPL_SOURCE=reference runs the masked tests on the reference results folder (nothing is written there).
#
# Usage: bash run.sh      (QUICK=1 bash run.sh: the first 3 participants only)

set -euo pipefail

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$STEP_DIR/../common.sh"

run_matlab run_voxel_exclusion
