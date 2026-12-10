#!/usr/bin/env bash
# Replicates: the tables generated from the maps (manuscript results and supplement) -- for the npc and the npcstd
# maps of the seed, without and with the voxel exclusion:
#   - map summary: centres significant at FWE .05, share in auditory cortex, median and largest drop, share of the
#     participants with a positive deviate, share of the statistic carried by the largest participant, share of centres
#     that stay significant without it, FWE threshold, peak over threshold
#   - clusters (18-connected, at least 10 centres): extent, peak, peak and barycentre parcels, drop, barycentre
#
# Prerequisite: 03_group_tests and, for the tables after the exclusion, 04_voxel_exclusion. The atlas folder
# (inputs.atlas) needs HCPex_resampled.nii.gz and labels_HCPex.txt; SPM12 supplies the Neuromorphometrics labels.
# REPL_SOURCE=reference tabulates the reference results folder, with its own masked results if 04_voxel_exclusion has none.
#
# Usage: bash run.sh

set -euo pipefail

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$STEP_DIR/../common.sh"

run_matlab run_tables
