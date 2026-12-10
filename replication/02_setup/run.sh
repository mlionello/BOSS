#!/usr/bin/env bash
# Replicates: the setup of the seed's results folder -- the common analysis mask of the 25 participants
# (261,691 voxels), the seed and target masks, and params.mat with the regressors of the seven families.
#
# Prerequisite: 01_features (or REPL_STAGE=features to take the families of reference.features_dir),
# the derivatives (inputs.derivatives) and the atlas (inputs.atlas).
# REPL_STAGE=setup copies params.mat, masks.mat and the common mask of the reference results folder instead.
#
# Usage: bash run.sh      (QUICK=1 bash run.sh uses the first participants only)

set -euo pipefail

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$STEP_DIR/../common.sh"

run_matlab run_setup
