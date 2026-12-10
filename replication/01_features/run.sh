#!/usr/bin/env bash
# Replicates: the feature chain of the pipeline, from the raw features to the regressors
#   - start_end.csv -> data_global.mat, the slider ratings -> behavFeatDict_avg.mat,
#     Essentia + MIR descriptors -> concatdata_mir_fluct.mat / concatdata_emo.mat
#   - the seven feature families (Table 1: ac_loudness 1 component, ac_spectral 6, ac_rhythmic_res 2,
#     emo_rated 3, emo_predicted 2, emo_rated_res 3, emo_predicted_res 2) with the smallest shift
#     of each null (80, 144, 51, 152, 164, 120, 136 TR)
#   - ICC(2,k) of the ten sliders of the behavioural study (0.66-0.92, anger 0.05)
#
# Prerequisite: the raw features in inputs.raw_features (soundFeatDict.json, emoFeatDict.json,
# soundFeat_mir.mat, behavFeatDict_subj.mat), see replication/README.md.
# FEATURES_FROM=concatdata starts from concatdata_mir_fluct.mat and concatdata_emo.mat instead.
#
# Usage: bash run.sh      (QUICK=1 bash run.sh changes nothing here, the step is cheap)

set -euo pipefail

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$STEP_DIR/../common.sh"

run_matlab run_features
