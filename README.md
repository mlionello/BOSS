# BOSS: Brain Orchestra Synchronization Study
This repository contains the MATLAB analysis pipeline, the feature extraction and the replication scripts of the
naturalistic music fMRI study on local versus map-wide functional connectivity.

In the study, 25 participants listened to 16 instrumental excerpts (OpenNeuro ds004007). For each seed region (A1,
TPOJ1, amygdala, a24), the coupling between the seed and every searchlight sphere of the brain is measured with and
without one feature family (acoustic, rated emotion, predicted emotion) regressed out. Each participant's drop in
coupling is tested against circularly shifted copies of the family, and the participants are combined with a
non-parametric combination test (`npc`, and `npcstd` on maps standardized per participant).

## Repository map

```
config.json                  # paths of the inputs that are not in the repository (derivatives, toolboxes)
boss/
  constants.m                # global paths, the seven feature families
  code/
    run_npc_grid.m           # every seed x model, through run_npc_analysis
    run_npc_analysis.m       # one seed: results folder, first level, npc/npcstd group tests, masked tests
    main.m                   # prepares a results folder (masks, common mask, regressors)
    temporal_null_firstlevel.m   # circular-shift null of each participant, combined over participants
    mask_remove_vxoutliers.m     # voxel quality control of the images
    masked_group_tests.m         # group tests without the centres touching an excluded voxel
    calib_exhaustive.m           # calibration of npc on the participants' own nulls
    extract_seed_ts.m, seed_locking.m, mapwide_shift_test.m, participant_influence.m, compare_carriers.m
                                 # participant analyses (which participants carry the maps, and why)
    seed_family_interaction.m    # seed x family interactions
    core/ searchlight/ utils/    # model classes, searchlight mechanics, helpers
    preprocessing_features/      # audio and slider ratings -> feature families (MATLAB + Python)
  data/                      # inputs (see Data) and results/

replication/                 # one numbered folder per stage, each with its run.sh
  README.md                  # what each stage reproduces and its verification status
```

## Data

None of the data is in the repository; `config.json` (`not_in_repo`) lists every input and the script that reads it.

- **fMRI**: the analyses read one preprocessed image per participant (`*_run-all_v_2mni_norm_preproc0_despiked.nii.gz`,
  both runs concatenated, MNI 2 mm) from `boss/data/derivatives` (`deriv_path` in `config.json`). The raw data are on
  OpenNeuro (ds004007); the preprocessing (FSL, ANTs, AFNI) is described in the manuscript's Methods and is not part of
  this repository.
- **Stimuli and ratings**: the excerpts, their boundaries and run order, and the responses of the online rating study,
  under `boss/data/stimuli`, `boss/data/dataset_info` and `boss/data/web`.
- **Atlases**: Harvard-Oxford, Glasser HCP and HCPex, under `boss/data/atlas`.

## Requirements

- MATLAB R2022a or later, with the Statistics and Machine Learning and Image Processing toolboxes.
- SPM12, in `external/spm12` (`toolboxes` in `config.json`).
- For the feature extraction only: MIRtoolbox, and Python 3 with the packages in `config.json` (Essentia with its
  VGGish and emotion models in `preprocessing_features/model` and `weights`).

One participant's image takes about 21 GB in memory; the full grid peaks at about 75 GB per MATLAB process.

## Pipeline: from raw data to published results

1. [`preprocessing_features/`](boss/code/preprocessing_features/) turns the audio and the slider ratings into the seven
   families (`ac_loudness`, `ac_spectral`, `ac_rhythmic_res`, `emo_rated`, `emo_predicted`, `emo_rated_res`,
   `emo_predicted_res`).
2. `run_npc_grid.m` runs every seed and model (`pca2sphere`, `mean2mean`); each one gets a results folder in
   `boss/data/results/` with its first level, `npc`/`npcstd` group tests and masked tests:
   ```matlab
   cd boss/code
   run_npc_grid('dry_run', true)   % lists the runs
   run_npc_grid()
   ```
3. `calib_exhaustive.m` checks the false-positive rate of `npc`; the participant analyses and
   `seed_family_interaction.m` read the finished results folders.
4. [`replication/`](replication/) reproduces the published results of one seed from the derivatives and the raw
   features, with a `run.sh` per stage and a check against every published number. Start here to reproduce a result
   end to end.
