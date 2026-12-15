# `replication/`: reproducing the published BOSS results from the derivatives and the raw features
*Author's Note: the replication analysis pipeline and scripts are generated via CLAUDE (Anthropic)*

Each numbered subfolder is one stage of the analysis, from the raw features to the tables, the calibration and the
participants' contributions: a `run.sh` with the commands (it can be run from any location) and, once run, its captured
`bash_script_output.txt`. Run them in order, or all at once with `run_all.sh`; later stages read the outputs of earlier
ones and stop with a clear message when a prerequisite is missing. The code of `boss/` is run as it is, in a working
copy under `workspace/`, so neither `boss/data` nor the reference results are written.

The check covers **one seed** (right TPOJ1, channel `left`), **two feature families** (loudness `ac_loudness` and rated
emotion `emo_rated`), the canonical-correlation model (`pca2sphere`) and radius 1. Every stage ends with a list of checks
(`PASS`, `FAIL`, `SKIP`, `INFO`) against the published numbers, or against a reference results folder when one is given.

## Results

| # | Stage | Published values checked | Status |
|---|---|---|---|
| [01_features](01_features/) | Raw features -> the seven feature families (components, smallest shift of each null) -> regressors; ICC(2,k) of the slider ratings | Table 1 (k, smallest shift, shifts of the null per family); ICC 0.66-0.92 (anger 0.05); intermediates and component correlations against `reference.features_dir` | Run on real data from `concatdata_*.mat` (39 PASS, ICC from the raw web responses included). The `raw` start is not verified here: the local behavioural file is an older 17-excerpt version that `behav_preprocessing.m` rejects |
| [02_setup](02_setup/) | Seed and target masks, common mask, `params.mat` with the regressors | 261,691 voxels of the common mask; masks, common mask and regressors against the reference folder | Run on three synthetic participants (quick mode): masks, common mask and regressors are built, the structural checks pass. Real-data counts await the derivatives |
| [03_group_tests](03_group_tests/) | First level of the circular-shift null per participant, `npc` and `npcstd` group tests | Centres at FWE .05 and thresholds of both tests (loudness 1,759 / 331.97, rated 30,644 / 247.66 for `npc`; 240 / 784.17 and 54 / 314.58 for `npcstd`); summaries, `X_obs`, `maxstat`, participant-level statistics and the NIfTI maps (voxel by voxel) against the reference folder | Not run (needs the derivatives); call signatures and file names checked against `boss/code` |
| [04_voxel_exclusion](04_voxel_exclusion/) | Voxel quality control (FDR 0.05, k from the chance-agreement rule) and the tests without the centres touching an excluded voxel | k = 5, 13,836 voxels (5.3%), 0.8-4.8% of each participant's voxels flagged, 2.0% of the centres removed, centres and thresholds after the exclusion; the NIfTI maps after the exclusion voxel by voxel against the reference folder | The quality-control part ran on synthetic images; the masked tests await step 03 |
| [05_tables](05_tables/) | Map summary and cluster tables of the `npc` and `npcstd` maps, without and with the exclusion | `map_summary.csv` and `clusters.csv` of the manuscript's tables (extent, peak, parcels, drop, barycentre) | The MATLAB port of the table code of the original script `draw_npc_figures_wscv.py` equals that script on a synthetic results folder (both variants, with and without the exclusion; 16 clusters each, equal extents, cerebellum, brainstem, white matter and subcortical labels): no difference. Real-data comparison awaits the server |
| [06_calibration](06_calibration/) | Calibration of the `npc` test on the participants' empirical nulls (every shift in turn as the real alignment, 10,000 block bootstraps) | False-positive rate 0.051-0.054 at .05 and 0.010-0.012 at .01; participant-level u below .05 / .01 / .001 in 5.5-6.0% / 2.3-3.0% / 0.9-1.4% | Reference source (stored nulls) ran on synthetic nulls; the recomputation (`validate_null_shape`) awaits the derivatives |
| [07_participants](07_participants/) | Seed locking, map-wide shift test and the aggregated participant tables | Seed locking of rated emotion in 16 of 25 participants (p = 0.0002), loudness in 7; largest share of the rated-emotion statistic sub-07 (29%); map-wide shift rows; excerpt profiles against position | Ran on a synthetic six-participant folder (seed locking, map-wide shift, `participant_influence`); the design check reproduces the published rows from the real stimulus files |

The comparisons across seeds (carrier scores, seed x family interactions) need at least two seeds and are not part of
this check. Nor are the figures, the centre-wise region tables of the supplement, the other seeds, the right channel
(left TPOJ1 seed), `mean2mean`, the five other families, and the extraction of the raw features from the audio (Essentia,
MIRtoolbox, VGGish) and from the slider logs.

## Before running

### Inputs that are not in the repository

`config.json` lists where each one is looked for (relative paths start at the repository root, `boss/data/...`); put
them there, or set the paths in `config.local.json` (git-ignored, merged over `config.json`):

| `inputs.` key | Content | Stages |
|---|---|---|
| `derivatives` | preprocessed images of the 25 participants, `<sub>/**/*_run-all_v_2mni_norm_preproc0_despiked.nii.gz` | 02, 03, 04, 06, 07 |
| `atlas` | the atlas folder of `boss/constants.m` (Harvard-Oxford, Glasser HCP) and, for 05, `HCPex_resampled.nii.gz` with `labels_HCPex.txt` | 02, 05 |
| `raw_features` | `soundFeatDict.json`, `emoFeatDict.json` (Essentia), `soundFeat_mir.mat` (MIRtoolbox descriptors), `behavFeatDict_subj.mat` (slider ratings), optionally `mir_meta.mat`; or `concatdata_mir_fluct.mat` and `concatdata_emo.mat` for `FEATURES_FROM=concatdata` | 01 |
| `audio`, `start_end`, `dataset_info`, `web` | excerpts, excerpt boundaries, task order and onsets of one participant, responses of the behavioural study (`responses.tar.gz`, `audio_paths.csv`, `slider_labels_ita.csv`) | 01 |
| `stim_timing` | `<sub>_run-all_stims_times.01.1D` of the dataset | 07 (design check) |
| `spm12` | SPM12 (`spm_hrf` for the regressors, Neuromorphometrics labels for 05) | 01, 02, 03, 05, 06 |

`reference.*` is only needed to compare with or to start from earlier results (see below): `results_root` (folder with
the `*__TPOJ1_fam2_WSCV_pca2sphere` results, e.g. the copy on the Emperor drive), `features_dir`, `voxel_qc_dir`,
`seed_series_dir`.

```json
{
  "workspace": "/data/boss_replication/workspace",
  "output": "/data/boss_replication/out",
  "inputs": { "derivatives": "/data/ds/derivatives", "spm12": "~/Matlab/spm12" },
  "reference": { "results_root": "/mnt/emperor/CCABA_new/results" }
}
```

The working copy and the outputs go to `replication/workspace/<mode>/` and `replication/out/<mode>/` (`mode` is `full` or
`quick`; both git-ignored) unless `workspace` and `output` say otherwise: the first level and the accumulators are large.

### Software

MATLAB R2024a with the Statistics and Machine Learning and Image Processing toolboxes, SPM12, and Python 3 with `numpy`,
`pandas`, `scipy`, `statsmodels` (the ICC of step 01; its report also imports `tabulate`). Peak memory of 03 is about 40 GB, as the images are read one participant at a
time; its first level takes hours and resumes at the next participant when interrupted. 04, 06 and 07 read the images
once more (roughly an hour for 04 and 07 and one to two hours per family for the calibration nulls; estimates from the
image size, not measured).

## Running

```bash
bash replication/run_all.sh                    # every stage, summary at the end
STEPS="03 04" bash replication/run_all.sh      # only these stages
CONTINUE=1 bash replication/run_all.sh         # go on after a stage stopped with an error
QUICK=1 bash replication/run_all.sh            # smoke test: 3 participants, 250 null draws, 3 calibration participants
bash replication/05_tables/run.sh              # one stage
```

The quick mode checks that the code runs; the numbers of the published tables are compared in the full mode only.
Exit code 0 when every check passed, 2 when some failed, 1 after an error. Every check is printed and written to
`out/<mode>/<stage>/checks.csv`; the generated tables are in the same folder. Tolerances are in `config.json`
(`tolerances`: counts 0.5%, thresholds 0.1%, statistics 0.01%, correlations 1e-6, component correlation 0.999, ICC 0.005).

## Starting from intermediate results

Each stage can use results stored elsewhere, which are only read:

| Setting | Effect |
|---|---|
| `FEATURES_FROM=concatdata` | 01 starts from `concatdata_mir_fluct.mat` and `concatdata_emo.mat` |
| `REPL_STAGE=features` | 02 takes the families of `reference.features_dir` instead of those of 01 |
| `REPL_STAGE=setup` | 02 and 03 copy `params.mat`, `masks.mat` and the common mask of the reference results folder |
| `REPL_STAGE=qc` | 04 and 07 take the voxel quality control of `reference.voxel_qc_dir`, no image is read |
| `REPL_STAGE=seeds` | 07 takes the seed time series of `reference.seed_series_dir` (`seeds.mat` and `<sub>_seed_timeseries.mat`) |
| `REPL_SOURCE=reference` | 04-07 read the reference results folder (`reference.results_root`) instead of the one made by 03; anything they write goes to `out/`; 06 uses the stored nulls |
| `REPL_RESULTS=<folder>` | the same with any results folder |

`COMMON_MASK.mat` and `nifti_info.mat` are taken from the folder next to a reference results folder when the working copy
has none (`data/results/<folder>` -> `data/`). Several settings can be combined, e.g.
`REPL_SOURCE=reference REPL_STAGE=seeds,qc bash 07_participants/run.sh` runs the participant stage on the stored results.

What is copied this way (the common mask, `nifti_info.mat`, `voxel_qc/` and its `seeds/`) is listed in
`workspace/<mode>/boss/data/staged_from_reference.txt`. A stage run on the working copy's own results (no `REPL_SOURCE`,
no `REPL_RESULTS`) deletes the listed copy that it would otherwise build, unless its `REPL_STAGE` asks for it again: 02
the common mask, 04 the voxel quality control, 07 the seed time series. A plain `run_all.sh` after a run on the reference
therefore computes them from the images. Copies made before the list existed are not on it: delete `COMMON_MASK.mat`,
`nifti_info.mat` and `voxel_qc/` in `workspace/<mode>/boss/data` by hand. A results folder staged by `REPL_STAGE=setup`
is not replaced; delete it to build the masks and the regressors again.

To redo only the group tests of 03, copy the reference's `wscv/temporal_null_firstlevel` into the working results folder
before the stage (the first level skips what is on disk); this path is not exercised by the scripts.

## Layout

`config.json`, `common.sh`, `run_all.sh`: settings and shell helpers. `code/`: the helpers of the stages (`repl_config`,
`repl_workspace`, `repl_checks`, staging and comparison functions). `reference/`: the published tables the checks read
(`families.csv`, `slider_icc.csv`, `map_summary.csv`, `clusters.csv` and the participant tables, taken from the
manuscript's figure tables and the stored participant analyses). `0N_*/`: one stage each, a `run.sh` and its MATLAB driver.
