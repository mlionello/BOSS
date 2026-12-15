# `replication/`: reproducing the published BOSS results from the derivatives and the raw features
*Author's Note: the replication analysis pipeline and scripts are generated via CLAUDE (Anthropic)*

Each numbered subfolder is one stage: a `run.sh` with the commands (it can be run from any location) and, once run, its
captured `bash_script_output.txt`. Run them in order, or all at once with `run_all.sh`; later stages read the outputs of
earlier ones and stop with a clear message when a prerequisite is missing. The code of `boss/` runs unchanged in a
working copy under `workspace/`, so neither `boss/data` nor the reference results are written.

The check covers **one seed** (right TPOJ1, channel `left`), **two families** (`ac_loudness`, `emo_rated`), the
canonical-correlation model (`pca2sphere`) and radius 1. Every stage ends with its checks (`PASS`, `FAIL`, `SKIP`,
`INFO`) against the published numbers in `reference/`, or against a reference results folder when one is given.

## Results

Status of the full run (25 participants, MATLAB R2022a), every input computed from the derivatives and the raw features.

| # | Result | Status |
|---|---|---|
| [01_features](01_features/) | Raw descriptors -> the seven families (components, smallest shift of each null, Table 1) -> regressors; ICC(2,k) of the slider ratings | Verified: components and null shifts of every family equal Table 1, components equal the reference (\|r\| = 1); ICC 0.66-0.92, anger 0.05. The reference's excerpt timeline differs only in the end of excerpt 16 (0.21 s, reported as INFO; no effect on the regressors) |
| [02_setup](02_setup/) | Seed and target masks, common mask, regressors | Verified: common mask of 261,691 voxels built from the images, identical to the published one; masks and regressors identical to the reference |
| [03_group_tests](03_group_tests/) | First level of the circular-shift null of each participant, `npc` and `npcstd` group tests | Verified: participant-level correlations and z equal the published ones (to 1.5e-12), every centre's statistic and every null maximum too; centres and thresholds at FWE .05 identical (`npc` 1,759 / 331.97 and 30,644 / 247.66; `npcstd` 240 / 784.17 and 54 / 314.58). The voxel-by-voxel comparison of the NIfTI maps was added later and has not been run |
| [04_voxel_exclusion](04_voxel_exclusion/) | Voxel quality control and the group tests without the centres touching an excluded voxel | Verified: flags identical to the reference (k = 5, 13,836 voxels, 5.3%); 2.0% of the centres removed; 1,759 / 30,297 / 240 / 54 centres after the exclusion, as published. Map comparison not run, as in 03 |
| [05_tables](05_tables/) | Map summaries and cluster tables, without and with the exclusion | Verified: extents, peaks, parcels, drops and barycentres equal the published tables (132 checks) |
| [06_calibration](06_calibration/) | Calibration of `npc` on the participants' own nulls (every shift in turn as the real alignment) | Verified with the nulls recomputed from the images: false-positive rate 0.051 at .05 and 0.011 at .01 for both families, within the published ranges |
| [07_participants](07_participants/) | Seed locking, map-wide shift test, participant tables, excerpt profiles against position | Verified: seed series extracted from the images; rated emotion locked in 16 of 25 participants, loudness in 7; every row equal to the published ones |

Not covered: the other seeds and the right channel, `mean2mean`, the five other families, the comparisons across seeds
(carriers, seed x family interactions), the figures and the supplement's centre-wise tables, and the extraction of the
raw descriptors from the audio (Essentia, MIRtoolbox, VGGish) and from the slider logs.

## Before running

`config.json` lists where each input is looked for (relative paths start at the repository root). Put them there, or
set other paths in `config.local.json` (git-ignored, merged over `config.json`):

| `inputs.` key | Content | Stages |
|---|---|---|
| `derivatives` | preprocessed images of the 25 participants | 02, 03, 04, 06, 07 |
| `atlas` | the atlases of `boss/constants.m`, and HCPex for 05 | 02, 05 |
| `raw_features` | Essentia JSONs, MIRtoolbox descriptors, slider ratings (or the `concatdata_*.mat` files, `FEATURES_FROM=concatdata`) | 01 |
| `audio`, `start_end`, `dataset_info`, `web` | excerpts, their boundaries, run order, responses of the rating study | 01 |
| `stim_timing` | `<sub>_run-all_stims_times.01.1D` of the dataset | 07 |
| `spm12` | SPM12 | 01, 02, 03, 05, 06 |

`reference.*` is only needed to compare with, or start from, earlier results (`results_root`, `features_dir`,
`voxel_qc_dir`, `seed_series_dir`):

```json
{
  "workspace": "/data/boss_replication/workspace",
  "output": "/data/boss_replication/out",
  "inputs": { "derivatives": "/data/ds/derivatives", "spm12": "~/Matlab/spm12" },
  "reference": { "results_root": "/mnt/results" }
}
```

## Running

```bash
bash replication/run_all.sh                    # every stage, summary at the end
STEPS="03 04" bash replication/run_all.sh      # only these stages
QUICK=1 bash replication/run_all.sh            # smoke test: 3 participants, 250 null draws
bash replication/05_tables/run.sh              # one stage
```

Every check is printed and written to `out/<mode>/<stage>/checks.csv` (`mode` is `full` or `quick`); exit code 0 when
every check passed, 2 when some failed. The quick mode only checks that the code runs. Tolerances are in `config.json`.

## Starting from intermediate results

| Setting | Effect |
|---|---|
| `FEATURES_FROM=concatdata` | 01 starts from `concatdata_mir_fluct.mat` and `concatdata_emo.mat` |
| `REPL_STAGE=features` | 02 takes the families of `reference.features_dir` |
| `REPL_STAGE=setup` | 02 and 03 copy `params.mat`, `masks.mat` and the common mask of the reference results folder |
| `REPL_STAGE=qc` | 04 and 07 take the voxel quality control of `reference.voxel_qc_dir` |
| `REPL_STAGE=seeds` | 07 takes the seed time series of `reference.seed_series_dir` |
| `REPL_SOURCE=reference` | 04-07 read the reference results folder; what they write goes to `out/` |
| `REPL_RESULTS=<folder>` | the same with any results folder |

Copies taken from the reference are listed in `workspace/<mode>/boss/data/staged_from_reference.txt`; a later plain run
deletes them and computes them from the images.

## External prerequisites

- **MATLAB R2022a or later** with the Statistics and Machine Learning and Image Processing toolboxes, and **SPM12**.
- **Python 3** with `numpy`, `pandas`, `scipy`, `statsmodels` and `tabulate`, for the ICC of 01.
- **Memory and time**: about 40 GB of memory (one image at a time); the full run takes about a day, mostly the first
  level of 03, which resumes at the next participant when interrupted.
