#!/usr/bin/env bash
# Replicates: the first level and the group tests of the temporal-null analysis for one seed,
# one channel and two families (loudness and rated emotion):
#   - per participant, the canonical correlation of the seed with every searchlight sphere before and after
#     removing the family, ranked against the circular shifts of the family (Table 1: 4,871 and 4,727 shifts)
#   - npc (Fisher combination of the participants' u-values, max-statistic FWE over centres) and npcstd
#     (each participant's deviates standardized by the median and MAD of 10,000 fixed centres)
# Published (right TPOJ1 seed, unmasked): npc loudness 1,759 centres (FWE .05 threshold 331.97), rated 30,644 (247.66);
# npcstd loudness 240 (784.17), rated 54 (314.58).
#
# Prerequisite: 02_setup (or REPL_STAGE=setup, reference intermediates). Long running, ~40-45 GB of memory in the
# full mode; an interrupted run resumes at the next participant.
#
# Usage: bash run.sh      (QUICK=1 bash run.sh: first 3 participants, 250 null draws, a smoke test)

set -euo pipefail

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$STEP_DIR/../common.sh"

run_matlab run_group_tests
