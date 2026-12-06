#!/bin/bash
#SBATCH --job-name=m15diff
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --array=0-17
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/m15_code_diff_test/logs/run_%A_%a.out
# m15_code_diff_test (2026-12-06): M15 DSEP4 tracks with the production physics (namelists M15/dsep4/env/nml_mc: Monte
# Carlo on, LBlouin20/LHS16/LdeBoer17 off, as the production M15 grid) for 3 production var sets (opalcoef2 0.955,
# 1.000, 1.045) and 3 masses, with the OPAL Monte Carlo scaling on (testset_d4/dsep4_blouin, = production for these runs)
# and off (dsep4_noopal). Runner: testset_d4/run_one.sh unchanged (PROG, NML, VARDIR, STOREBASE overrides).
X=/dartfs-hpc/scratch/f007058/emul_W14/m15_code_diff_test
SETS=($(cat $X/sets.txt)); MASSES=(650 750 800)
i=$SLURM_ARRAY_TASK_ID; b=$((i / 9)); k=$((i % 9)); s=${SETS[$((k / 3))]}; m=${MASSES[$((k % 3))]}
if [ $b -eq 0 ]; then export PROG=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/dsep4_blouin/bin STOREBASE=$X/tracks_opal
else export PROG=$X/dsep4_noopal/bin STOREBASE=$X/tracks_noopal; fi
export NML=/dartfs-hpc/scratch/f007058/M15/dsep4/env/nml_mc VARDIR=$X/var DSEP_TIMEOUT=6000
echo "case $i: $PROG set $s mass $m $(date)"
bash /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/run_one.sh $s T $m
echo "exit $? $(date)"
