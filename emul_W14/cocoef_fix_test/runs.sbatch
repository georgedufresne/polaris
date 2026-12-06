#!/bin/bash
#SBATCH --job-name=cofix_run
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --array=0-11
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/cocoef_fix_test/logs/run_%A_%a.out
# cocoef_fix_test (2026-12-06): one RGB track per case, original DSEP4 (testset_d4/dsep4_blouin) vs the cocoef mean fix
# (dsep4_cofix). Sets: 30002 ([Fe/H] -1.19, 0.90 Msun) and 30056 ([Fe/H] -0.11, 1.00 Msun), each with its own cocoef
# and forced to -1 (31xxx) and +1 (32xxx). Runner: testset_d4/run_one.sh unchanged (PROG, VARDIR, STOREBASE overrides).
T=/dartfs-hpc/scratch/f007058/emul_W14/cocoef_fix_test
IDS=(30002 31002 32002 30056 31056 32056)
i=$SLURM_ARRAY_TASK_ID; b=$((i / 6)); id=${IDS[$((i % 6))]}
mass=$([ "${id:3:2}" = "02" ] && echo 900 || echo 1000)
if [ $b -eq 0 ]; then export PROG=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/dsep4_blouin/bin STOREBASE=$T/tracks_orig
else export PROG=$T/dsep4_cofix/bin STOREBASE=$T/tracks_fix; fi
export VARDIR=$T/var DSEP_TIMEOUT=6000
echo "case $i: binary $PROG set $id mass $mass $(date)"
bash /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/run_one.sh $id T $mass
echo "exit $? $(date)"
