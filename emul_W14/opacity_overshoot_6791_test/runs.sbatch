#!/bin/bash
#SBATCH --job-name=n6791phys
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=03:00:00
#SBATCH --array=0-26
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/opacity_overshoot_6791_test/logs/run_%A_%a.out
# opacity_overshoot_6791_test (2026-12-06): how much do the two physics inputs missing from W's training (DSEP4's OPAL
# Monte Carlo scaling and core overshoot) move NGC 6791 turn-off stars? 3 NGC 6791 var sets (~/mcdsep/MC_var, KTTAU 0/5,
# opalcoef2 0.955 / 1.001 / 1.044, ALPHAC 0.12-0.15; deboercoef 1 appended for DSEP4) at 1.0, 1.1, 1.2 Msun:
#   full    = DSEP4 (testset_d4/dsep4_blouin), production namelists M15/dsep4/env/nml_mc
#   noopal  = the same with the OPAL scaling off (m15_code_diff_test/dsep4_noopal)
#   noov    = full physics but ALPHAC = 0 (var.3xxxx)
X=/dartfs-hpc/scratch/f007058/emul_W14/opacity_overshoot_6791_test
SETS=($(cat $X/sets.txt)); MASSES=(1000 1100 1200)
i=$SLURM_ARRAY_TASK_ID; v=$((i / 9)); k=$((i % 9)); s=${SETS[$((k / 3))]}; m=${MASSES[$((k % 3))]}
case $v in
  0) export PROG=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/dsep4_blouin/bin STOREBASE=$X/tracks_full ;;
  1) export PROG=/dartfs-hpc/scratch/f007058/emul_W14/m15_code_diff_test/dsep4_noopal/bin STOREBASE=$X/tracks_noopal ;;
  2) export PROG=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/dsep4_blouin/bin STOREBASE=$X/tracks_noov; s=3${s:1} ;;
esac
export NML=/dartfs-hpc/scratch/f007058/M15/dsep4/env/nml_mc VARDIR=$X/var DSEP_TIMEOUT=9000
echo "case $i: variant $v $PROG set $s mass $m $(date)"
bash /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/run_one.sh $s T $m
echo "exit $? $(date)"
