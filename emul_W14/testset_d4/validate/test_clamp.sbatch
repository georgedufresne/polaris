#!/bin/bash
#SBATCH --job-name=tsd4_clmp
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --array=0-2
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/logs/test_clamp_%A_%a.out
# The jcore clamp, standard start: 0 = set 30047 1.0 Msun, 1 = set 30047 2.6 Msun (both start-up SIGSEGV in the grid);
# 2 = set 30000 1.0 Msun (ran in the grid; must be bit-identical to tracks/30000).
export HOME=/dartfs-hpc/scratch/f007058 LD_LIBRARY_PATH=
S=(30047 30047 30000); M=(1000 2600 1000)
DSEP_TIMEOUT=100m STOREBASE=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/validate/clamp /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/run_one.sh ${S[$SLURM_ARRAY_TASK_ID]} T ${M[$SLURM_ARRAY_TASK_ID]}
echo "exit $?"
