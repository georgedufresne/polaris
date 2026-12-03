#!/bin/bash
#SBATCH --job-name=tsd4_dsee
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --array=0-1
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/logs/test_dsee_%A_%a.out
# Two grid failures (start-up SIGSEGV) rerun with START=dsee: 0 = set 30047 1.0 Msun, 1 = set 30047 2.6 Msun.
export HOME=/dartfs-hpc/scratch/f007058 LD_LIBRARY_PATH=
M=(1000 2600)
START=dsee DSEP_TIMEOUT=90m STOREBASE=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/validate/dsee /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/run_one.sh 30047 T ${M[$SLURM_ARRAY_TASK_ID]}
echo "exit $?"
