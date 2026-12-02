#!/bin/bash
#SBATCH --job-name=tsd4_trk
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=24:00:00
# testset_d4 track workers: sbatch --account=physics --array=0-239 worker.sbatch ; sbatch --account=free --array=0-31 worker.sbatch
export HOME=/dartfs-hpc/scratch/f007058 LD_LIBRARY_PATH=
DEADLINE=$(( $(date +%s) + 24 * 3600 - 300 ))
/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/worker.sh $SLURM_ARRAY_TASK_ID $DEADLINE
