#!/bin/bash
#SBATCH --job-name=tsd4_early
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --array=0-6
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/logs/early_%A_%a.out
# Rerun 7 grid tracks that stopped cleanly before the tip (validate/early_sample.txt), standard start, keeping DSEP's
# short output (short_m<mass>.txt) to read why they stopped.
export HOME=/dartfs-hpc/scratch/f007058 LD_LIBRARY_PATH=
read S M EEP < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/validate/early_sample.txt)
echo "set $S mass $M (grid track ended at EEP $EEP)"
DSEP_TIMEOUT=100m STOREBASE=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/validate/early /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/run_one.sh $S T $M
echo "exit $?"
