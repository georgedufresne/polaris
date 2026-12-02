#!/bin/bash
#SBATCH --job-name=tsd4_v19
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=03:00:00
#SBATCH --array=0-1
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/logs/validate_tip19_%A_%a.out
# The -1.9 stop: 0 = set 30000, 1.0 Msun (compare with validate/test/30000, the 1% stop); 1 = set 30047 (lowest [Fe/H]), 0.8 Msun.
export HOME=/dartfs-hpc/scratch/f007058 LD_LIBRARY_PATH=
case $SLURM_ARRAY_TASK_ID in
  0) STOREBASE=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/validate/tip19 /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/run_one.sh 30000 T 1000 ;;
  1) STOREBASE=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/validate/tip19 /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/run_one.sh 30047 T 800 ;;
esac
echo "exit $?"
