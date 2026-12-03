#!/bin/bash
#SBATCH --job-name=tsd4_dbg
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/logs/debug_crash_%j.out
# The start-up crash with the debug binary: set 30047 ([Fe/H] -2.48), 1.0 Msun (fails in the grid).
export HOME=/dartfs-hpc/scratch/f007058 LD_LIBRARY_PATH=
PROG=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/dsep4_blouin/debug/bin STOREBASE=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/validate/debug /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/run_one.sh 30047 T 1000
echo "exit $?"
