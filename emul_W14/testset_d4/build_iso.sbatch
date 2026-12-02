#!/bin/bash
#SBATCH --job-name=tsd4_iso
#SBATCH --account=physics
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/logs/iso_%A_%a.out
# One set's isochrones: build_iso.py <30000 + array index> (cubic, 1-14 Gyr in 0.1, pyeep 1.4, -j 4).
export HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1
cd /dartfs-hpc/scratch/f007058/emul_W14/testset_d4
/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python build_iso.py $((30000 + SLURM_ARRAY_TASK_ID)) -j 4
