#!/bin/bash
#SBATCH --job-name=m15_z1
#SBATCH --account=physics
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --array=0-9
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/feh_conversion_test/logs/gen_%A_%a.out
# feh_conversion_test (2026-12-06): W v7 M15 isochrones for 10 runs of the 1000-set fit WITHOUT the [Fe/H] conversion
# (--z-factor 1.0: W gets the var-file [Fe/H] as is), to compare with the production isochrones (z-factor 1.121).
F=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/feh_conversion_test
export OMP_NUM_THREADS=4
R=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" $F/runs.txt)
/dartfs-hpc/rc/home/8/f007058/.conda/envs/fidanka-env/bin/python /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/gen_gc_iso.py \
  --cluster m15w1000 --z-factor 1.0 --outdir $F/iso_z1 $R
echo "done $R $(date '+%F %T')"
