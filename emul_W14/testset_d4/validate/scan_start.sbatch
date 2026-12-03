#!/bin/bash
#SBATCH --job-name=tsd4_scan
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:40:00
#SBATCH --array=0-31
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/logs/scan_%A_%a.out
# Pre-MS start-point scan for two start-up failures of set 30047 ([Fe/H] -2.48): masses 1.0 and 2.6 Msun x
# log Teff {3.62, 3.66, 3.70, 3.74} x log L {1.6, 2.0, 2.4, 2.8}; 20 min per run (only start-up and early evolution matter).
export HOME=/dartfs-hpc/scratch/f007058 LD_LIBRARY_PATH=
i=$SLURM_ARRAY_TASK_ID
M=(1000 2600); T=(3.62 3.66 3.70 3.74); L=(1.6 2.0 2.4 2.8)
m=${M[$((i / 16))]}; t=${T[$(((i % 16) / 4))]}; l=${L[$((i % 4))]}
echo "scan: mass $m teff $t lum $l"
START=custom TEFF0=$t LUM0=$l DSEP_TIMEOUT=20m STOREBASE=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/validate/scan/${m}_${t}_${l} /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/run_one.sh 30047 T $m
echo "exit $?"
