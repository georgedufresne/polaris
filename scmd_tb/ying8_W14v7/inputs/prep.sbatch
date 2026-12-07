#!/bin/bash
#SBATCH --job-name=ying8_prep
#SBATCH --account=free
#SBATCH --array=0-7
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/logs/prep_%A_%a.out
# prep_cluster.py for the six clusters, plus the rule checks on M15 and 47 Tuc (tasks 6, 7)
H=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export OMP_NUM_THREADS=2
A=("M30 NGC7099.M30 NGC7099" "M55 NGC6809.M55 NGC6809" "NGC4147 NGC4147 NGC4147" "NGC5053 NGC5053 NGC5053"
   "NGC5466 NGC5466 NGC5466" "NGC6362 NGC6362 NGC6362" "--check-m15" "--check-47tuc")
cd $H && $PY prep_cluster.py ${A[$SLURM_ARRAY_TASK_ID]} 2>&1 | grep -v Warn
