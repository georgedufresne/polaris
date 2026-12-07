#!/bin/bash
#SBATCH --job-name=ying8_test
#SBATCH --account=free
#SBATCH --array=0-5
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:40:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/logs/test_unit_%A_%a.out
A=("NGC6362 10001" "M30 20001" "M55 20002" "NGC4147 10014" "NGC5053 10001" "NGC5466 10002")
export OMP_NUM_THREADS=1
cd /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits && /dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python test_unit.py ${A[$SLURM_ARRAY_TASK_ID]} 12.0 2>&1 | grep -v Warn
