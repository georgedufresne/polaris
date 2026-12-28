#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=6:00:00
# Grid_v2 smoke test: one worker per row of logs/smoke_rowids.txt (ROW_LO = ROW_HI = that row)
export HOME=/dartfs-hpc/scratch/f007058
R=$(sed -n "$(( SLURM_ARRAY_TASK_ID + 1 ))p" /dartfs-hpc/scratch/f007058/Grid_v2/logs/smoke_rowids.txt)
ROW_LO=$R ROW_HI=$R MINLEFT_H=0 /dartfs-hpc/scratch/f007058/Grid_v2/code/worker.sh smoke$SLURM_ARRAY_TASK_ID $(( $(date +%s) + 6 * 3600 ))
