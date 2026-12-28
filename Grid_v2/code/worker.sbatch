#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=24:00:00
# Grid_v2 track workers (driver.sh submits them held as lgrid2_* arrays; the CPU planner, lit_fits/driver/throttle_plan.py,
# releases them: physics up to 480, free 32, while driver/PAUSE_FOR_GRID2 exists). Each job runs from its own snapshot of
# code/ (bash reads scripts as it goes, so editing a running script breaks it; 2026-12-28 smoke rows 311 and 34).
export HOME=/dartfs-hpc/scratch/f007058
G=/dartfs-hpc/scratch/f007058/Grid_v2
export CODE=$G/work/code_${SLURM_JOB_ID:-$$}
rm -rf $CODE; cp -r $G/code $CODE
DEADLINE=$(( $(date +%s) + ${HOURS:-24} * 3600 - 300 ))
bash $CODE/worker.sh ${POOL:-x}${SLURM_ARRAY_TASK_ID:-0} $DEADLINE
rc=$?
rm -rf $CODE
exit $rc
