#!/bin/bash
# One task of a hypothesis-test stage (lit_fits/hypo/jobs/<name>/job.json, submitted by lit_fits/driver/run_campaign.sh
# hypo_jobs). Env: TEST (T1|T5|T6|T8|PROD), STAGE (desc|boot|post), NT (tasks in the stage), TASK_OFFSET (driver).
# Task index = SLURM_ARRAY_TASK_ID + TASK_OFFSET; every task skips outputs that already exist (resubmission completes).
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1 HOME=/dartfs-hpc/scratch/f007058
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
C=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo/code
T=$(( ${SLURM_ARRAY_TASK_ID:-0} + ${TASK_OFFSET:-0} ))
echo "$TEST $STAGE task $T of $NT on $(hostname) start $(date '+%F %T')"
if [ "$T" -ge "$NT" ]; then echo "task $T >= NT $NT: nothing to do"; exit 0; fi
case $STAGE in
    desc|boot) "$PY" $C/hypo_rescore.py $STAGE $TEST $T $NT 2>&1 | grep -v Warn ;;
    post)      "$PY" $C/hypo_rescore.py post $TEST $T 2>&1 | grep -v Warn ;;
    *) echo "unknown STAGE $STAGE"; exit 1 ;;
esac
rc=${PIPESTATUS[0]}
echo "end $(date '+%F %T') rc $rc"
exit $rc
