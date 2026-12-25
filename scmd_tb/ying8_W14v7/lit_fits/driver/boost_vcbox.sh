#!/bin/bash
# 2026-12-25 (user: "Let's use the other 240 until m30 vcbox finishes ... 250 on the free account we might as well use all
# of this that we can for this test"): extra M30_VCBOX workers, so the fit can use the planner's temporary boost (physics
# 480 / free 250 for lm30vc* arrays only, while run_vcbox.sh is alive and M30_VCBOX has no posterior; throttle_plan.py).
#   grid: a second physics array (240; with the driver's 240 = 480) -- submitted 17:46 (11524768);
#   refinement: an extra physics array (240) once the driver's refinement workers (lm30vcbox_r) are queued.
# Free stays at 32: the free account caps every user at 32 CPUs (sacctmgr: free|f007058 GrpTRES cpu=32); the extra free
# grid array (11524769) could never start and was cancelled. Restarted 17:5x without the grid step.
# Same scripts, names and environment as run_vcbox.sh's workers(); claim-based workers, so any number share the run list.
# Registered in active.txt (held; the planner releases them). The bootstrap (fixed 272-task split) is not boosted.
# Start: setsid nohup krenew -K 30 -- bash boost_vcbox.sh > boost_vcbox.out 2>&1 < /dev/null &
set -u
L=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits
D=$L/driver; O=$L/fits/M30_VCBOX; K=/dartfs-hpc/scratch/f007058/scmd_tb/ks_refine
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export SCMD_PYTHON=$PY HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1 TUC_AGE_LIMITS=$O/age_limits.json
log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
alive() { kill -0 "$(cat $D/vcbox.pid 2>/dev/null)" 2>/dev/null; }
done_fit() { [ -s $L/fits/M30_VCBOX_refined/posterior_strict/posterior_summary.csv ]; }
submit() {   # ACCOUNT NTASKS sbatch-args... -> held array registered with the planner
    local acct=$1 n=$2 j; shift 2
    j=$(sbatch --parsable --hold --account=$acct --array=0-$((n - 1))%1 "$@") || return 1
    echo "$j $acct 1 $n" >> $D/active.txt; echo $j
}
echo $$ > $D/boost_vcbox.pid
until squeue -h -u f007058 -n lm30vcbox_r | grep -q .; do
    alive || { log "VC BOX boost: driver gone before refinement; stop"; exit 0; }
    done_fit && exit 0
    [ -s $O/combined_2d_ks_results_refined.csv ] && exit 0
    sleep 60
done
r1=$(submit physics 240 --export=ALL --job-name=lm30vcbox_r --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $O/age_limits.json)
log "VC BOX boost: extra refinement workers $r1 (physics 240)"
