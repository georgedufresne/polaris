#!/bin/bash
# 2026-12-26 (user: "we can go beyond 240 cpus in physics, use 480"): extra NGC5053_VCBOX99 workers (copy of boost_vcbox99.sh), so the fit can use the
# planner's boost (physics 480 for lngc5053vc* arrays while run_n5053box99.sh is alive and NGC5053_VCBOX99 has no posterior;
# throttle_plan.py). Free stays at 32 (the free account caps each user at 32 CPUs: GrpTRES cpu=32).
#   grid: a second physics array (240; with the driver's 240 = 480) once the driver's grid workers (lngc5053vc_g) are queued;
#   refinement: a second physics array (240) once the driver's refinement workers (lngc5053vc_r) are queued.
# Same scripts, names and environment as run_n5053box99.sh's workers(); claim-based workers, so any number share the run list,
# and the driver's end-of-stage "scancel -n" also ends these. Registered in active.txt (held; the planner releases them).
# The bootstrap (fixed 272-task split) is not boosted.
# Start: setsid nohup krenew -K 30 -- bash boost_n5053box99.sh > boost_n5053box99.out 2>&1 < /dev/null &
set -u
L=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits
D=$L/driver; O=$L/fits/NGC5053_VCBOX99; K=/dartfs-hpc/scratch/f007058/scmd_tb/ks_refine
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export SCMD_PYTHON=$PY HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1 TUC_AGE_LIMITS=$O/age_limits.json
log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
alive() { kill -0 "$(cat $D/n5053box99.pid 2>/dev/null)" 2>/dev/null; }
done_fit() { [ -s $L/fits/NGC5053_VCBOX99_refined/posterior_strict/posterior_summary.csv ]; }
submit() {   # ACCOUNT NTASKS sbatch-args... -> held array registered with the planner
    local acct=$1 n=$2 j; shift 2
    j=$(sbatch --parsable --hold --account=$acct --array=0-$((n - 1))%1 "$@") || return 1
    echo "$j $acct 1 $n" >> $D/active.txt; echo $j
}
echo $$ > $D/boost_n5053box99.pid
sleep 120
until squeue -h -u f007058 -n lngc5053vc_g | grep -q .; do
    alive || { log "N5053 BOX99 boost: driver gone before the grid; stop"; exit 0; }
    done_fit && exit 0
    [ -s $O/combined_2d_ks_results.csv ] && break
    sleep 60
done
if [ ! -s $O/combined_2d_ks_results.csv ] && [ -s $O/runs.txt ]; then
    g1=$(cd $O/code && submit physics 240 --job-name=lngc5053vc_g --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
    log "N5053 BOX99 boost: extra grid workers $g1 (physics 240)"
fi
until squeue -h -u f007058 -n lngc5053vc_r | grep -q .; do
    alive || { log "N5053 BOX99 boost: driver gone before refinement; stop"; exit 0; }
    done_fit && exit 0
    [ -s $O/combined_2d_ks_results_refined.csv ] && exit 0
    sleep 60
done
r1=$(submit physics 240 --export=ALL --job-name=lngc5053vc_r --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $O/age_limits.json)
log "N5053 BOX99 boost: extra refinement workers $r1 (physics 240)"
