#!/bin/bash
# 2026-12-27 (user: "go up to 480 for these 3 clusters"): extra workers for the three *_VCBOX99 fits of run_box99x3.sh (as
# boost_n5053box99.sh, one loop per fit): a second physics grid array (240) once a fit's grid workers (<J>_g) are queued, and a
# second physics refinement array (240) once its refinement workers (<J>_r) are queued. The planner caps each fit at
# 480 / (fits still running) physics CPUs over all its arrays, so these only let one fit reach 480 once the others are done.
# Same scripts, names and environment as the driver's workers(); claim-based, so any number share the run list; the driver's
# end-of-stage "scancel -n" also ends them. Registered in active.txt (held; the planner releases them). Bootstrap not boosted.
# Start: setsid nohup krenew -K 30 -- bash boost_box99x3.sh > boost_box99x3.out 2>&1 < /dev/null &
set -u
L=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits
D=$L/driver; K=/dartfs-hpc/scratch/f007058/scmd_tb/ks_refine
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export SCMD_PYTHON=$PY HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1
log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
alive() { kill -0 "$(cat $D/box99x3.pid 2>/dev/null)" 2>/dev/null; }
submit() {   # ACCOUNT NTASKS sbatch-args... -> held array registered with the planner
    local acct=$1 n=$2 j; shift 2
    j=$(sbatch --parsable --hold --account=$acct --array=0-$((n - 1))%1 "$@") || return 1
    echo "$j $acct 1 $n" >> $D/active.txt; echo $j
}
boost_one() {   # FIT JOBPREFIX
    local F=$1 J=$2 O=$L/fits/$1 g1 r1
    export TUC_AGE_LIMITS=$O/age_limits.json
    local done_f=$L/fits/${F}_refined/posterior_strict/posterior_summary.csv
    until squeue -h -u f007058 -n ${J}_g | grep -q .; do
        alive || { log "BOX99x3 boost $F: driver gone before the grid; stop"; return 0; }
        [ -s $done_f ] && return 0
        [ -s $O/combined_2d_ks_results.csv ] && break
        sleep 60
    done
    if [ ! -s $O/combined_2d_ks_results.csv ] && [ -s $O/runs.txt ]; then
        g1=$(cd $O/code && submit physics 240 --job-name=${J}_g --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
        log "BOX99x3 boost $F: extra grid workers $g1 (physics 240)"
    fi
    until squeue -h -u f007058 -n ${J}_r | grep -q .; do
        alive || { log "BOX99x3 boost $F: driver gone before refinement; stop"; return 0; }
        [ -s $done_f ] && return 0
        [ -s $O/combined_2d_ks_results_refined.csv ] && return 0
        sleep 60
    done
    r1=$(submit physics 240 --export=ALL --job-name=${J}_r --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $O/age_limits.json)
    log "BOX99x3 boost $F: extra refinement workers $r1 (physics 240)"
}
echo $$ > $D/boost_box99x3.pid
sleep 120
boost_one NGC4147_VCBOX99 lngc4147vc &
boost_one M55A_VCBOX99 lm55avcbox &
boost_one M15_VCBOX99 lm15vcbox9 &
wait
