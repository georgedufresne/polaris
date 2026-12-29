#!/bin/bash
# Grid_v2 driver (2026-12-28; user: "let's run it with mc mode dsep4 ... use all the 480 cpus and the free ones i can use and
# anything else u think i can use ... just pause everything else i have running atm").
#   driver.sh pilot   rows 0-511 (the first 2^9 Sobol points), then stops: check with code/status.py --hi 511
#   driver.sh full    all 524,288 rows
# Workers (code/worker.sbatch) are submitted held and registered in lit_fits/driver/active.txt; the CPU planner
# (throttle_plan.py) releases them: lgrid2_p physics up to 480, lgrid2_f free 32, while driver/PAUSE_FOR_GRID2 exists
# (every other campaign array is held at 0). full also keeps GPUN workers (default 500) on gpu_preempt (open to all
# accounts, 8 h limit, requeued when a GPU owner needs the node; outside the CPU caps, as the planner treats GPU
# partitions). A new array is submitted when the last one has no pending task left, while rows are left; stale claims are released hourly.
# Log: logs/driver.log (and lit_fits/driver/driver.log, tag GRID2). PID: logs/driver.pid. Stop: touch logs/STOP.
set -u
G=/dartfs-hpc/scratch/f007058/Grid_v2
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/driver
PY=$G/env/py
PHASE=${1:-pilot}
if [ "$PHASE" = pilot ]; then HI=511; NP=480; NF=32; NG=0; PROBE=careful_c370; NAMES="lgrid2_p lgrid2_f lgrid2_g"
else PROBE=""; HI=524287; NP=480; NF=32; NG=${GPUN:-0}; NAMES="lgrid2_fp lgrid2_ff lgrid2_fg"; fi
read -r NMP NMF NMG <<< "$NAMES"
# physics has an account-wide cap of 480 CPUs (sacctmgr GrpTRES cpu=480, all partitions) and free 32 per user, so
# gpu_preempt workers under physics add nothing unless Slurm exempts that partition (GPUN, default 0)
echo $$ > $G/logs/driver.pid
cd $G || exit 1
log() { echo "$(date '+%F %T') $*" >> $G/logs/driver.log; echo "$(date '+%F %T') GRID2 $*" >> $D/driver.log; }
queued() { squeue -h -u f007058 -n $1 2>/dev/null | grep -q .; }
# 2026-12-28 03:40: resubmit when an array has no PENDING task left (held or throttled tasks count as pending), not only
# when it has left the queue: an array has as many tasks as slots, so once all had started, every slot freed by a finished
# task stayed empty until the array's slowest task ended (up to hours). At most one submission per name per 20 min.
declare -A LASTSUB
need() { local np; np=$(squeue -h -u f007058 -n $1 -t PD -r -o %i 2>/dev/null | wc -l)
         [ "$np" -eq 0 ] && [ $(( $(date +%s) - ${LASTSUB[$1]:-0} )) -ge 1200 ]; }
left() { $PY -c "
import glob; n=sum(1 for f in glob.glob('$G/status/*/*.txt') if int(f.split('/')[-1][:-4]) <= $HI); print($HI + 1 - n)"; }
declare -A NSUB
# gpu_preempt nodes with 2 threads per core give each 1-CPU task a whole core (2 CPUs against the 480-CPU physics cap,
# 46 of 94 tasks on 2026-12-28 21:00); DSEP is single-threaded, so leave them out
GPU_EXCLUDE=${GPU_EXCLUDE:-a02,gv01,p02,p03,p04,turing01}
submit() {   # NAME ACCOUNT NTASKS HOURS MINLEFT_H [extra sbatch args]
    local name=$1 acct=$2 n=$3 h=$4 ml=$5 j
    NSUB[$name]=$(( ${NSUB[$name]:-0} + 1 ))
    LASTSUB[$name]=$(date +%s)
    if [ "$PHASE" = pilot ] && [ ${NSUB[$name]} -gt 3 ]; then log "pilot: $name submitted 3 times, not again"; return 0; fi
    j=$(sbatch --parsable --hold --account=$acct --array=0-$((n - 1))%1 --job-name=$name --time=$h:00:00 \
        --output=$G/logs/slurm/%x_%A_%a.out --export=ALL,POOL=${name#lgrid2_},HOURS=$h,ROW_HI=$HI,MINLEFT_H=$ml,PROBE=$PROBE \
        "${@:6}" $G/code/worker.sbatch) || { log "submit $name failed"; return 1; }
    echo "$j $acct 1 $n" >> $D/active.txt
    log "submitted $name: job $j, $n tasks on $acct, ${h} h"
}
mkdir -p logs/slurm
log "start $PHASE (pid $$): rows 0-$HI; physics $NP, free $NF, gpu_preempt $NG"
last_rel=0
while [ ! -e $G/logs/STOP ]; do
    L=$(left)
    [ "$L" -le 0 ] && break
    if need $NMP; then submit $NMP physics $NP 24 4; fi
    if need $NMF; then submit $NMF free $NF 24 4; fi
    if [ $NG -gt 0 ] && need $NMG; then submit $NMG physics $NG 8 1.5 --partition=gpu_preempt --requeue --exclude=$GPU_EXCLUDE; fi
    # reaper: a task whose worker has ended ("finished" / "stopping") but is still RUNNING 10 min later is stuck in the
    # Slurm spank-auks exit hang (2026-12-27: tasks stayed RUNNING to their time limit); cancel it by arrayid_taskid
    for t in $(squeue -h -u f007058 -t R -o "%j %i" | awk -v a="$NMP" -v b="$NMF" -v c="$NMG" '$1==a||$1==b||$1==c {print $1"_"$2}'); do
        nm=${t%%_[0-9]*}; id=${t#${nm}_}; o=$G/logs/slurm/${nm}_${id}.out
        case "$id" in *_[0-9]*) ;; *) continue ;; esac
        if [ -f $o ] && grep -q -E "worker .* (finished|stopping)" $o && [ -n "$(find $o -mmin +10)" ]; then
            scancel $id && log "reaper: cancelled $id (worker ended >10 min ago, task still running)"
        fi
    done
    if [ $(( $(date +%s) - last_rel )) -ge 3600 ]; then
        $PY code/status.py --hi $HI --release > logs/status.txt 2>&1; last_rel=$(date +%s)
        $PY code/clean_work.py >> logs/clean_work.log 2>&1
        $PY code/health.py > logs/health.txt 2>&1
        log "rows left $L; $(grep -m1 'track end' logs/status.txt)"
    fi
    sleep 300
    # pilot: once every row has been claimed and the workers are gone, release stale claims and go round again
    if [ "$PHASE" = pilot ] && ! queued $NMP && ! queued $NMF; then
        $PY code/status.py --hi $HI --release > logs/status.txt 2>&1
    fi
done
for n in $NAMES; do scancel -u f007058 -n $n -t PENDING 2>/dev/null; done
$PY code/status.py --hi $HI > logs/status_$PHASE.txt 2>&1
log "end $PHASE: $(head -3 logs/status_$PHASE.txt | tr '\n' ' ')"
rm -f $G/logs/driver.pid
