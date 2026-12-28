#!/bin/bash
# 2026-12-27 (user: "can we test m30 can we try to do the generates 4,000,000 synthetic stars...... and then let's see what
# the posterior looks like? with the bootstrap there will have to be one side that is normal amount of observed. then one
# side the 4mil"): M30_VCBOX99 rescored with ~4M-star sCMDs, Martin's sample size (README.md here).
#   1. fit4m.py: every (set, age) of M30_VCBOX99, 4M sCMD at its best cell, lattice + fine (mu, E) search by shifting
#   2. boot4m.py: null, n_obs fake data vs a 4M model at the 4M fit's best cell, 10,000 realisations
#   3. post4m.py: strict posterior (and Martin's rule, with the cut) vs the n_obs fit, his file, his Table 7
# Normal CPU caps through the planner (job prefix lm30big4m = top rank, driver/throttle_plan.py). driver.log: "BIG4M".
# Start: setsid nohup krenew -K 30 -- bash run_big4m.sh > run_big4m.out 2>&1 < /dev/null &
set -u
L=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits
D=$L/driver
H=$L/big4m
FIT=$L/fits/M30_VCBOX99
OUT=$H/M30_VCBOX99_4M
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NB=10000; NBT=200; NFT=240
mkdir -p $OUT/logs
echo $$ > $H/big4m.pid
cd /dartfs-hpc || exit 1
log() { echo "$(date '+%F %T') BIG4M $*" >> $D/driver.log; echo "$(date '+%F %T') $*"; }
submit() {   # ACCOUNT NTASKS CPUS_PER_TASK sbatch-args... -> job id (held; the planner's daemon releases it)
    local acct=$1 n=$2 cpt=$3 j; shift 3
    j=$(sbatch --parsable --hold --account=$acct --array=0-$((n - 1))%1 "$@") || return 1
    echo "$j $acct $cpt $n" >> $D/active.txt
    echo $j
}
jobs_named() { squeue -h -u f007058 -n $1 2>/dev/null | grep -q .; }
fit_done() { $PY $H/fit4m.py $FIT $OUT status | awk '{gsub(",", ""); if ($2 == $4 && $2 > 0) ok = 1} END {exit !ok}'; }

log "start (pid $$): $FIT -> $OUT"
[ -s $OUT/centres.csv ] || $PY $H/fit4m.py $FIT $OUT centres

# ---------------------------------------------------------------- 1. fit
for round in 1 2 3; do
    fit_done && break
    $PY $H/fit4m.py $FIT $OUT status --release > /dev/null
    j=$(submit physics $NFT 1 --job-name=lm30big4m_f --mem=3G --time=04:00:00 --output=$OUT/logs/fit_%A_%a.out \
        --wrap "$PY $H/fit4m.py $FIT $OUT worker --max-hours 3.3") || { log "fit submit failed"; exit 1; }
    log "fit round $round: job $j ($NFT tasks)"
    while jobs_named lm30big4m_f; do
        sleep 60
        if fit_done; then
            scancel -u f007058 -t PENDING -n lm30big4m_f      # tasks that would start and find nothing to claim
        fi
    done
    log "fit round $round ended: $($PY $H/fit4m.py $FIT $OUT status)"
done
fit_done || { log "fit incomplete after 3 rounds; stopping"; exit 1; }

# ---------------------------------------------------------------- 2. null
$PY $H/boot4m.py $FIT $OUT cell >> $OUT/logs/cell.txt 2>&1 || { log "cell failed"; exit 1; }
log "null cell: $(tail -1 $OUT/logs/cell.txt)"
for round in 1 2 3; do
    miss=""
    for t in $(seq 0 $((NBT - 1))); do [ -s $OUT/boot/$(printf 'part_%05d.csv' $t) ] || miss+="$t,"; done
    [ -z "$miss" ] && break
    miss=${miss%,}
    n=$(echo $miss | tr ',' '\n' | wc -l)
    j=$(sbatch --parsable --hold --account=physics --array=$miss%1 --job-name=lm30big4m_b --mem=3G --time=01:30:00 \
        --output=$OUT/logs/boot_%A_%a.out --wrap "$PY $H/boot4m.py $FIT $OUT worker \$SLURM_ARRAY_TASK_ID $NBT $NB") \
        || { log "null submit failed"; exit 1; }
    echo "$j physics 1 $n" >> $D/active.txt
    log "null round $round: job $j ($n tasks)"
    while jobs_named lm30big4m_b; do sleep 60; done
done
$PY $H/boot4m.py $FIT $OUT collect $NB >> $OUT/logs/collect.txt 2>&1 || { log "collect failed"; exit 1; }
log "null: $(tail -1 $OUT/logs/collect.txt)"

# ---------------------------------------------------------------- 3. posterior
if [ -f $H/post4m.py ]; then
    $PY $H/post4m.py >> $OUT/logs/post.txt 2>&1 && log "posterior written: $H/m30_4m_posterior.txt" || log "post4m.py failed"
fi
# back up the code (never two pushes at once)
while ps -eo cmd | grep -v grep | grep -q push_code.sh; do sleep 30; done
HOME=/dartfs-hpc/rc/home/8/f007058 /dartfs-hpc/rc/lab/C/ChaboyerB/george/polaris/push_code.sh \
    "lit_fits/big4m: M30_VCBOX99 rescored with 4M-star sCMDs (fit, null, posterior)" >> $OUT/logs/push.txt 2>&1
log "done"
rm -f $H/big4m.pid
