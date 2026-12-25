#!/bin/bash
# 2026-12-25 (user: "try your hardest"): rescoring tests 6 (region-split KS) and 7 (mass-function slope as a nuisance),
# compare/rescore/rescore.py, for each fit as soon as its strict posterior and bootstrap exist: cells -> held arrays
# registered with the CPU planner (boot 24 tasks + score 240 tasks; M30_W8 as lm30rs_* = after M30 H8 and before M15 W8,
# the others as lh_rs* = test class) -> summary into driver.log ("rescore <fit>"). Up to 3 rounds per fit (restartable).
# Start: setsid nohup krenew -K 30 -- bash run_rescore.sh FIT [FIT ...] > rescore.out 2>&1 < /dev/null &
set -u
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/driver
H=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/compare/rescore
F=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
echo $$ > $D/rescore.pid
log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
mkdir -p $H/logs
todo="$*"
log "=== rescore start (pid $$): $todo"
counts() {   # FIT -> "pairs_scored pairs_total boots"
    $PY - "$1" <<'PYEOF'
import glob, sys, pandas as pd
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/compare/rescore/" + sys.argv[1]
s = glob.glob(f"{H}/score_*.csv"); b = glob.glob(f"{H}/boot_*.csv")
p = pd.concat([pd.read_csv(f, usecols=["simulation_id", "age_gyr"]) for f in s]).drop_duplicates().shape[0] if s else 0
t = pd.read_csv(f"{H}/cells.csv", usecols=["simulation_id", "age_gyr"]).drop_duplicates().shape[0]
n = pd.concat([pd.read_csv(f, usecols=["bootstrap_number"]) for f in b]).bootstrap_number.nunique() if b else 0
print(p, t, n)
PYEOF
}
one() {   # FIT
    local fit=$1 V=$F/${1}_refined name round j1 j2 p t n
    if [ $fit = M30_W8 ]; then name=lm30rs; else name=lh_rs$(echo $fit | tr 'A-Z' 'a-z' | tr -cd 'a-z0-9' | cut -c1-8); fi
    [ -s $H/$fit/cells.csv ] || (cd $H && $PY rescore.py cells $fit 2>&1 | grep -v Warn >> $D/driver.log)
    for round in 1 2 3; do
        read -r p t n <<< "$(counts $fit)"
        [ "$p" -ge "$t" ] && [ "$n" -ge 1000 ] && break
        j1=$(cd $H && sbatch --parsable --hold --account=physics --array=0-23%1 --job-name=${name}_b --export=ALL,FIT=$fit,MODE=boot,NT=24 \
             --output=$H/logs/${fit}_boot_%A_%a.out rescore.batch) && echo "$j1 physics 1 24" >> $D/active.txt
        j2=$(cd $H && sbatch --parsable --hold --account=physics --array=0-239%1 --job-name=${name}_s --export=ALL,FIT=$fit,MODE=score,NT=240 \
             --output=$H/logs/${fit}_score_%A_%a.out rescore.batch) && echo "$j2 physics 1 240" >> $D/active.txt
        log "rescore $fit: round $round, boot $j1, score $j2 ($p of $t pairs, $n null draws before)"
        sleep 120
        while squeue -h -u f007058 -n ${name}_b,${name}_s 2>/dev/null | grep -q .; do sleep 120; done
    done
    read -r p t n <<< "$(counts $fit)"
    log "rescore $fit: $p of $t (set, age) pairs, $n null draws"
    (cd $H && $PY rescore.py summary $fit > $H/logs/summary_$fit.out 2>&1) || log "rescore $fit: summary FAILED (logs/summary_$fit.out)"
    [ -s $H/rescore_$fit.txt ] && sed 's/^/  /' $H/rescore_$fit.txt >> $D/driver.log
}
while [ -n "$todo" ]; do
    left=""
    for f in $todo; do
        V=$F/${f}_refined
        if [ -s $V/posterior_strict/posterior_summary.csv ] && [ -s $V/bootstrap_summary.json ] && [ -s $V/bootstrap_2d_ks_results.csv ]; then
            one $f
        else
            left="$left $f"
        fi
    done
    todo=$(echo $left)
    [ -n "$todo" ] && sleep 900
done
log "=== rescore end"
