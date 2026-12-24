#!/bin/bash
# 2026-12-23 (user: "can you do M30_W8 995 of 1,000 this again but use 99? Do it after the posterior is done from the
# bootstrap"): waits for M30_W8's bootstrap and strict posterior, then runs compare/emu_h8/q99_w8full.py (re-score the
# 5 best cells per set and age with the 99th percentile; 1000-draw null with q95 and q99 at the fit's bootstrap cell)
# as one held array registered with the CPU planner (lm30w8_q99, M30 W8 rank), then the summary. driver.log: "q99 W8".
# Start: setsid nohup krenew -K 30 -- bash run_q99w8.sh > q99w8.out 2>&1 < /dev/null &
set -u
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/driver
H=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/compare/emu_h8
V=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/M30_W8_refined
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
N=$(wc -l < $H/q99_w8full_tasks.txt)
echo $$ > $D/q99w8.pid
log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
mkdir -p $H/logs $H/q99_w8full
log "=== q99 W8 start (pid $$): waiting for the M30_W8 bootstrap and strict posterior"
until [ -s $V/posterior_strict/posterior_summary.csv ] && [ -s $V/bootstrap_summary.json ] && [ -s $V/bootstrap_2d_ks_results.csv ]; do sleep 300; done
log "q99 W8: M30_W8 posterior found; bootstrap cell $(tr -d '\n ' < $V/bootstrap_summary.json | cut -c1-200)"
complete() {   # prints "pairs boots"
    $PY - <<PYEOF
import glob, pandas as pd
s = glob.glob("$H/q99_w8full/score_M30_W8_*.csv"); b = glob.glob("$H/q99_w8full/boot_M30_W8_*.csv")
p = pd.concat([pd.read_csv(f, usecols=["simulation_id", "age_gyr"]) for f in s]).drop_duplicates().shape[0] if s else 0
n = pd.concat([pd.read_csv(f) for f in b]).bootstrap_number.nunique() if b else 0
print(p, n)
PYEOF
}
for round in 1 2 3; do
    j=$(cd $H && sbatch --parsable --hold --account=physics --array=0-$((N - 1))%1 q99_w8full.batch) || { log "q99 W8: sbatch failed"; exit 1; }
    echo "$j physics 1 $N" >> $D/active.txt
    log "q99 W8: round $round, array $j ($N tasks)"
    while squeue -h -u f007058 -n lm30w8_q99 2>/dev/null | grep -q .; do sleep 120; done
    read -r pairs boots <<< "$(complete)"
    log "q99 W8: round $round done: $pairs of 90545 (set, age) pairs scored, $boots of 1000 null draws"
    [ "$pairs" -ge 90545 ] && [ "$boots" -ge 1000 ] && break
done
(cd $H && $PY q99_w8full.py summary > $H/logs/q99_w8full_summary.out 2>&1) || log "q99 W8: summary FAILED (logs/q99_w8full_summary.out)"
[ -s $H/q99_w8full.txt ] && sed 's/^/  /' $H/q99_w8full.txt >> $D/driver.log
log "=== q99 W8 end"
