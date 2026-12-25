#!/bin/bash
# 2026-12-24 (user: "bounds anything it can be in age, distance, and reddening ... work on all the globular clusters of
# ying"): runs compare/bounds/bounds_scan.py on each W ext + v8 fit (and the H M30 fit) once its bootstrap null and strict
# posterior exist; output compare/bounds/bounds_<FIT>.txt, a line per fit in driver.log ("bounds").
# Start: setsid nohup krenew -K 30 -- bash run_bounds.sh > bounds.out 2>&1 < /dev/null &
set -u
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/driver
B=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/compare/bounds
F=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
echo $$ > $D/bounds.pid
log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
todo="M55A_W8 NGC5053_W8 NGC4147_W8 NGC5466_W8 NGC6362_W8 47Tuc_W8 M30_H8 M15_W8"
log "=== bounds scans start (pid $$): $todo"
while [ -n "$todo" ]; do
    left=""
    for f in $todo; do
        V=$F/${f}_refined
        if [ -s $V/posterior_strict/posterior_summary.csv ] && [ -s $V/bootstrap_2d_ks_results.csv ]; then
            (cd $B && nice $PY bounds_scan.py $f > /dev/null 2>> $B/bounds_scan.err) && log "bounds $f: $(grep -m1 'ceiling 15.0' $B/bounds_$f.txt | sed 's/^ *//')" || log "bounds $f FAILED (bounds_scan.err)"
        else
            left="$left $f"
        fi
    done
    todo=$(echo $left)
    [ -n "$todo" ] && sleep 900
done
log "=== bounds scans end"
