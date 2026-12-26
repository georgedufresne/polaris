#!/bin/bash
# Drain N grid workers of one fit with almost no lost work (2026-12-25; general version of drain_m15.sh).
#   drain_fit.sh FIT JOBNAME N      e.g. drain_fit.sh M15_W8 lm15w8_g 240   (stops after N workers, or after 3 h)
# Grid workers keep claiming units for up to 23 h, so they never hand CPUs back. This waits for a worker to START a new
# unit (claim dir under 2 min old, no output yet), cancels that worker and deletes exactly that claim, so the unit goes
# back to "todo" (at most ~2 min of work lost per worker); the fit's driver takes the units back later. The CPU planner
# gives the freed CPUs to the highest-ranked arrays.
# Safety: cancels by "arrayid_taskid" (squeue %i) only, never a bare id (an array's last task carries the array's own id;
# a bare scancel on it killed a whole array on 12-25). If the worker's array still has pending tasks, its ArrayTaskThrottle
# is lowered to (running - 1) first, or the array is held when that would be 0 (Slurm reads throttle 0 as "no limit"),
# so Slurm cannot start a replacement before the planner's next pass.
set -u
FIT=$1; JOB=$2; N=${3:-200}
F=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/$FIT
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/driver
[ -d $F/claims ] || { echo "no claims dir in $F"; exit 1; }
log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
n=0; t0=$(date +%s)
log "drain $FIT ($JOB): start (pid $$), target $N workers"
while [ $n -lt $N ] && [ $(( $(date +%s) - t0 )) -lt 10800 ]; do
    map=$(squeue -u f007058 -h -n $JOB -t R -o "%A %i")      # per-task job id -> arrayid_taskid
    [ -n "$map" ] || { sleep 45; continue; }
    run=" $(echo "$map" | awk '{print $1}' | tr '\n' ' ') "
    for d in $(find $F/claims -mindepth 1 -maxdepth 1 -type d -mmin -2 2>/dev/null); do
        [ $n -ge $N ] && break
        key=$(basename $d); r=${key%%_*}
        [ -e $F/units/$r/$key.ks.csv ] && continue
        [ -s $d/owner ] || continue
        [ -e $d/error ] && continue
        own=$(awk '{print $1}' $d/owner); jid=${own%%_*}
        case "$run" in *" $jid "*) ;; *) continue ;; esac
        tid=$(echo "$map" | awk -v j=$jid '$1 == j {print $2}')
        case "$tid" in *_[0-9]*) ;; *) continue ;; esac                # never a bare id (could be a whole array)
        arr=${tid%%_*}
        npd=$(squeue -h -r -j $arr -t PD 2>/dev/null | wc -l)
        if [ $npd -gt 0 ]; then
            nr=$(squeue -h -r -j $arr -t R 2>/dev/null | wc -l)
            if [ $((nr - 1)) -ge 1 ]; then scontrol update JobId=$arr ArrayTaskThrottle=$((nr - 1)) > /dev/null 2>&1
            else scontrol hold $arr > /dev/null 2>&1; fi
        fi
        scancel "$tid"
        for i in $(seq 1 30); do squeue -h -j "$tid" -t R,CG 2>/dev/null | grep -q . || break; sleep 2; done
        if squeue -h -j "$tid" -t R,CG 2>/dev/null | grep -q .; then log "drain $FIT: $tid still running after 60 s; claim $key left"; continue; fi
        if [ ! -e $F/units/$r/$key.ks.csv ] && [ "$(awk '{print $1}' $d/owner 2>/dev/null)" = "$own" ]; then
            rm -rf "$d"; n=$((n + 1)); log "drain $FIT: $n/$N cancelled $tid, released $key"
        fi
    done
    sleep 45
done
log "drain $FIT ($JOB): end, $n workers drained"
