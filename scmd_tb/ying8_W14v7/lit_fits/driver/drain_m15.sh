#!/bin/bash
# Drain N M15_W8 grid workers with almost no lost work (2026-12-25). On 12-25 the M15_W8 grid workers (rank below M30_H8)
# took 259 of the 272 CPUs during the tail of M30_H8's grid, leaving M30_H8's refinement 13 CPUs (~22 h). Grid workers
# keep claiming units for 23 h, so they never hand CPUs back. This script waits for a worker to START a new unit (claim
# dir under 2 min old, no output yet), cancels that worker and deletes exactly that claim, so the unit goes back to "todo"
# and at most ~2 min of work is lost per worker. The driver (run_v8all.sh, stall_wait) keeps M15_W8 going: todo stays
# > 0 and its remaining/pending workers (and a resubmission round, if all are gone) take the units back later; the CPU
# planner gives the freed CPUs to the higher-ranked arrays (M30_H8 refine, then the M30 rescoring tests).
# 2026-12-25 BUG (fixed below): the first version ran "scancel <per-task job id>"; an array's LAST task carries the array's
# own id (11505070_239 had job id 11505070), so that scancel cancelled the whole array (210 workers mid-unit, ~139 CPU-h of
# M15 grid work lost; their 210 stale claims released by hand). Now it cancels by "arrayid_taskid" (squeue %i) only.
#   drain_m15.sh N        (stops after N workers, or after 3 h)
N=${1:-200}
F=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/M15_W8
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/driver
log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
n=0; t0=$(date +%s)
log "drain M15_W8: start (pid $$), target $N workers"
while [ $n -lt $N ] && [ $(( $(date +%s) - t0 )) -lt 10800 ]; do
    map=$(squeue -u f007058 -h -n lm15w8_g -t R -o "%A %i")      # per-task job id -> arrayid_taskid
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
        scancel "$tid"
        for i in $(seq 1 30); do squeue -h -j "$tid" -t R,CG 2>/dev/null | grep -q . || break; sleep 2; done
        if squeue -h -j "$tid" -t R,CG 2>/dev/null | grep -q .; then log "drain M15_W8: $jid still running after 60 s; claim $key left"; continue; fi
        if [ ! -e $F/units/$r/$key.ks.csv ] && [ "$(awk '{print $1}' $d/owner 2>/dev/null)" = "$own" ]; then
            rm -rf "$d"; n=$((n + 1)); log "drain M15_W8: $n/$N cancelled $own, released $key"
        fi
    done
    sleep 45
done
log "drain M15_W8: end, $n workers drained"
