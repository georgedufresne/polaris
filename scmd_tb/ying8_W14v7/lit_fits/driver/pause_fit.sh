#!/bin/bash
# Pause one fit's grid workers NOW (2026-12-26; user: "pause the leftover ones: M15_W8 that way we can run NGC5053_VCBOX99
# faster"). Unlike drain_fit.sh (which waits for each worker to start a new unit), this cancels every running worker at once
# and loses the units in progress (they go back to "todo"; the fit's driver redoes them when the planner gives the fit CPUs).
#   pause_fit.sh FIT JOBNAME      e.g. pause_fit.sh M15_W8 lm15w8_g
# Steps: 1) hold the fit's arrays (pending tasks only), so Slurm cannot start replacements; the planner keeps them held while
# higher-ranked arrays use the CPUs and releases them later (that is the "resume"). 2) note each running worker's open claim
# (claims/<key>/owner = per-task job id; no units/<run>/<key>.ks.csv yet). 3) cancel by "arrayid_taskid" (squeue %i) only,
# never a bare id (an array's last task carries the array's own id). 4) once the task is gone, delete its open claim, so the
# unit returns to "todo"; a .ks.csv written in the last 2 minutes must end in a newline (a cut write is moved aside).
set -u
FIT=$1; JOB=$2
F=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/$FIT
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/driver
[ -d $F/claims ] || { echo "no claims dir in $F"; exit 1; }
log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
log "pause $FIT ($JOB): start (pid $$)"
for arr in $(squeue -u f007058 -h -n $JOB -o "%F" | sort -u); do scontrol hold $arr > /dev/null 2>&1; done
map=$(squeue -u f007058 -h -n $JOB -t R -o "%A %i")
declare -A CL
for d in $(find $F/claims -mindepth 1 -maxdepth 1 -type d 2>/dev/null); do
    key=$(basename $d); r=${key%%_*}
    [ -e $F/units/$r/$key.ks.csv ] && continue
    [ -s $d/owner ] || continue
    own=$(awk '{print $1}' $d/owner); CL[${own%%_*}]+="$key "
done
tids=""; nc=0
while read -r jid tid; do
    [ -n "$tid" ] || continue
    case "$tid" in *_[0-9]*) ;; *) log "pause $FIT: skip $tid (not arrayid_taskid)"; continue ;; esac
    scancel "$tid" && { tids+="$tid "; nc=$((nc + 1)); }
done <<< "$map"
log "pause $FIT: cancelled $nc running workers"
for i in $(seq 1 60); do
    left=0; for t in $tids; do squeue -h -j "$t" -t R,CG 2>/dev/null | grep -q . && left=$((left + 1)); done
    [ $left -eq 0 ] && break; sleep 5
done
[ $left -gt 0 ] && log "pause $FIT: $left workers still running or completing after 5 min; their claims are kept"
nr=0; nbad=0
while read -r jid tid; do
    [ -n "$tid" ] || continue
    squeue -h -j "$tid" -t R,CG 2>/dev/null | grep -q . && continue
    for key in ${CL[$jid]:-}; do
        r=${key%%_*}; d=$F/claims/$key; k=$F/units/$r/$key.ks.csv
        [ "$(awk '{print $1}' $d/owner 2>/dev/null)" = "$jid" ] || [ "$(awk '{print $1}' $d/owner 2>/dev/null | cut -d_ -f1)" = "$jid" ] || continue
        if [ -e $k ]; then
            if [ -n "$(find $k -mmin -2)" ] && [ "$(tail -c1 $k | od -An -c | tr -d ' ')" != '\n' ]; then
                mv $k $k.cut_$(date +%s); nbad=$((nbad + 1))
            else continue; fi
        fi
        rm -rf "$d"; nr=$((nr + 1))
    done
done <<< "$map"
log "pause $FIT ($JOB): end, $nc workers cancelled, $nr open claims released, $nbad cut outputs moved aside; arrays held"
