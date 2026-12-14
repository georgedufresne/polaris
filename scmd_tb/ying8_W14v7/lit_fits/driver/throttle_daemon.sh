#!/bin/bash
# Standalone CPU daemon for the lit_fits campaign (2026-12-14). Replaces the throttle_daemon function inside
# run_campaign.sh, whose per-array rule deadlocked with two pending campaign arrays on one account. Every 60 s it asks
# throttle_plan.py for each live campaign array's allowed task count (submission-order budget under the caps 240 physics
# + 32 free, counted over all the user's jobs) and applies it: 0 -> scontrol hold, otherwise ArrayTaskThrottle + release.
# Start: setsid nohup krenew -K 30 -- bash throttle_daemon.sh > throttle_daemon.out 2>&1 < /dev/null &
# Stop: touch STOP (the same flag the driver uses at the end). PID in throttle_daemon.pid; log throttle.log.
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/driver
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
echo $$ > $D/throttle_daemon.pid
declare -A last
while [ ! -e $D/STOP ]; do
    while read -r jid allowed mr acct; do
        [ -n "${jid:-}" ] || continue
        if [ "$allowed" -lt 1 ]; then
            scontrol hold $jid > /dev/null 2>&1
        else
            scontrol update JobId=$jid ArrayTaskThrottle=$allowed > /dev/null 2>&1
            scontrol release $jid > /dev/null 2>&1
        fi
        if [ "${last[$jid]:-}" != "$allowed" ]; then
            last[$jid]=$allowed
            echo "$(date '+%F %T') plan $jid ($acct): $allowed tasks allowed, $mr running" >> $D/throttle.log
        fi
    done < <($PY $D/throttle_plan.py $D/active.txt 2>> $D/throttle_daemon.err)
    sleep 60
done
