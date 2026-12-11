#!/bin/bash
# Logout-proof driver for the literature distance/reddening box research and the literature-age table (2026-12-10).
# Same design as ../../audit/driver/run_audit.sh: each agent is a headless `claude -p` run (Opus 5.5, effort high);
# an agent that stops early is resumed in its own session; a usage-limit stop waits for the reset time, then resumes.
# At most GMAX agents run at once counting the audit driver's agents too (shared usage window).
# Phases: L0 conversions + L1-L9 clusters -> S1 boxes/preview + S2 age table -> C1 critic -> F1 fixes + REPORT.md
#         -> polaris push.
# Start (survives logout; krenew keeps the Kerberos ticket):
#   setsid nohup krenew -K 30 -- bash run_lit.sh > driver.out 2>&1 < /dev/null &
# Progress: driver.log here; outputs in .. (L*.md/json, BOXES.*, lit_ages*, CRITIC.md, REPORT.md, DRIVER_DONE).
set -u
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/driver
OUT=$(dirname $D)
CL=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/driver/claude    # pinned CLI copy (shared with the audit)
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
MODEL=claude-opus-5-5
MAXPAR=2
GMAX=2
mkdir -p $D/logs $D/state
cd /dartfs-hpc || exit 1

log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
ok() { $PY -I $D/helper.py check "$1" "$2"; }
nrunning() { pgrep -fc "ying8_W14v7/audit/driver/claude -p"; }   # agents of both drivers

wait_for_reset() {   # $@ = files that may hold "... limit · resets <when> (...)"
    local when target now
    when=$(grep -ohE "resets [^(\"]*" "$@" 2>/dev/null | tail -1 | sed 's/^resets //; s/[[:space:]·]*$//')
    now=$(date +%s)
    target=$(date -d "$when" +%s 2>/dev/null || echo "")
    [ -z "$target" ] && target=$((now + 1800))
    [ "$target" -le "$now" ] && target=$((target + 86400))
    [ $((target - now)) -gt 90000 ] && target=$((now + 1800))   # unparsable/odd: retry in 30 min
    target=$((target + 240))
    log "usage limit ('$when'): waiting until $(date -d @$target '+%F %T')"
    while [ "$(date +%s)" -lt "$target" ]; do krenew -H 300 2>/dev/null; sleep 60; done
}

run_agent() {   # name prompt_file done_file done_key effort
    local name=$1 pf=$2 df=$3 key=$4 effort=$5
    local sf=$D/state/$name.sid lf=$D/logs/$name fails=0 n=0 o e
    while true; do
        if ok "$df" "$key"; then log "$name: done"; return 0; fi
        krenew -H 300 2>/dev/null
        n=$((n + 1)); o=$lf.$n.json; e=$lf.$n.err
        if [ -s "$sf" ]; then
            log "$name: resuming (run $n)"
            $CL -p "You were interrupted (usage limit, error or early stop) before finishing. Continue your task from where you stopped: re-read your report file and work files, finish the remaining items, and write the required output files exactly as instructed in your first message." \
                --resume "$(cat $sf)" --model $MODEL --effort $effort --permission-mode auto --permission-prompts none \
                --output-format json > $o 2> $e < /dev/null
        else
            uuidgen > $sf
            log "$name: starting (session $(cat $sf), effort $effort)"
            $CL -p "$(cat $pf)" --session-id "$(cat $sf)" --model $MODEL --effort $effort --permission-mode auto \
                --permission-prompts none --output-format json > $o 2> $e < /dev/null
        fi
        local rc=$?
        if ok "$df" "$key"; then log "$name: done (run $n)"; return 0; fi
        if grep -qiE "hit your [^\"]*limit|usage limit|limit reached|resets [0-9]" $o $e 2>/dev/null; then
            wait_for_reset $o $e; continue
        fi
        fails=$((fails + 1))
        log "$name: run $n ended without its output (exit $rc, fail $fails): $(head -c 300 $e | tr '\n' ' ') $(tail -c 300 $o | tr '\n' ' ')"
        if [ $fails -ge 5 ]; then log "$name: GAVE UP after $fails failures"; return 1; fi
        sleep 300
    done
}

pool() {   # items "name|done_file|done_key|effort"; prompt = prompts/<name>.txt
    local it name df key effort
    for it in "$@"; do
        while [ "$(jobs -rp | wc -l)" -ge $MAXPAR ] || [ "$(nrunning)" -ge $GMAX ]; do sleep 60; done
        IFS='|' read -r name df key effort <<< "$it"
        run_agent "$name" "$D/prompts/$name.txt" "$df" "$key" "$effort" &
        sleep 60
    done
    wait
}

log "=== driver start (pid $$, model $MODEL)"
$PY $D/make_prompts.py > /dev/null || { log "make_prompts failed"; exit 1; }

# 1. conversions + one agent per cluster (order: clusters where the box matters most first)
items=("L0_conversions|$OUT/L0_conversions.json|coefficients|high")
for n in L1_NGC4147 L2_NGC6362 L3_M55 L4_M30 L5_NGC5053 L6_NGC5466 L7_M15 L8_47Tuc L9_NGC6791; do
    items+=("$n|$OUT/$n.json|distances|high")
done
pool "${items[@]}"
log "phase 1 finished: $(ls $OUT/L*.json 2>/dev/null | wc -l) of 10 JSON files"

# 2. boxes + preview, literature-age table
pool "S1_boxes|$OUT/BOXES.json|boxes|high" "S2_ages_table|$OUT/lit_ages.json|rows|high"

# 3. critic, 4. fixes + report
pool "C1_critic|$OUT/CRITIC.md|-|high"
pool "F1_final|$OUT/REPORT.md|-|high"

# 5. back up scripts and reports (standing permission for polaris; data/plots/downloads are not synced)
/dartfs-hpc/rc/lab/C/ChaboyerB/george/polaris/push_code.sh "ying8_W14v7 lit_boxes: literature distance/reddening boxes and literature ages" >> $D/driver.log 2>&1 \
    || log "polaris push failed (rerun push_code.sh by hand)"
date '+%F %T' > $OUT/DRIVER_DONE
log "=== ALL DONE: $OUT/REPORT.md"
