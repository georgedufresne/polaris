#!/bin/bash
# Logout-proof driver for the sCMD audit (replaces the in-session workflow that the usage limit killed on 2026-12-09).
# Each agent is a headless `claude -p` run (Opus 5.5, effort high; the report xhigh), at most two at a time.
# An agent that stops early is resumed in its own session (--resume); a usage-limit stop waits for the reset time
# printed in the message, then resumes. Phases: 8 auditors -> merge -> skeptics (2 per critical/high finding, 1 per
# medium) -> combine (python) -> report -> completeness critic -> polaris push.
# Start (survives logout; krenew keeps the Kerberos ticket that home and DartFS need):
#   setsid nohup krenew -K 30 -- bash run_audit.sh > driver.out 2>&1 < /dev/null &
# Progress: driver.log here; outputs in .. (A*.md, MERGED.json, verify/, VERIFIED.json, AUDIT_REPORT.md, CRITIC.md).
set -u
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/driver
OUT=$(dirname $D)
CL=$D/claude
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
MODEL=claude-opus-5-5
MAXPAR=2
cd /dartfs-hpc || exit 1

log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
ok() { $PY -I $D/helper.py check "$1" "$2"; }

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

pool() {   # items "name|prompt_file|done_file|done_key|effort", at most MAXPAR at once
    local it name pf df key effort
    for it in "$@"; do
        while [ "$(jobs -rp | wc -l)" -ge $MAXPAR ]; do wait -n; done
        IFS='|' read -r name pf df key effort <<< "$it"
        run_agent "$name" "$pf" "$df" "$key" "$effort" &
        sleep 30
    done
    wait
}

log "=== driver start (pid $$, model $MODEL)"

# 1. auditors
items=()
for pf in $D/prompts/A*.txt; do
    name=$(basename $pf .txt)
    items+=("$name|$pf|$OUT/$name.findings.json|findings|high")
done
pool "${items[@]}"
log "auditors finished: $(ls $OUT/A*.findings.json 2>/dev/null | wc -l) of ${#items[@]} wrote findings"

# 2. merge
$PY -I $D/helper.py merge_prompt
pool "merge|$D/prompts/merge.txt|$OUT/MERGED.json|findings|high"
ok $OUT/MERGED.json findings || { log "merge failed; stopping"; exit 1; }

# 3. skeptics
mapfile -t vs < <($PY -I $D/helper.py verify_prompts)
items=()
for v in "${vs[@]}"; do
    name=${v%%|*}; df=${v#*|}
    items+=("$name|$D/prompts/$name.txt|$df|verdict|high")
done
log "verifying: ${#items[@]} skeptic runs"
pool "${items[@]}"

# 4. combine (no agent)
log "verdicts: $($PY -I $D/helper.py combine)"

# 5. report (xhigh) and 6. completeness critic
pool "report|$D/prompts/report.txt|$OUT/AUDIT_REPORT.md|-|xhigh"
pool "critic|$D/prompts/critic.txt|$OUT/CRITIC.md|-|high"

# 7. back up the new audit scripts (standing permission for polaris)
/dartfs-hpc/rc/lab/C/ChaboyerB/george/polaris/push_code.sh "ying8_W14v7 audit: auditor scripts and reports" >> $D/driver.log 2>&1 \
    || log "polaris push failed (rerun push_code.sh by hand)"
date '+%F %T' > $OUT/DRIVER_DONE
log "=== ALL DONE: $OUT/AUDIT_REPORT.md, $OUT/CRITIC.md"
