#!/bin/bash
# One Grid_v2 worker (2026-12-28): claims design rows (mkdir claims/<block>/<row>) and runs run_one.sh down a retry
# ladder (LADDER below) until a track is complete (Monte Carlo stop at the RGB tip / helium ignition, or the 21 Gyr age
# limit); the complete track, else the furthest in age, is kept in tracks/<block>/ in all three formats (m<mc>.gz MESA
# history, iso_m<mc>.gz DSEP iso, trk_m<mc>.gz classic DSEP track). One line per row in
# status/<block>/<row>.txt (end class, kept attempt, every attempt's end and age, Monte Carlo check, CPU seconds).
# Rows are taken in design (Sobol) order, so any finished prefix of 2^k rows is itself a balanced design. A new worker starts
# a little below the highest row any worker has claimed (progress/), runs to ROW_HI, then sweeps ROW_LO.. for rows left over
# (failed claims, cancelled workers). Stops claiming when fewer than MINLEFT_H hours of the job remain.
# FreeEOS rows (2026-12-28 13:50): DSEP uses FreeEOS below 0.691 Msun (getphysnml), about 20x slower per model than
# Saha+DH. The 7,310 such rows that leave the main sequence (env/freeeos_rows.txt: M < 0.691, not lower_ms, Z <= 0.08)
# need 3-6 h, so under a 3 h timeout x 5 ladder attempts they burned up to 15 h each and still ended truncated. Now:
#   - they get one attempt with DSEP_TIMEOUT = FE_TIMEOUT_H (default 7 h: 17k models at 1.5 s; finished ones needed a median
#     4.7k, the slowest seen ~12k), claimed only with >= FE_TIMEOUT_H + 0.5 h left in the job (an 8 h gpu_preempt worker
#     can take one as its first row; a 24 h worker during its first 16.5 h); released FreeEOS claims go back to reserved;
#   - any attempt that times out (exit 124) ends the ladder: the run was still going, and the careful variants are slower;
#   - no further ladder attempt starts unless a full timeout still fits before the job's deadline;
#   - rows not yet taken were pre-claimed with owner "reserved_freeeos" (old workers skip them; status.py keeps them);
#     claim_row takes one over with an atomic mkdir claims/<blk>/<row>/take. Reserved rows below the start row go first.
# Usage (worker.sbatch): worker.sh TASK DEADLINE_EPOCH     env: ROW_LO, ROW_HI (pilot), MINLEFT_H (default 4), FE_TIMEOUT_H
G=/dartfs-hpc/scratch/f007058/Grid_v2
CODE=${CODE:-$G/code}   # worker.sbatch runs each job from its own copy of code/ (editing a running bash script breaks it)
export HOME=/dartfs-hpc/scratch/f007058
# Kerberos (2026-12-29): auks sometimes fails as a job starts ("Auks API request failed : auks api : reply processing failed";
# 362 of 2,265 worker logs to 12-29 14:30, in bursts when many tasks start at once). The job then has no ticket and home is
# unreadable. Mostly harmless (nothing here needs home), but on nodes where home still stats (s24, l40sx4, ...) the rm first
# on PATH, which lives in home, fails with Permission denied (51 logs): work files left, and claims could not be released.
# auks cannot fetch the ticket from inside the job (it needs a ticket to authenticate), so requeue the task and let auks
# try again at the next start; after KRB_REQUEUE_MAX restarts (Slurm MaxBatchRequeue is 5) run without a ticket.
KRB_HOME=${KRB_HOME:-/dartfs-hpc/rc/home/8/f007058}
# 2026-12-31: home listing and .bashrc reads can still succeed without a ticket ("krb5 cred : unable to read credential cache",
# centurion06 12-30: 3 workers passed the old check, then rm failed), so also run the rm first on PATH (a no-op rm -f on scratch).
# Called by bash itself, as the worker does: "timeout rm" would use execvp, which skips an unexecutable rm and finds /usr/bin/rm.
if [ -n "${SLURM_JOB_ID:-}" ] && ! { timeout 60 ls $KRB_HOME && timeout 60 head -c 1 $KRB_HOME/.bashrc \
     && rm -f /dartfs-hpc/scratch/f007058/Grid_v2/work/.krbcheck_$SLURM_JOB_ID; } > /dev/null 2>&1; then
  if [ ${SLURM_RESTART_COUNT:-0} -lt ${KRB_REQUEUE_MAX:-4} ]; then
    echo "worker $1: no Kerberos ticket on $(hostname -s) (auks failed at job start; restart ${SLURM_RESTART_COUNT:-0}), requeueing $(date '+%F %T')"
    sleep $(( RANDOM % 60 ))   # spread the retries out
    scontrol requeue ${KRB_REQUEUE_ID:-$SLURM_JOB_ID} && { sleep 600; exit 0; }
    echo "worker $1: requeue failed, running without a ticket"
  else
    echo "worker $1: no Kerberos ticket after ${SLURM_RESTART_COUNT} restarts, running without one"
  fi
fi
TASK=$1; DEADLINE=$2; MINLEFT=$(awk -v h=${MINLEFT_H:-4} 'BEGIN{print int(h * 3600)}')   # hours, may be fractional (gpu_preempt: 1.5)
LO=${ROW_LO:-0}; HI=${ROW_HI:-524287}
cd $G && mkdir -p claims status work progress
OWNER="${SLURM_JOB_ID:-nojob} ${SLURM_ARRAY_JOB_ID:-x}_${SLURM_ARRAY_TASK_ID:-$TASK} $(hostname)"
declare -A FE; while read -r r; do FE[$r]=1; done < $G/env/freeeos_rows.txt
FE_TMO_H=${FE_TIMEOUT_H:-7}; FE_NEED=$(awk -v h=$FE_TMO_H 'BEGIN{print int((h + 0.5) * 3600)}')
claim_row() {   # claim $row (block $blk): 0 = ours. FreeEOS rows only with FE_NEED left; a "reserved" claim is taken over
  if [ -n "${FE[$row]:-}" ] && [ $(( DEADLINE - $(date +%s) )) -lt $FE_NEED ]; then return 1; fi
  mkdir -p claims/$blk status/$blk
  if mkdir claims/$blk/$row 2>/dev/null; then :
  elif [ -n "${FE[$row]:-}" ] && grep -q "^reserved" claims/$blk/$row/owner 2>/dev/null && mkdir claims/$blk/$row/take 2>/dev/null; then :
  else return 1; fi
  echo "$OWNER $(date '+%F %T')" > claims/$blk/$row/owner
}
# retry ladder: attempt name -> run_one.sh settings (START: pre-MS seed; NML: namelist set). env/nml_careful = env/nml with
# ATIME(2,3,8-11) halved, FCORR0 0.8 -> 0.5 and ATIME(13) 1.01 (smaller, more damped steps). Chosen from tests/retry1.
# 2027-01-02 (user: "drop attempts 4 and 5, but keep 1, 2 & 3"): careful_std and careful_c374 took 8% of all CPU and gave
# the complete track for 0.36% of rows (87 of 24,363 sampled); 96% of rows that ran all five still ended early.
LADDER=${LADDER:-"std careful_c370 careful_dsee"}
ladder_env() {
  case $1 in
    std) ;;
    careful_std) export NML=$G/env/nml_careful ;;
    careful_c370) export NML=$G/env/nml_careful START=custom TEFF0=3.70 LUM0=1.6 ;;
    careful_c374) export NML=$G/env/nml_careful START=custom TEFF0=3.74 LUM0=1.6 ;;
    careful_dsee) export NML=$G/env/nml_careful START=dsee ;;
    c370) export START=custom TEFF0=3.70 LUM0=1.6 ;;
    dsee) export START=dsee ;;
    massdep) export START=massdep ;;
  esac
}
attempt() {   # attempt V: run row $row with ladder settings V; sets e (end class), age (Gyr of the last model), sec; mcread=0 if
              # DSEP did not read the var file
  local v=$1 A=work/att_${row}_$1 f ts=$(date +%s)
  ( ladder_env $v; export STOREBASE=$G/$A DSEP_TIMEOUT=$TMO; $CODE/run_one.sh $row $v ) > work/run_$row.$v.txt 2>&1
  sec=$(( $(date +%s) - ts )); f=$A/$blk/m$mc.gz
  age=$(zcat $f 2>/dev/null | awk 'NF>20 && $1+0>0 {l=$1} END{printf "%.4f", l/1e9}')
  if [ -z "$(zcat $f 2>/dev/null | head -c 1)" ]; then e=none; age=-1
  elif grep -q "triple-alpha 1% (RGB tip): [1-9]" work/run_$row.$v.txt; then e=tip
  elif awk -v a=$age 'BEGIN{exit !(a >= 20.95)}'; then e=endage
  else e=early; fi
}
nlines() { zcat "$1" 2>/dev/null | awk 'NF>20' | wc -l; }
last() { zcat "$1" 2>/dev/null | awk 'NF>20 && $1+0>0 {l=$0} END{split(l,a); printf "age_gyr=%.4f he_core=%.4f logL=%.4f", a[1]/1e9, a[4], a[6]}'; }
at_tip() { zcat "$1" 2>/dev/null | awk 'NF>20 && $1+0>0 {l=$0} END{split(l,a); exit !(a[4]+0 >= 0.40 && a[6]+0 >= 3.0)}'; }
# a requeued task (gpu_preempt: PreemptMode=REQUEUE keeps the job id) first frees the row its killed incarnation held
mine=progress/claim.${SLURM_JOB_ID:-nojob}
if [ -s $mine ]; then
  r=$(cat $mine); b=$(printf '%03d' $((r / 1024)))
  if [ ! -s status/$b/$r.txt ]; then
    rm -rf claims/$b/$r/take
    if grep -qx "$r" $G/env/freeeos_rows.txt; then echo "reserved_freeeos $(date '+%F %T') (requeued $OWNER)" > claims/$b/$r/owner
    else rm -rf claims/$b/$r; fi
    echo "released row $r from a previous run of this job"
  fi
  rm -f $mine
fi
# Inputs (2026-12-30): the scratch purge emptied M15/dsep4/env/DSEPmisc, which the namelists still named (they now name
# Grid_v2/env/DSEPmisc), from 2026-12-29 16:03 on; every run STOPped at start ("READ_OPAL_DUMP: dumpfile not found") and
# 376k rows were written off as end=none in 26 h. inputs_ok: every file the namelists name, the binary, design and python.
# A worker checks them before its first row and whenever a row leaves no track on any attempt; if any is missing it hands
# the row back and waits (no rows taken) until they are back. Three rows in a row with no track while the inputs are
# present: the worker hands the third back and stops (logs/worker_halts.log).
inputs_ok() {
  local p bad=0
  for p in $(grep -hoE "'/dartfs-hpc/[^']+'" $G/env/nml/*.nml $G/env/nml_careful/*.nml 2>/dev/null | tr -d "'" | sort -u) \
           $G/env/bin/dsep $G/env/design.npy $G/env/columns.json $G/env/DSEPmisc/poly $G/env/DSEPmisc/prems $G/env/DSEPmisc/surfBC; do
    [ -e "$p" ] || { echo "input missing: $p"; bad=1; }
  done
  $G/env/py -c "import numpy" > /dev/null 2>&1 || { echo "input broken: $G/env/py cannot import numpy"; bad=1; }
  return $bad
}
wait_inputs() {   # hold this job's CPU without taking rows, rechecking every 15 min, until the inputs are back
  while ! inputs_ok > work/inputs_$TASK.txt 2>&1; do
    echo "$(date '+%F %T') $OWNER: $(head -1 work/inputs_$TASK.txt) ($(wc -l < work/inputs_$TASK.txt) problems)" >> logs/input_missing.log
    echo "worker $TASK: $(head -1 work/inputs_$TASK.txt); waiting for the inputs $(date '+%F %T')"
    [ $(( DEADLINE - $(date +%s) )) -lt $MINLEFT ] && { echo "worker $TASK: time limit near, stopping after $n rows"; exit 0; }
    sleep 900
  done
  rm -f work/inputs_$TASK.txt
}
hand_back() {   # release row $row unfinished (no status) for another worker; $1 = why
  echo "worker $TASK: row $row handed back unfinished after ${att:-no attempts} ($1)"
  rm -rf work/run_$row.*.txt work/att_${row}_* claims/$blk/$row/take $mine
  if [ -n "${FE[$row]:-}" ]; then echo "reserved_freeeos $(date '+%F %T') (handed back by $OWNER)" > claims/$blk/$row/owner
  else rm -rf claims/$blk/$row; fi
}
hint=$(find progress -maxdepth 1 -type f ! -name "claim.*" -exec cat {} + 2>/dev/null | sort -n | tail -1); hint=${hint:-$LO}
start=$(( hint - 4096 )); (( start < LO )) && start=$LO; (( start > HI )) && start=$LO
echo "worker $TASK ($OWNER) start $(date '+%F %T'), rows $LO-$HI from $start"
n=0
# env/redo_rows.txt (2026-12-29): rows requeued after a cut retry ladder (logs/requeued_cut_ladder_2026-12-28.txt), far below
# the frontier; taken first so every 2^k design prefix fills in now rather than in the final sweep
# Outage redo pass (2026-12-30): rows written off during the input outage (end=none, kept=none, mc_read=0, status written
# between OUT_LO and OUT_HI epoch; env/redo_range.txt = "RLO RHI OUT_LO OUT_HI") are redone first, in design order from
# RLO, with their own frontier (progress2/), so every 2^k design prefix fills in before the rows above RHI. The worker that
# reaches such a row moves its status to status_bad/<blk>/<row>.outage.txt (rename: only one worker can), frees the old
# claim and runs the row. Missed claims are released hourly by status.py --release.
RLO=""
if [ -s $G/env/redo_range.txt ]; then
  read RLO RHI OUT_LO OUT_HI < $G/env/redo_range.txt; mkdir -p progress2
  h2=$(find progress2 -maxdepth 1 -type f -exec cat {} + 2>/dev/null | sort -n | tail -1); h2=${h2:-$RLO}
  s2=$(( h2 - 4096 )); (( s2 < RLO )) && s2=$RLO
  echo "worker $TASK: outage redo pass rows $RLO-$RHI from $s2"
fi
outage_row() {   # 0 = row $row was written off in the outage and is now ours to redo (status moved aside, claim freed)
  [ -n "$RLO" ] || return 1
  grep -q " end=none kept=none .*mc_read=0 " status/$blk/$row.txt 2>/dev/null || return 1
  local m; m=$(stat -c %Y status/$blk/$row.txt 2>/dev/null) || return 1
  [ $m -ge $OUT_LO ] && [ $m -le $OUT_HI ] || return 1
  mkdir -p status_bad/$blk
  mv status/$blk/$row.txt status_bad/$blk/$row.outage.txt 2>/dev/null || return 1
  rm -rf claims/$blk/$row/take
  if [ -n "${FE[$row]:-}" ]; then echo "reserved_freeeos $(date '+%F %T') (outage redo, $OWNER)" > claims/$blk/$row/owner
  else rm -rf claims/$blk/$row; fi
}
rowseq() { cat $G/env/redo_rows.txt 2>/dev/null; [ -n "$RLO" ] && seq $s2 $RHI
           awk -v s=$start -v lo=$LO '$1 >= lo && $1 < s' $G/env/freeeos_rows.txt; seq $start $HI; seq $LO $HI; }
nonone=0; wait_inputs
# 2027-01-01: on some gpu nodes (centurion06, centurion08, l40sx4; ~45% of their workers) home access is lost late in the job
# (auks renewal fails: "Auks API request failed" mid-log), after the start check passed. The rm first on PATH (in home) then
# fails: work files stay and claims are not released (tracks and statuses are fine). So before claiming rows (at most once a
# minute) check that rm still runs; if not, stop, so the CPUs go to a fresh job with a new ticket.
krb_t=0
while read -r row <&3; do   # rows on fd 3, so nothing inside the loop can read them from stdin
    [ $(( DEADLINE - $(date +%s) )) -lt $MINLEFT ] && { echo "worker $TASK: time limit near, stopping after $n rows"; exit 0; }
    if [ -n "${SLURM_JOB_ID:-}" ] && [ $SECONDS -ge $krb_t ]; then
      krb_t=$((SECONDS + 60))
      rm -f $G/work/.krbcheck_$SLURM_JOB_ID > /dev/null 2>&1 || {
        echo "worker $TASK: rm (first on PATH, in home) no longer runs on $(hostname -s): Kerberos ticket lost mid-job; stopping after $n rows $(date '+%F %T')"; exit 0; }
    fi
    blk=$(printf '%03d' $((row / 1024)))
    if [ -s status/$blk/$row.txt ]; then outage_row || continue; fi
    claim_row || continue
    [ -n "$RLO" ] && [ $row -ge $RLO ] && [ $row -le $RHI ] && echo $row > progress2/$TASK
    rm -rf work/att_${row}_* work/run_$row.*.txt work/r${row}_*    # leftovers of a cancelled earlier run of this row
    if [ -n "${FE[$row]:-}" ]; then TMO=${FE_TMO_H}h; else TMO=${DSEP_TIMEOUT:-3h}; fi
    TMO_S=$(awk -v t=$TMO 'BEGIN{print int(t + 0) * (t ~ /h$/ ? 3600 : (t ~ /m$/ ? 60 : 1))}')
    echo $row > progress/$TASK; echo $row > $mine
    mc=$(( 8388608 + row )); mkdir -p tracks/$blk
    zrow=$($G/env/py -c "import numpy as np, json; c=json.load(open('$G/env/columns.json')); print(np.load('$G/env/design.npy', mmap_mode='r')[$row, c.index('Z')])")
    if awk -v z=$zrow 'BEGIN{exit !(z > 0.08)}'; then   # DSEP4 opal95.f90: Z must be <= 0.08 (stencil needs the 0.1 table)
      echo "$row mc=$mc end=skipped_z kept=none attempts= Z=$zrow reason=Z>0.08_outside_OPAL95 seconds=0 host=$(hostname -s)" > status/$blk/$row.txt
      rm -f $mine; n=$((n + 1)); continue
    fi
    t0=$(date +%s)
    # retry ladder (2026-12-28): DSEP stops with exit 0 on many numerical failures (e.g. "LOG T OUT OF OPAL 95 TABLE RANGE"
    # near core-H exhaustion), so each attempt is classified from its log and last model: tip (triple-alpha 1% line: the
    # Monte Carlo stop at the RGB tip / helium ignition), endage (age >= 20.95 Gyr), early, none. Attempts go on down the
    # ladder until one is complete (tip or endage); the complete one, else the one that got furthest in age, is kept.
    best=""; bestage=-1; bestend=none; att=""; mcread=1; defer=""
    for v in $LADDER; do
      # a retry that no longer fits a full timeout runs with the time left (less 10 min); if there is no time at all, or
      # that shortened attempt times out, the row is handed back unfinished (no status) for another worker
      # (2026-12-28 21:10: skipping such retries and writing the status lost 65 rows whose std crashed at start-up)
      left=$(( DEADLINE - $(date +%s) - 600 )); cap=""
      if [ -n "$att" ] && [ $left -lt $TMO_S ]; then
        [ $left -lt 300 ] && { defer=1; break; }
        cap=1
      fi
      TMO_ROW=$TMO; [ -n "$cap" ] && TMO=${left}s
      attempt $v
      TMO=$TMO_ROW
      to=""; grep -q "dsep exit status 124 " work/run_$row.$v.txt && to=1
      [ -n "$to" ] && [ -n "$cap" ] && { defer=1; break; }
      att="${att}${att:+,}$v:$e:$age:$sec${to:+:timeout}"
      if [ $e = tip ] || [ $e = endage ]; then best=$v; bestend=$e; break; fi
      if awk -v a=$age -v b=$bestage 'BEGIN{exit !(a > b)}'; then best=$v; bestage=$age; bestend=$e; fi
      [ -n "$to" ] && break   # timed out while still running: smaller-step retries would be slower still
    done
    if [ -n "$defer" ]; then hand_back "not enough time left for the next attempt"; continue; fi
    if [ -z "$best" ]; then   # no attempt left a track: missing inputs, or a real failure
      if ! inputs_ok > /dev/null 2>&1; then hand_back "inputs missing"; wait_inputs; continue; fi
      nonone=$((nonone + 1))
      if [ $nonone -ge 3 ]; then
        echo "$(date '+%F %T') $OWNER: 3 rows in a row with no track on any attempt (last: row $row, $att), inputs present" >> logs/worker_halts.log
        hand_back "third row in a row with no track on any attempt"
        echo "worker $TASK: stopping after $n rows: 3 rows in a row with no track on any attempt (see logs/worker_halts.log)"; exit 1
      fi
    else nonone=0; fi
    mcread=0; [ -n "$best" ] && grep -q "MC var file read (Zfinal lines): [1-9]" work/run_$row.$best.txt && mcread=1
    if [ -n "$best" ] && [ -s work/att_${row}_$best/$blk/m$mc.gz ]; then
      mv -f work/att_${row}_$best/$blk/m$mc.gz tracks/$blk/
      [ -s work/att_${row}_$best/$blk/iso_m$mc.gz ] && mv -f work/att_${row}_$best/$blk/iso_m$mc.gz tracks/$blk/
      [ -s work/att_${row}_$best/$blk/trk_m$mc.gz ] && mv -f work/att_${row}_$best/$blk/trk_m$mc.gz tracks/$blk/
    fi
    trk=tracks/$blk/m$mc.gz
    tsec=$(( $(date +%s) - t0 ))
    # PROBE (pilot only): also run this ladder attempt if the ladder did not, and keep its track in tests/probe/ (compare
    # numerics and cost of the careful namelist against the standard one on the same rows)
    pr=""
    if [ -n "${PROBE:-}" ]; then
      case " $(echo $att | tr ',' '\n' | cut -d: -f1 | tr '\n' ' ') " in
        *" $PROBE "*) pr="$PROBE:same" ;;
        *) attempt $PROBE; pr="$PROBE:$e:$age:$sec"; mkdir -p tests/probe/$PROBE/$blk
           mv -f work/att_${row}_$PROBE/$blk/m$mc.gz tests/probe/$PROBE/$blk/ 2>/dev/null ;;
      esac
    fi
    echo "$row mc=$mc end=$bestend kept=${best:-none} attempts=$att lines=$(nlines $trk) $(last $trk) mc_read=$mcread $(grep -h -m1 "^ALPHAC design" work/run_$row.*.txt 2>/dev/null | head -1 | awk '{printf "alphac_design=%s alphac_used=%s", $3, $5}') seconds=$tsec ${pr:+probe=$pr }host=$(hostname -s)" \
      > status/$blk/$row.tmp && mv -f status/$blk/$row.tmp status/$blk/$row.txt
    rm -rf work/run_$row.*.txt work/att_${row}_* $mine
    n=$((n + 1))
done 3< <(rowseq)
echo "worker $TASK finished $(date '+%F %T') after $n rows"
