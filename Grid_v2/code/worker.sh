#!/bin/bash
# One Grid_v2 worker (2026-12-28): claims design rows (mkdir claims/<block>/<row>) and runs run_one.sh down a retry
# ladder (LADDER below) until a track is complete (Monte Carlo stop at the RGB tip / helium ignition, or the 21 Gyr age
# limit); the complete track, else the furthest in age, is kept in tracks/<block>/ in all three formats (m<mc>.gz MESA
# history, iso_m<mc>.gz DSEP iso, trk_m<mc>.gz classic DSEP track). One line per row in
# status/<block>/<row>.txt (end class, kept attempt, every attempt's end and age, Monte Carlo check, CPU seconds).
# Rows are taken in design (Sobol) order, so any finished prefix of 2^k rows is itself a balanced design. A new worker starts
# a little below the highest row any worker has claimed (progress/), runs to ROW_HI, then sweeps ROW_LO.. for rows left over
# (failed claims, cancelled workers). Stops claiming when fewer than MINLEFT_H hours of the job remain.
# Usage (worker.sbatch): worker.sh TASK DEADLINE_EPOCH     env: ROW_LO, ROW_HI (pilot), MINLEFT_H (default 4)
G=/dartfs-hpc/scratch/f007058/Grid_v2
CODE=${CODE:-$G/code}   # worker.sbatch runs each job from its own copy of code/ (editing a running bash script breaks it)
export HOME=/dartfs-hpc/scratch/f007058
TASK=$1; DEADLINE=$2; MINLEFT=$(awk -v h=${MINLEFT_H:-4} 'BEGIN{print int(h * 3600)}')   # hours, may be fractional (gpu_preempt: 1.5)
LO=${ROW_LO:-0}; HI=${ROW_HI:-524287}
cd $G && mkdir -p claims status work progress
OWNER="${SLURM_JOB_ID:-nojob} ${SLURM_ARRAY_JOB_ID:-x}_${SLURM_ARRAY_TASK_ID:-$TASK} $(hostname)"
# retry ladder: attempt name -> run_one.sh settings (START: pre-MS seed; NML: namelist set). env/nml_careful = env/nml with
# ATIME(2,3,8-11) halved, FCORR0 0.8 -> 0.5 and ATIME(13) 1.01 (smaller, more damped steps). Chosen from tests/retry1.
LADDER=${LADDER:-"std careful_c370 careful_dsee careful_std careful_c374"}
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
  ( ladder_env $v; export STOREBASE=$G/$A DSEP_TIMEOUT=${DSEP_TIMEOUT:-3h}; $CODE/run_one.sh $row $v ) > work/run_$row.$v.txt 2>&1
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
  [ -s status/$b/$r.txt ] || { rm -rf claims/$b/$r; echo "released row $r from a previous run of this job"; }
  rm -f $mine
fi
hint=$(find progress -maxdepth 1 -type f ! -name "claim.*" -exec cat {} + 2>/dev/null | sort -n | tail -1); hint=${hint:-$LO}
start=$(( hint - 4096 )); (( start < LO )) && start=$LO; (( start > HI )) && start=$LO
echo "worker $TASK ($OWNER) start $(date '+%F %T'), rows $LO-$HI from $start"
n=0
for pass in 1 2; do
  if [ $pass -eq 1 ]; then a=$start; b=$HI; else a=$LO; b=$HI; fi
  for (( row = a; row <= b; row++ )); do
    [ $(( DEADLINE - $(date +%s) )) -lt $MINLEFT ] && { echo "worker $TASK: time limit near, stopping after $n rows"; exit 0; }
    blk=$(printf '%03d' $((row / 1024)))
    [ -s status/$blk/$row.txt ] && continue
    mkdir -p claims/$blk status/$blk
    mkdir claims/$blk/$row 2>/dev/null || continue
    echo "$OWNER $(date '+%F %T')" > claims/$blk/$row/owner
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
    best=""; bestage=-1; bestend=none; att=""; mcread=1
    for v in $LADDER; do
      attempt $v
      att="${att}${att:+,}$v:$e:$age:$sec"
      if [ $e = tip ] || [ $e = endage ]; then best=$v; bestend=$e; break; fi
      if awk -v a=$age -v b=$bestage 'BEGIN{exit !(a > b)}'; then best=$v; bestage=$age; bestend=$e; fi
    done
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
  done
done
echo "worker $TASK finished $(date '+%F %T') after $n rows"
