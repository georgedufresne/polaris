#!/bin/bash
# Driver (2026-12-10): NGC 6791 real-data sCMD legs. Logout-proof:
#   setsid nohup krenew -K 30 -- bash run.sh > run.out 2>&1 < /dev/null &
#  1. sCMD + KDE + 2D-KS: noco (663 KTTAU 0/5 sets) and W14feh (668) as one physics array, throttle = 240 physics CPUs
#     minus my other physics jobs (rechecked every 10 min); OG (661 sets common to both legs; the first 230 on the free account, <= 32 CPUs, the rest in the physics array).
#     Tasks that logged "done" but hang in the epilog (spank-auks) are cancelled.
#  2. completeness: every run needs as many ages in its 2D-KS table as its isochrone has (81); incomplete tables are
#     moved (not deleted) to <leg>/2d_ks_partial/ and those runs rerun once; runs still incomplete are listed in
#     incomplete_<leg>.txt and stay out.
#  3. merge + prefilter (KS <= 0.0468) per leg -> <leg>/analysis/
#  4. compare_real.py -> comparison_real.txt
# Log: run.log. PID: driver.pid.
set -u
S=/dartfs-hpc/scratch/f007058; X=$S/scmd_ngc6791_real; PY=$S/envs/fidanka-env/bin/python; CAP=240; FCAP=32
cd $X; echo $$ > $X/driver.pid
log() { echo "$(date '+%F %T') $*" >> $X/run.log; }
other_physics() { squeue -u f007058 -h -t R -A physics -o '%i %C' | grep -v "^${1}_" | awk '{s+=$2} END {print s+0}'; }
other_free() { squeue -u f007058 -h -t R -A free -o '%i %C' | grep -v "^${1}_" | awk '{s+=$2} END {print s+0}'; }
reap() { local j=$1 t i f
  for t in $(squeue -h -j $j -t R -o '%i' 2>/dev/null); do i=${t#*_}; f=$X/logs/n6791real_${j}_${i}.out
    grep -aqE '^done |already done' $f 2>/dev/null && { scancel $t; log "cancelled finished zombie $t"; }
  done; }
wait_arrays() {   # $1 = physics array (or none), $2 = free array (or none)
  while squeue -h -j "$1,$2" 2>/dev/null | grep -q .; do
    krenew -H 300 2>/dev/null
    for j in $1 $2; do [ "$j" != none ] && reap $j; done
    if [ "$1" != none ]; then t=$((CAP - $(other_physics $1))); [ $t -lt 1 ] && t=1
      scontrol update JobId=$1 ArrayTaskThrottle=$t > /dev/null 2>&1; fi
    if [ "$2" != none ]; then t=$((FCAP - $(other_free $2))); [ $t -lt 1 ] && t=1
      scontrol update JobId=$2 ArrayTaskThrottle=$t > /dev/null 2>&1; fi
    sleep 600
  done; }
# incomplete runs of a leg (prints "leg run")
incomplete() { $PY - "$1" "$2" "$3" <<'PYEOF'
import os, subprocess, sys
import pandas as pd
leg, rl, iso = sys.argv[1:4]
d = f"/dartfs-hpc/scratch/f007058/scmd_ngc6791_real/{leg}/2d_ks"
for r in open(rl).read().split():
    f = f"{d}/2d_ks_results_{r}.csv"
    n = 0
    if os.path.exists(f) and os.path.getsize(f) > 0:
        try:
            n = pd.read_csv(f, usecols=["age_gyr"]).age_gyr.round(1).nunique()
        except Exception:
            n = 0
    if n >= 81:
        continue
    out = subprocess.run(f"awk '!/^#/ {{print $2}}' {iso.replace('RUN', r)} | sort -u | wc -l", shell=True,
                         capture_output=True, text=True).stdout.strip()
    if n < min(int(out or 81), 81):
        print(leg, r)
PYEOF
}
check_all() {
  incomplete noco $X/noco_runs.txt "$S/Isochrones_noco/RUN/isos/isochrones_example.txt"
  incomplete W14feh $X/W14feh_runs.txt "$S/Isochrones_W14feh/RUN/isos/isochrones_example.txt"
  incomplete OG $X/OG_runs.txt "$X/OG/isochrones/RUN/isos/isochrones_example.txt"; }
move_partial() { local leg r; while read leg r; do mkdir -p $X/$leg/2d_ks_partial
  for f in $X/$leg/2d_ks/2d_ks_results_$r.csv $X/$leg/2d_ks/best_fit_$r.csv; do [ -e $f ] && mv -f $f $X/$leg/2d_ks_partial/; done
  done < $1; }
submit() {   # $1 physics list, $2 free list -> sets JP, JF
  JP=none; JF=none
  if [ -s $1 ]; then n=$(wc -l < $1); t=$((CAP - $(other_physics none))); [ $t -lt 1 ] && t=1; [ $t -gt $n ] && t=$n
    JP=$(sbatch --parsable --account=physics --array=0-$((n - 1))%$t --export=ALL,RUNLIST=$(basename $1) $X/run_leg.batch)
    log "physics array $JP ($n runs, throttle $t)"; echo "physics $JP $(basename $1)" >> $X/jobids.txt; fi
  if [ -s $2 ]; then n=$(wc -l < $2); t=$((FCAP - $(other_free none))); [ $t -lt 1 ] && t=1; [ $t -gt $n ] && t=$n
    JF=$(sbatch --parsable --account=free --array=0-$((n - 1))%$t --export=ALL,RUNLIST=$(basename $2) $X/run_leg.batch)
    log "free array $JF ($n runs, throttle $t)"; echo "free $JF $(basename $2)" >> $X/jobids.txt; fi; }

log "=== driver start (pid $$)"
awk '{print "noco", $1}' noco_runs.txt > runs_physics.txt; awk '{print "W14feh", $1}' W14feh_runs.txt >> runs_physics.txt
head -230 OG_runs.txt | awk '{print "OG", $1}' > runs_free.txt; tail -n +231 OG_runs.txt | awk '{print "OG", $1}' >> runs_physics.txt

log "=== 1. sCMD arrays"
submit $X/runs_physics.txt $X/runs_free.txt
wait_arrays $JP $JF
log "arrays done: noco $(ls $X/noco/2d_ks/2d_ks_results_*.csv 2>/dev/null | wc -l), W14feh $(ls $X/W14feh/2d_ks/2d_ks_results_*.csv 2>/dev/null | wc -l), OG $(ls $X/OG/2d_ks/2d_ks_results_*.csv 2>/dev/null | wc -l) KS tables"

log "=== 2. completeness"
check_all > $X/incomplete_all.txt
if [ -s $X/incomplete_all.txt ]; then
  log "incomplete: $(wc -l < $X/incomplete_all.txt) runs; moving partial tables and rerunning once"
  move_partial $X/incomplete_all.txt
  cp $X/incomplete_all.txt $X/runs_retry_physics.txt; : > $X/runs_retry_free.txt
  submit $X/runs_retry_physics.txt $X/runs_retry_free.txt
  wait_arrays $JP $JF
  check_all > $X/incomplete_all.txt
fi
for leg in noco W14feh OG; do grep "^$leg " $X/incomplete_all.txt | awk '{print $2}' > $X/incomplete_$leg.txt; done
log "still incomplete (kept out): noco $(wc -l < $X/incomplete_noco.txt), W14feh $(wc -l < $X/incomplete_W14feh.txt), OG $(wc -l < $X/incomplete_OG.txt)"
for leg in noco W14feh OG; do
  while read r; do mkdir -p $X/$leg/2d_ks_partial
    for f in $X/$leg/2d_ks/2d_ks_results_$r.csv $X/$leg/2d_ks/best_fit_$r.csv; do [ -e $f ] && mv -f $f $X/$leg/2d_ks_partial/; done
  done < $X/incomplete_$leg.txt
done

log "=== 3. merge + prefilter"
for leg in noco W14feh OG; do
  ( cd $X/$leg && $PY merge_W14feh.py > $X/logs/merge_$leg.out 2>&1 && EMUL_DIR=$X/$leg/analysis $PY prefilter_W14feh.py >> $X/logs/merge_$leg.out 2>&1 ) \
    || log "$leg merge/prefilter FAILED (logs/merge_$leg.out)"
done

log "=== 4. comparison"
krenew -H 300 2>/dev/null
$PY $X/compare_real.py > $X/logs/compare_real.out 2>&1 || log "comparison FAILED (logs/compare_real.out)"
log "all done: $X/comparison_real.txt"
