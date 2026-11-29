#!/bin/bash
# gc_v7 driver (2026-11-28): W v1.4 + age head v7 isochrones for M15 and 47 Tuc, then the two sCMD fits.
#  1. wait for the validation job (validate_gc.batch) so physics stays <= 240 CPUs;
#  2. generation: 47 Tuc 40 physics + 5 free tasks, M15 20 physics + 3 free tasks (4 CPUs each: 240 physics, 32 free);
#  3. check_iso.py per cluster; incomplete runs are regenerated once (home-env jobs can fail silently), then rechecked;
#  4. "isochrones done": ../../scmd_tb/tuc_final_W14v7/run.sh starts, then ../../scmd_tb/m15_final_W14v7/run.sh
#     (both launched here; each waits for its turn);
#  5. after both "all done": compare_W14v7.txt.
# Log: driver.log. PID: driver.pid.
G=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7
B=/dartfs-hpc/scratch/f007058/scmd_tb
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
cd $G
echo $$ > driver.pid
VJ=${VJ:-}
[ -n "$VJ" ] && while squeue -h -j $VJ 2>/dev/null | grep -q .; do sleep 30; done
echo "=== generation $(date '+%F %T')"
J1=$(sbatch --parsable --account=physics --array=0-39 --export=ALL,CLUSTER=47tuc,NT=45,OFFSET=0 --output=$G/logs/gen_47tuc_%A_%a.out gen_gc.batch)
J2=$(sbatch --parsable --account=free --array=0-4 --export=ALL,CLUSTER=47tuc,NT=45,OFFSET=40 --output=$G/logs/gen_47tuc_%A_%a.out gen_gc.batch)
J3=$(sbatch --parsable --account=physics --array=0-19 --export=ALL,CLUSTER=m15,NT=23,OFFSET=0 --output=$G/logs/gen_m15_%A_%a.out gen_gc.batch)
J4=$(sbatch --parsable --account=free --array=0-2 --export=ALL,CLUSTER=m15,NT=23,OFFSET=20 --output=$G/logs/gen_m15_%A_%a.out gen_gc.batch)
echo "generation jobs $J1 $J2 $J3 $J4" | tee -a jobids.txt
while squeue -h -u f007058 -n gcv7_gen | grep -q .; do sleep 60; done
for c in 47tuc m15; do $PY check_iso.py $c; done
for c in 47tuc m15; do
  n=$(wc -l < incomplete_$c.txt)
  if [ "$n" -gt 0 ]; then
    cp incomplete_$c.txt retry_$c.txt
    nt=$(( n < 60 ? n : 60 ))
    J=$(sbatch --parsable --account=physics --array=0-$((nt - 1)) --export=ALL,CLUSTER=$c,NT=$nt,OFFSET=0,RUNLIST=$G/retry_$c.txt --output=$G/logs/gen_${c}_retry_%A_%a.out gen_gc.batch)
    echo "retry $c: $n runs, job $J" | tee -a jobids.txt
  fi
done
while squeue -h -u f007058 -n gcv7_gen | grep -q .; do sleep 60; done
for c in 47tuc m15; do $PY check_iso.py $c; done
echo "isochrones done $(date '+%F %T'): $(wc -l < complete_47tuc.txt) 47 Tuc and $(wc -l < complete_m15.txt) M15 runs complete"
du -sh iso_47tuc iso_m15
while :; do
  t=$(grep -c "all done" $B/tuc_final_W14v7/run.log 2>/dev/null); m=$(grep -c "all done" $B/m15_final_W14v7/run.log 2>/dev/null)
  [ "${t:-0}" -ge 1 ] && [ "${m:-0}" -ge 1 ] && break
  kill -0 "$(cat $B/m15_final_W14v7/driver.pid 2>/dev/null)" 2>/dev/null || { [ "${m:-0}" -ge 1 ] || { echo "m15 driver ended early"; break; }; }
  sleep 600
done
{ echo "W v1.4 + age head v7 vs DSEP4 Monte Carlo on (our pipeline, joint artificial-star errors)"
  echo "=== 47 Tuc (D17 = mu 13.15-13.45, E 0-0.05)"; cat $B/tuc_final_W14v7/compare_dsep4.txt 2>/dev/null
  echo "=== M15 (yingbox = mu 15.3-15.6, E 0.08-0.15)"; cat $B/m15_final_W14v7/compare_dsep4.txt 2>/dev/null; } > compare_W14v7.txt
cat compare_W14v7.txt
echo "all done $(date '+%F %T')"
