#!/bin/bash
# testset_d4 driver (2026-12-02): 100 Sobol physics sets x 80 masses of DSEP4 (Monte Carlo on, dsepX physics switches,
# patched cocoef guard), then pyeep 1.4 isochrones (1-14 Gyr) per set.
#  1. track workers: NP physics (240 minus my running physics CPUs) + NF free (32 minus running free) tasks of
#     worker.sbatch; wait until every unit has a status file or no worker is left; workers that logged "finished" but
#     stay RUNNING (spank-auks) are cancelled; resubmitted once if units remain;
#  2. isochrones: build_iso.sbatch array 0-99, at most 60 at a time (4 CPUs each = 240 physics);
#  3. summarize.py -> summary.txt / summary.csv.
# Log: driver.log. PID: driver.pid.
E=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
cd $E
echo $$ > driver.pid
NU=$(wc -l < units.txt)
done_units() { ls tracks/*/status/*.txt 2>/dev/null | wc -l; }
reap() { squeue -h -u f007058 -n "$1" -t R -o "%F %K" | while read -r A T; do f=logs/$2_${A}_${T}.out
  [ -f "$f" ] && grep -a -q "$3" "$f" && scancel "${A}_${T}" && echo "  reaped ${A}_${T} ($(date '+%F %T'))"; done; }
submit_workers() {
  NP=$((240 - $(squeue -u f007058 -h -t R -A physics -o '%C' | awk '{s+=$1} END {print s+0}')))
  NF=$((32 - $(squeue -u f007058 -h -t R -A free -o '%C' | awk '{s+=$1} END {print s+0}')))
  [ $NP -lt 10 ] && NP=10; [ $NF -lt 1 ] && NF=1
  J1=$(sbatch --parsable --account=physics --array=0-$((NP - 1)) --output=$E/logs/trk_%A_%a.out worker.sbatch)
  J2=$(sbatch --parsable --account=free --array=0-$((NF - 1)) --output=$E/logs/trk_%A_%a.out worker.sbatch)
  echo "$(date '+%F %T') track workers: physics $J1 ($NP), free $J2 ($NF)" | tee -a jobids.txt
}
echo "=== tracks $(date '+%F %T'): $NU units"
submit_workers; resub=0
while :; do
  sleep 300
  n=$(done_units)
  [ "$n" -ge "$NU" ] && break
  if ! squeue -h -u f007058 -n tsd4_trk | grep -q .; then
    if [ $resub -eq 0 ]; then echo "  workers gone with $n of $NU units ($(date '+%F %T')); clearing stale claims and resubmitting"
      for c in claims/*/; do u=$(basename $c); s=${u%_*}; m=${u#*_}; [ -f tracks/$s/status/$m.txt ] || rm -rf "${c:?}"; done
      submit_workers; resub=1
    else echo "  workers gone again with $n of $NU units; continuing to isochrones"; break; fi
  fi
  reap tsd4_trk trk "finished"
done
sleep 60; reap tsd4_trk trk "finished"
echo "tracks done $(date '+%F %T'): $(done_units) of $NU units"
$PY summarize.py | head -3
echo "=== isochrones $(date '+%F %T')"
until ! squeue -h -u f007058 -n tsd4_trk | grep -q .; do reap tsd4_trk trk "finished"; sleep 60; done
J=$(sbatch --parsable --array=0-99%60 build_iso.sbatch); echo "isochrone job $J" | tee -a jobids.txt
while squeue -h -u f007058 -n tsd4_iso | grep -q .; do sleep 60; done
echo "isochrones done $(date '+%F %T'): $(ls iso/*/checks.json 2>/dev/null | wc -l) of 100 sets"
$PY summarize.py > logs/summarize.out 2>&1; head -3 summary.txt
echo "all done $(date '+%F %T')"
