#!/bin/bash
# run_test_4147yingiso.sh (2026-12-08): one-change test, NGC 4147 with M. Ying's own isochrones (his Zenodo HDF5,
# tests/convert_ying_iso.py) in our pipeline, same 983 runs and settings as fits/NGC4147 (only iso, iso_format and his
# 41 ages differ). Waits for the conversion (main driver paused, NGC 5053 grid stopped and released), runs grid -> refinement -> bootstrap -> posteriors in
# fits/NGC4147_yingiso(_refined), then restarts run_all2.sh. Functions copied from run_all2.sh. Log: run_test_4147yingiso.log.
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export SCMD_PYTHON=$PY HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1
B=/dartfs-hpc/scratch/f007058/scmd_tb
K=$B/ks_refine
E=$B/ying8_W14v7
GC=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7
echo $$ > $E/driver_test.pid
# Ying et al. 2025 Table 7, 2D KS ages
declare -A YING=([NGC4147_yingiso]="12.48 +- 0.54" [NGC4147]="12.48 +- 0.54" [NGC5053]="13.14 +- 0.54" [NGC5466]="11.82 +- 0.73" [NGC6362]="11.61 +- 0.98"
                 [M55]="12.22 +- 0.56" [M30]="12.57 +- 0.54")

stall_wait() {   # job name, status function (prints "FINISHED" when nothing is left but failed units)
  local name=$1 fn=$2 last="" t0 s
  t0=$(date +%s)
  while :; do
    s=$($fn)
    echo "$s" | grep -q FINISHED && break
    squeue -h -u f007058 -n $name | grep -q . || break
    if echo "$s" | grep -q "todo 0"; then
      if [ "$s" != "$last" ]; then last=$s; t0=$(date +%s)
      elif [ $(( $(date +%s) - t0 )) -gt 5400 ]; then echo "  stalled 90 min ($s): cancelling $name $(date '+%F %T')"; scancel -n $name -u f007058; sleep 30; break; fi
    fi
    sleep 120
  done
}

# grid status: "done D claimed C failed F todo T", plus FINISHED when T = 0 and every claim without output failed
grid_status() {
  (cd $O/code && $PY -m isochronetoolbox.scmd status --out $O --runs $O/runs.txt 2>/dev/null) | $PY -c "
import ast, sys
lines = sys.stdin.read().splitlines()
d = ast.literal_eval(lines[0]); f = sum('FAILED' in l for l in lines[1:])
print(f\"done {d['done']} claimed {d['claimed']} failed {f} todo {d['todo']}\" + (' FINISHED' if d['todo'] == 0 and d['claimed'] == f else ''))"
}
refine_status() {
  $PY $K/refine.py $O status 2>/dev/null | tail -1 | $PY -c "
import ast, sys
d = ast.literal_eval(sys.stdin.read().strip())
print(f\"done {d['done']} claimed {d['claimed']} failed {d.get('errors', 0)} todo {d['todo']}\" + (' FINISHED' if d['todo'] == 0 and d['claimed'] <= d.get('errors', 0) else ''))"
}

drop_unrefined() {   # as ../m15_final_W14v7_1000/run.sh, for $O
  [ -f $O/runs_all.txt ] || cp $O/runs.txt $O/runs_all.txt
  $PY - <<PYEOF
import glob, os
O = "$O"
runs = [int(x) for x in open(f"{O}/runs.txt").read().split()]
bad = []
for r in runs:
    keys = {os.path.basename(d) for d in glob.glob(f"{O}/claims/{r}_*")}
    keys |= {os.path.basename(f)[:-7] for f in glob.glob(f"{O}/units/{r}/*.ks.csv")}
    if not keys or any(not os.path.exists(f"{O}/units/{r}/{k}.ks.csv") or not os.path.exists(f"{O}/refine/units/{r}/{k}.csv")
                       for k in keys):
        bad.append(r)
open(f"{O}/runs.txt", "w").write("".join(f"{r}\\n" for r in runs if r not in bad))
open(f"{O}/runs_dropped.txt", "a").write("".join(f"{r}\\n" for r in bad))
print(f"runs with a failed or unrefined unit dropped: {len(bad)} {bad}; runs left {len(runs) - len(bad)}")
PYEOF
}

physics_free() {   # physics CPUs not in use by our running jobs, 100-240
  local n=$((240 - $(squeue -u f007058 -h -t R -A physics -o '%C' | awk '{s+=$1} END {print s+0}')))
  [ $n -gt 240 ] && n=240; [ $n -lt 100 ] && n=100; echo $n
}

fit_cluster() {
  CL=$1; KEY=$2
  O=$E/fits/$CL; V=$E/fits/${CL}_refined; LIM=$O/age_limits.json
  export TUC_AGE_LIMITS=$LIM
  echo "################ $CL $(date '+%F %T')"
  cp $E/iso_ying/NGC4147/age_limits_ying.json $LIM
  echo "runs: $(wc -l < $O/runs.txt); age limits from tests/convert_ying_iso.py"
  mkdir -p $O/logs
  cd $O/code
  st() { grid_status; }
  if st | grep -q FINISHED; then
    echo "=== grid already finished: $(st)"
  else
  NP=$(physics_free)
  echo "=== grid $(date '+%F %T'): $NP physics + 32 free workers"
  G1=$(sbatch --parsable --account=physics --array=0-$((NP - 1)) --job-name=${KEY}_scmd --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
  G2=$(sbatch --parsable --account=free --array=0-31 --job-name=${KEY}_scmd --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
  echo "$CL grid jobs $G1 $G2 $(date '+%F %T')" | tee -a $E/jobids.txt
  stall_wait ${KEY}_scmd st
  sleep 60; scancel -n ${KEY}_scmd -u f007058 2>/dev/null; sleep 20
  fi
  echo "grid done $(date '+%F %T'): $(st)"
  $PY -m isochronetoolbox.scmd collect --out $O 2>&1 | grep -v Warn

  mkdir -p $O/refine/logs $O/refine/claims
  rs() { refine_status; }
  if [ -s $O/combined_2d_ks_results_refined.csv ]; then
    echo "=== refinement already merged"
  else
  echo "=== refinement $(date '+%F %T')"
  NP=$(physics_free)
  R1=$(sbatch --parsable --export=ALL --account=physics --array=0-$((NP - 1)) --job-name=${KEY}_refine --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $LIM)
  R2=$(sbatch --parsable --export=ALL --account=free --array=0-31 --job-name=${KEY}_refine --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $LIM)
  echo "$CL refine jobs $R1 $R2" | tee -a $E/jobids.txt
  stall_wait ${KEY}_refine rs
  sleep 30; scancel -n ${KEY}_refine -u f007058 2>/dev/null
  echo "refinement done $(date '+%F %T'): $(rs)"
  drop_unrefined
  $PY $K/refine.py $O merge || return 1
  fi

  echo "=== bootstrap $(date '+%F %T')"
  mkdir -p $V/logs $V/analysis
  cp $O/setup.json $O/runs.txt $V/
  $PY -c "import json; s = json.load(open('$V/setup.json')); s.update(json.load(open('$O/refine/setup_override.json'))); json.dump(s, open('$V/setup.json', 'w'), indent=1)"
  ln -sfn $B/m15_final_W14v7_1000/code $V/code
  cp $O/combined_2d_ks_results_refined.csv $V/combined_2d_ks_results.csv
  CELL=$($PY - <<PYEOF
import json, pandas as pd
lim = {int(k): v for k, v in json.load(open("$LIM")).items()}
g = pd.read_csv("$V/combined_2d_ks_results.csv")
g = g[g.age_gyr < g.simulation_id.map(lim) - 1e-6]
r = g.loc[g.ks_statistic.idxmin()]
print(f"{int(r.simulation_id)}:{r.age_gyr:.4f}:{r.distance_modulus:.4f}:{r.extinction_ebv:.4f}")
PYEOF
)
  NP=$(physics_free); NT=$((NP + 32))
  if [ -s $V/bootstrap_2d_ks_results.csv ]; then
    echo "bootstrap already collected"
  else
  echo "bootstrap cell $CELL ($NT tasks)"
  cd $O/code
  B1=$(sbatch --parsable --export=ALL --account=physics --array=0-$((NP - 1)) --time=03:00:00 --output=$V/logs/boot_%A_%a.out --job-name=${KEY}_boot scripts/scmd_bootstrap.sbatch $V --cell $CELL --n 10000 --ntasks $NT --task-offset 0 --fresh-reference)
  B2=$(sbatch --parsable --export=ALL --account=free --array=0-31 --time=03:00:00 --output=$V/logs/boot_%A_%a.out --job-name=${KEY}_boot scripts/scmd_bootstrap.sbatch $V --cell $CELL --n 10000 --ntasks $NT --task-offset $NP --fresh-reference)
  echo "$CL bootstrap jobs $B1 $B2" | tee -a $E/jobids.txt
  until [ "$(ls $V/bootstrap/part_*.csv 2>/dev/null | wc -l)" -ge $NT ]; do
    squeue -h -u f007058 -n ${KEY}_boot | grep -q . || break
    sleep 60
  done
  sleep 30; scancel -n ${KEY}_boot -u f007058 2>/dev/null
  echo "bootstrap done $(date '+%F %T'): $(ls $V/bootstrap/part_*.csv 2>/dev/null | wc -l) parts"
  $PY -m isochronetoolbox.scmd bootstrap-collect --out $V 2>&1 | grep -v Warn
  fi

  echo "=== statistics $(date '+%F %T')"
  $PY $E/ying8_statistics.py $V ${CL%_yingiso} 2>&1 | grep -v Warn | tee $V/statistics.txt
  $PY $E/ying8_best3_and_null.py $V ${CL%_yingiso} "Ying isochrones, our pipeline" 2>&1 | grep -v Warn
  $PY $B/refined_plots.py $V $LIM "$CL, W v1.4 (age head v7), 1000 sets" 2>&1 | grep -v Warn
  for p in strict shifted scaled; do
    f=$V/posterior_$p/posterior_summary.csv
    [ -s $f ] && awk -F, -v p=$p -v c=$CL -v y="${YING[$CL]}" '$1=="age" {printf "%-8s %-8s age mean %.2f median %.2f sd %.2f  16-84%% %.2f-%.2f  runs %s   | Ying 2D KS %s\n", c, p, $2, $3, $7, $5, $6, $9, y}' $f
  done | tee -a $E/summary_tests.txt
  echo "$CL done $(date '+%F %T')"
}


echo "=== waiting for the isochrone conversion (job name ying8_conv) $(date '+%F %T')"
while squeue -h -u f007058 -n ying8_conv | grep -q .; do sleep 30; done
n=$(ls -d $E/iso_ying/NGC4147/*/ 2>/dev/null | wc -l)
echo "converted runs: $n of $(wc -l < $E/fits/NGC4147_yingiso/runs.txt); $(cat $E/logs/convert_ying_iso_NGC4147_*.out 2>/dev/null | tail -1)"
[ "$n" -ge 980 ] || { echo "conversion incomplete"; exit 1; }
fit_cluster NGC4147_yingiso n4147y || echo "NGC4147_yingiso FAILED $(date '+%F %T')"
echo "test done $(date '+%F %T'); restarting run_all2.sh"
cd $E && setsid nohup bash run_all2.sh >> run_all2.log 2>&1 < /dev/null &
