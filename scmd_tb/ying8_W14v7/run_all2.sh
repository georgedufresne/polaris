#!/bin/bash
# ying8_W14v7 driver (2026-12-07): W v1.4 (age head v7) fits of the six other clusters of Ying et al. 2025 (ApJ 987, 52),
# 1000 Monte Carlo sets each, with our pipeline -- per cluster the steps of ../m15_final_W14v7_1000/run.sh:
#   completeness check of the W isochrones (one retry) -> age limits (8-17 Gyr) -> grid (stage 2 + 3) -> KS refinement
#   (E in 0.001) -> drop runs with failed units -> merge -> bootstrap null (10,000 fresh references at the best cell) ->
#   strict / shifted / scaled posteriors -> plots -> summary line next to Ying's Table 7.
# Generation (emul_W14/gc_v7/gen_gc.batch, jobs in jobids.txt) runs first; the grids wait for all of it, so the CPU limits
# (240 physics + 32 free) hold. Clusters in order of cost. Log: run_all2.log; PID: driver.pid. Do not edit while running.
# run_all2.sh (2026-12-08) = run_all.sh with two fixes, after the first driver waited 7.5 h on a finished NGC 4147 grid:
#  - stage completion read from the status summary (grid: first line; refine: its dict), and a stage counts as finished
#    when nothing is left to do or running except failed units (the old "tail -1" saw a failed-unit line, and the 70
#    workers that had finished hung at exit in the Kerberos epilog, "spank-auks: Unable to destroy ccache", so squeue
#    never emptied);
#  - finished stages are skipped (grid with nothing left, refinement merged, bootstrap parts complete), so the driver can
#    be restarted.
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export SCMD_PYTHON=$PY HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1
B=/dartfs-hpc/scratch/f007058/scmd_tb
K=$B/ks_refine
E=$B/ying8_W14v7
GC=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7
echo $$ > $E/driver.pid
# Ying et al. 2025 Table 7, 2D KS ages
declare -A YING=([NGC4147]="12.48 +- 0.54" [NGC5053]="13.14 +- 0.54" [NGC5466]="11.82 +- 0.73" [NGC6362]="11.61 +- 0.98"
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
  (cd $GC && $PY check_iso.py ${KEY}w1000)
  n=$(wc -l < $GC/incomplete_${KEY}w1000.txt)
  if [ "$n" -gt 0 ]; then
    cp $GC/incomplete_${KEY}w1000.txt $GC/retry_${KEY}w1000.txt; nt=$(( n < 60 ? n : 60 ))
    J=$(sbatch --parsable --account=physics --array=0-$((nt - 1)) --time=12:00:00 --export=ALL,CLUSTER=${KEY}w1000,NT=$nt,OFFSET=0,RUNLIST=$GC/retry_${KEY}w1000.txt --output=$GC/logs/gen_${KEY}w1000_retry_%A_%a.out $GC/gen_gc.batch)
    echo "retry $n runs: $J" | tee -a $E/jobids.txt
    while squeue -h -u f007058 -j $J 2>/dev/null | grep -q .; do sleep 60; done
    (cd $GC && $PY check_iso.py ${KEY}w1000)
  fi
  [ -s $GC/complete_${KEY}w1000.txt ] || { echo "$CL: no complete isochrones"; return 1; }
  cp $GC/complete_${KEY}w1000.txt $O/runs.txt
  echo "runs with complete W v7 isochrones: $(wc -l < $O/runs.txt)"
  $PY $GC/age_limits_W.py "$GC/iso_${KEY}w1000/{run}/isos/isochrones_example.txt" $O/runs.txt $LIM 17.0 8.0 || return 1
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
  $PY $E/ying8_statistics.py $V $CL 2>&1 | grep -v Warn | tee $V/statistics.txt
  $PY $E/ying8_best3_and_null.py $V $CL "W v1.4, age head v7, 1000 sets" 2>&1 | grep -v Warn
  $PY $B/refined_plots.py $V $LIM "$CL, W v1.4 (age head v7), 1000 sets" 2>&1 | grep -v Warn
  for p in strict shifted scaled; do
    f=$V/posterior_$p/posterior_summary.csv
    [ -s $f ] && awk -F, -v p=$p -v c=$CL -v y="${YING[$CL]}" '$1=="age" {printf "%-8s %-8s age mean %.2f median %.2f sd %.2f  16-84%% %.2f-%.2f  runs %s   | Ying 2D KS %s\n", c, p, $2, $3, $7, $5, $6, $9, y}' $f
  done | tee -a $E/summary.txt
  echo "$CL done $(date '+%F %T')"
}

echo "=== waiting for the W generation jobs $(date '+%F %T')"
while squeue -h -u f007058 -n gcv7_gen | grep -q .; do sleep 120; done
echo "generation finished $(date '+%F %T')"
for c in "NGC4147 ngc4147" "NGC5053 ngc5053" "NGC5466 ngc5466" "NGC6362 ngc6362" "M55 m55" "M30 m30"; do
  grep -q "^${c%% *} " $E/summary.txt 2>/dev/null && { echo "${c%% *} already in summary.txt"; continue; }
  fit_cluster $c || echo "$c FAILED $(date '+%F %T')"
done
echo "all done $(date '+%F %T')"
