#!/bin/bash
# m15_final_W14v7_1000 (2026-12-04): M15 with W v1.4 (age head v7) isochrones for 1000 Monte Carlo sets, fitted with our
# pipeline (joint artificial-star errors, ridge cut, KS refinement with E in 0.001, bootstrap null, strict/shifted/scaled).
# The user asked for "M15 with 1000 sCMDs from W". Copy of ../m15_final_W14v7/run.sh (338 runs) with:
#  - runs: the first 1000 KTTAU 0/5 sets of M15/M15_var.tar (10001-11474; ALPHAC = 0 and deboercoef = 1 as the production
#    var files, ../../emul_W14/gc_v7/m15_1000/var; the 339 that exist in M15/dsep4/var are identical);
#  - isochrones: generated here first (gc_v7/gen_gc_iso.py --cluster m15w1000, 10-16 Gyr);
#  - grid extended because the 338-run W fit ran into its corner (15.0 Gyr, mu 15.30, E ~0.03): ages 10.0-16.0 in 0.1,
#    mu 15.15-15.60 in 0.01, E 0.00-0.12 in 0.01 (refinement in E steps of 0.001 via refine/setup_override.json);
#  - statistics with local copies of ../m15f_statistics.py and ../m15_best3_and_null.py (1000-run var directory, wider
#    bins): whole grid and Ying's box (_yingbox: mu 15.3-15.6, E 0.08-0.15); comparison with DSEP4 and the 338-run W fit.
# Log: run.log. PID: driver.pid.
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export SCMD_PYTHON=$PY HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1
B=/dartfs-hpc/scratch/f007058/scmd_tb
K=$B/ks_refine
O=$B/m15_final_W14v7_1000
V=$B/m15_final_W14v7_1000_refined
GC=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7
LIM=$O/m15_age_limits.json
export TUC_AGE_LIMITS=$LIM
echo $$ > $O/driver.pid
# wait for an array (job name $1, status function $2): done when nothing is claimed or todo, or the jobs are gone; if
# nothing is left to start (todo 0) and the status has not changed for 90 min, the stuck workers are cancelled.
stall_wait() {
  local name=$1 fn=$2 last="" t0 s
  t0=$(date +%s)
  while :; do
    s=$($fn)
    echo "$s" | grep -q "'claimed': 0, 'todo': 0" && break
    squeue -h -u f007058 -n $name | grep -q . || break
    if echo "$s" | grep -q "'todo': 0"; then
      if [ "$s" != "$last" ]; then last=$s; t0=$(date +%s)
      elif [ $(( $(date +%s) - t0 )) -gt 5400 ]; then echo "  stalled 90 min ($s): cancelling $name $(date '+%F %T')"; scancel -n $name -u f007058; sleep 30; break; fi
    fi
    sleep 120
  done
}
# drop from runs.txt the runs with any grid unit not refined (failed or stuck grid/refine units); runs_all.txt keeps all
drop_unrefined() {
  [ -f $O/runs_all.txt ] || cp $O/runs.txt $O/runs_all.txt
  $PY - <<PYEOF
import glob, os
O = "$O"
runs = [int(x) for x in open(f"{O}/runs.txt").read().split()]
bad = []
for r in runs:
    # expected units: every grid claim of the run (each unit is claimed when started) and every grid output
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
cd $O/code

echo "=== W isochrones for 1000 sets $(date '+%F %T')"
J1=$(sbatch --parsable --account=physics --array=0-59 --export=ALL,CLUSTER=m15w1000,NT=68,OFFSET=0 --output=$GC/logs/gen_m15w1000_%A_%a.out $GC/gen_gc.batch)
J2=$(sbatch --parsable --account=free --array=0-7 --export=ALL,CLUSTER=m15w1000,NT=68,OFFSET=60 --output=$GC/logs/gen_m15w1000_%A_%a.out $GC/gen_gc.batch)
echo "generation jobs $J1 $J2" | tee -a $O/jobids.txt
while squeue -h -u f007058 -n gcv7_gen | grep -q .; do sleep 60; done
(cd $GC && $PY check_iso.py m15w1000)
n=$(wc -l < $GC/incomplete_m15w1000.txt)
if [ "$n" -gt 0 ]; then
  cp $GC/incomplete_m15w1000.txt $GC/retry_m15w1000.txt; nt=$(( n < 60 ? n : 60 ))
  J=$(sbatch --parsable --account=physics --array=0-$((nt - 1)) --export=ALL,CLUSTER=m15w1000,NT=$nt,OFFSET=0,RUNLIST=$GC/retry_m15w1000.txt --output=$GC/logs/gen_m15w1000_retry_%A_%a.out $GC/gen_gc.batch)
  echo "retry $n runs: $J" | tee -a $O/jobids.txt
  while squeue -h -u f007058 -n gcv7_gen | grep -q .; do sleep 60; done
  (cd $GC && $PY check_iso.py m15w1000)
fi
[ -s $GC/complete_m15w1000.txt ] || { echo "no complete isochrones"; exit 1; }
cp $GC/complete_m15w1000.txt $O/runs.txt
echo "runs with complete W v7 isochrones: $(wc -l < $O/runs.txt)"
[ -s $O/refine/setup_override.json ] || { echo "no refine/setup_override.json"; exit 1; }
$PY $GC/age_limits_W.py "$GC/iso_m15w1000/{run}/isos/isochrones_example.txt" $O/runs.txt $LIM 16.0 10.0 || exit 1
NP=$((240 - $(squeue -u f007058 -h -t R -A physics -o '%C' | awk '{s+=$1} END {print s+0}')))
[ $NP -gt 240 ] && NP=240; [ $NP -lt 100 ] && NP=100
echo "physics workers: $NP (+ 32 free)"
echo "=== grid $(date '+%F %T')"
st() { $PY -m isochronetoolbox.scmd status --out $O --runs $O/runs.txt 2>/dev/null | tail -1; }
G1=$(sbatch --parsable --account=physics --array=0-$((NP - 1)) --job-name=m15W1k_scmd --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
G2=$(sbatch --parsable --account=free --array=0-31 --job-name=m15W1k_scmd --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
echo "grid jobs $G1 $G2 $(date '+%F %T')" | tee -a $O/jobids.txt
stall_wait m15W1k_scmd st
sleep 60; scancel -n m15W1k_scmd -u f007058 2>/dev/null; sleep 20
echo "grid done $(date '+%F %T')"; st
$PY -m isochronetoolbox.scmd collect --out $O 2>&1 | grep -v Warn

echo "=== refinement $(date '+%F %T')"
mkdir -p $O/refine/logs $O/refine/claims
rs() { $PY $K/refine.py $O status 2>/dev/null | tail -1; }
R1=$(sbatch --parsable --export=ALL --account=physics --array=0-$((NP - 1)) --job-name=m15W1k_refine --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $LIM)
R2=$(sbatch --parsable --export=ALL --account=free --array=0-31 --job-name=m15W1k_refine --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $LIM)
echo "refine jobs $R1 $R2" | tee -a $O/jobids.txt
stall_wait m15W1k_refine rs
sleep 30; scancel -n m15W1k_refine -u f007058 2>/dev/null
echo "refinement done $(date '+%F %T')"; rs
drop_unrefined
$PY $K/refine.py $O merge || exit 1

echo "=== bootstrap $(date '+%F %T')"
mkdir -p $V/logs $V/analysis
cp $O/setup.json $O/runs.txt $V/
$PY -c "import json; s = json.load(open('$V/setup.json')); s.update(json.load(open('$O/refine/setup_override.json'))); json.dump(s, open('$V/setup.json', 'w'), indent=1)"
ln -sfn $O/code $V/code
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
NT=$((NP + 32))
echo "bootstrap cell $CELL ($NT tasks)"
B1=$(sbatch --parsable --export=ALL --account=physics --array=0-$((NP - 1)) --time=03:00:00 --output=$V/logs/boot_%A_%a.out --job-name=boot_m15W1k scripts/scmd_bootstrap.sbatch $V --cell $CELL --n 10000 --ntasks $NT --task-offset 0 --fresh-reference)
B2=$(sbatch --parsable --export=ALL --account=free --array=0-31 --time=03:00:00 --output=$V/logs/boot_%A_%a.out --job-name=boot_m15W1k scripts/scmd_bootstrap.sbatch $V --cell $CELL --n 10000 --ntasks $NT --task-offset $NP --fresh-reference)
echo "bootstrap jobs $B1 $B2" | tee -a $V/jobids.txt $O/jobids.txt
until [ "$(ls $V/bootstrap/part_*.csv 2>/dev/null | wc -l)" -ge $NT ]; do
    squeue -h -u f007058 -n boot_m15W1k | grep -q . || break
    sleep 60
done
sleep 30; scancel -n boot_m15W1k -u f007058 2>/dev/null
echo "bootstrap done $(date '+%F %T'): $(ls $V/bootstrap/part_*.csv 2>/dev/null | wc -l) parts"

echo "=== statistics $(date '+%F %T')"
$PY -m isochronetoolbox.scmd bootstrap-collect --out $V 2>&1 | grep -v Warn
echo "--- whole grid: mu 15.15-15.60, E 0.000-0.120, 10-16 Gyr"
$PY $O/m15f_statistics_1000.py $V 2>&1 | grep -v Warn
echo "--- Ying's M15 box: mu 15.3-15.6, E 0.08-0.15"
EVI_MIN=0.08 EVI_MAX=0.15 MU_MIN=15.3 MU_MAX=15.6 POST_SUFFIX=_yingbox $PY $O/m15f_statistics_1000.py $V 2>&1 | grep -v Warn
$PY $O/m15_best3_and_null_1000.py $V "W v1.4, age head v7, 1000 sets" 2>&1 | grep -v Warn
$PY $B/refined_plots.py $V $LIM "M15, W v1.4 (age head v7), 1000 sets" 2>&1 | grep -v Warn
echo "--- age posteriors: DSEP4 Monte Carlo on (500 runs; 338 KTTAU 0/5), W v7 338 runs, W v7 1000 runs (extended grid)"
for p in strict strict_yingbox shifted shifted_yingbox scaled scaled_yingbox; do
  for g in $B/m15_final_mc_refined $B/m15_final_mc_k05 $B/m15_final_W14v7_refined $V; do
    f=$g/posterior_$p/posterior_summary.csv
    [ -s $f ] && awk -F, -v p=$p -v g=$(basename $g) '$1=="age" {printf "%-16s %-24s mean %.2f median %.2f sd %.2f  16-84%% %.2f-%.2f  runs %s\n", p, g, $2, $3, $7, $5, $6, $9}' $f
  done
done | tee $O/compare_dsep4.txt
echo "all done $(date '+%F %T')"
