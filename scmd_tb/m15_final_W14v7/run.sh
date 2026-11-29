#!/bin/bash
# m15_final_W14v7: the M15 fit of ../m15_final_mc (our pipeline, joint artificial-star errors) with one change: W v1.4
# isochrones with age head v7 (../../emul_W14/gc_v7/iso_m15) of the same var files, KTTAU 0/5 runs with complete files.
# Baselines: ../m15_final_mc_refined (DSEP4, all 500 runs) and ../m15_final_mc_k05 (DSEP4, the same KTTAU 0/5 runs).
# setup.json = ../m15_final_mc/setup.json with only "iso" changed; code/ copied (identical); refine override copied
# (E 0.000-0.120 in 0.001). Starts after ../tuc_final_W14v7/run.sh ("all done"), so the two grids share the CPUs in turn.
#  1. runs, age limits (top 15.0), grid NP + 32; 2. refinement; 3. ../m15_final_W14v7_refined bootstrap;
#  4. statistics: whole grid and _yingbox (Ying's M15 prior: mu 15.3-15.6, E 0.08-0.15); comparison
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export SCMD_PYTHON=$PY HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1
B=/dartfs-hpc/scratch/f007058/scmd_tb
K=$B/ks_refine
O=$B/m15_final_W14v7
V=$B/m15_final_W14v7_refined
GC=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7
LIM=$O/m15_age_limits_W14v7.json
export TUC_AGE_LIMITS=$LIM
echo $$ > $O/driver.pid
cd $O/code

echo "=== waiting for ../tuc_final_W14v7/run.sh $(date '+%F %T')"
until grep -q "all done" $B/tuc_final_W14v7/run.log 2>/dev/null; do
  kill -0 "$(cat $B/tuc_final_W14v7/driver.pid 2>/dev/null)" 2>/dev/null || break
  sleep 300
done
until ! squeue -h -u f007058 -n tucW_scmd,tucW_refine,boot_tucW | grep -q .; do sleep 120; done
[ -s $GC/complete_m15.txt ] || { echo "no gc_v7/complete_m15.txt"; exit 1; }
cp $GC/complete_m15.txt $O/runs.txt
echo "runs with complete W v7 isochrones (KTTAU 0/5): $(wc -l < $O/runs.txt)"
[ -s $O/refine/setup_override.json ] || { echo "no refine/setup_override.json"; exit 1; }
$PY $GC/age_limits_W.py "$GC/iso_m15/{run}/isos/isochrones_example.txt" $O/runs.txt $LIM 15.0 || exit 1
NP=$((240 - $(squeue -u f007058 -h -t R -A physics -o '%C' | awk '{s+=$1} END {print s+0}')))
[ $NP -gt 240 ] && NP=240; [ $NP -lt 100 ] && NP=100
echo "physics workers: $NP (+ 32 free)"
echo "=== grid $(date '+%F %T')"
st() { $PY -m isochronetoolbox.scmd status --out $O --runs $O/runs.txt 2>/dev/null | tail -1; }
G1=$(sbatch --parsable --account=physics --array=0-$((NP - 1)) --job-name=m15W_scmd --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
G2=$(sbatch --parsable --account=free --array=0-31 --job-name=m15W_scmd --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
echo "grid jobs $G1 $G2 $(date '+%F %T')" | tee -a $O/jobids.txt
until st | grep -q "'claimed': 0, 'todo': 0" || ! squeue -h -u f007058 -n m15W_scmd | grep -q .; do sleep 120; done
sleep 60; scancel -n m15W_scmd -u f007058 2>/dev/null; sleep 20
echo "grid done $(date '+%F %T')"; st
$PY -m isochronetoolbox.scmd collect --out $O 2>&1 | grep -v Warn

echo "=== refinement $(date '+%F %T')"
mkdir -p $O/refine/logs $O/refine/claims
rs() { $PY $K/refine.py $O status 2>/dev/null | tail -1; }
R1=$(sbatch --parsable --export=ALL --account=physics --array=0-$((NP - 1)) --job-name=m15W_refine --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $LIM)
R2=$(sbatch --parsable --export=ALL --account=free --array=0-31 --job-name=m15W_refine --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $LIM)
echo "refine jobs $R1 $R2" | tee -a $O/jobids.txt
until rs | grep -q "'claimed': 0, 'todo': 0" || ! squeue -h -u f007058 -n m15W_refine | grep -q .; do sleep 120; done
sleep 30; scancel -n m15W_refine -u f007058 2>/dev/null
echo "refinement done $(date '+%F %T')"; rs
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
B1=$(sbatch --parsable --export=ALL --account=physics --array=0-$((NP - 1)) --time=03:00:00 --output=$V/logs/boot_%A_%a.out --job-name=boot_m15W scripts/scmd_bootstrap.sbatch $V --cell $CELL --n 10000 --ntasks $NT --task-offset 0 --fresh-reference)
B2=$(sbatch --parsable --export=ALL --account=free --array=0-31 --time=03:00:00 --output=$V/logs/boot_%A_%a.out --job-name=boot_m15W scripts/scmd_bootstrap.sbatch $V --cell $CELL --n 10000 --ntasks $NT --task-offset $NP --fresh-reference)
echo "bootstrap jobs $B1 $B2" | tee -a $V/jobids.txt $O/jobids.txt
until [ "$(ls $V/bootstrap/part_*.csv 2>/dev/null | wc -l)" -ge $NT ]; do
    squeue -h -u f007058 -n boot_m15W | grep -q . || break
    sleep 60
done
sleep 30; scancel -n boot_m15W -u f007058 2>/dev/null
echo "bootstrap done $(date '+%F %T'): $(ls $V/bootstrap/part_*.csv 2>/dev/null | wc -l) parts"

echo "=== statistics $(date '+%F %T')"
$PY -m isochronetoolbox.scmd bootstrap-collect --out $V 2>&1 | grep -v Warn
echo "--- whole grid: mu 15.30-15.60, E 0.000-0.120"
$PY $B/m15f_statistics.py $V 2>&1 | grep -v Warn
echo "--- Ying's M15 box: mu 15.3-15.6, E 0.08-0.15"
EVI_MIN=0.08 EVI_MAX=0.15 MU_MIN=15.3 MU_MAX=15.6 POST_SUFFIX=_yingbox $PY $B/m15f_statistics.py $V 2>&1 | grep -v Warn
$PY $B/m15_best3_and_null.py $V "W v1.4, age head v7" 2>&1 | grep -v Warn
$PY $B/refined_plots.py $V $LIM "M15, W v1.4 (age head v7) isochrones" 2>&1 | grep -v Warn
echo "--- age posteriors: DSEP4 Monte Carlo on (all runs; KTTAU 0/5 runs) vs W v1.4 age head v7 (KTTAU 0/5 runs)"
for p in strict strict_yingbox shifted shifted_yingbox scaled scaled_yingbox; do
  for g in $B/m15_final_mc_refined $B/m15_final_mc_k05 $V; do
    f=$g/posterior_$p/posterior_summary.csv
    [ -s $f ] && awk -F, -v p=$p -v g=$(basename $g) '$1=="age" {printf "%-16s %-24s mean %.2f median %.2f sd %.2f  16-84%% %.2f-%.2f  runs %s\n", p, g, $2, $3, $7, $5, $6, $9}' $f
  done
done | tee $O/compare_dsep4.txt
echo "all done $(date '+%F %T')"
