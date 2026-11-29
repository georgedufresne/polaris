#!/bin/bash
# tuc_final_W14v7: the 47 Tuc fit of ../tuc_final_mc (our pipeline: joint "nearest" artificial-star errors, ridge cut,
# KS refinement with E in 0.001, bootstrap null, strict/shifted/scaled) with one change: the isochrones are W v1.4
# emulations with age head v7 (../../emul_W14/gc_v7/iso_47tuc, gen_gc_iso.py) of the same var files.
# Runs: the KTTAU 0/5 runs (W's training has KTTAU 0 and 5 only) whose W files are complete (gc_v7/complete_47tuc.txt).
# Baselines: ../tuc_final_mc_refined (DSEP4, all 996 runs) and ../tuc_final_mc_k05 (DSEP4, the same KTTAU 0/5 runs).
# setup.json = ../tuc_final_mc/setup.json with only "iso" changed; code/ = a copy of ../tuc_final_mc/code (identical);
# refine/setup_override.json copied (E 0.000-0.050 in 0.001).
#  0. wait for gc_v7/driver.sh to log "isochrones done"
#  1. runs.txt; age limits (gc_v7/age_limits_W.py, top 14.0); grid: physics NP + free 32 workers; collect
#  2. KS refinement; merge   3. ../tuc_final_W14v7_refined: bootstrap   4. statistics: whole, _D17, _D17conv; comparison
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export SCMD_PYTHON=$PY HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1
S=/dartfs-hpc/scratch/f007058
B=$S/scmd_tb
K=$B/ks_refine
O=$B/tuc_final_W14v7
V=$B/tuc_final_W14v7_refined
GC=$S/emul_W14/gc_v7
LIM=$O/tuc_age_limits_W14v7.json
export TUC_AGE_LIMITS=$LIM
echo $$ > $O/driver.pid
cd $O/code

echo "=== waiting for the W v7 isochrones $(date '+%F %T')"
until grep -q "isochrones done" $GC/driver.log 2>/dev/null; do
  kill -0 "$(cat $GC/driver.pid 2>/dev/null)" 2>/dev/null || { echo "gc_v7 driver ended without 'isochrones done'"; exit 1; }
  sleep 120
done
cp $GC/complete_47tuc.txt $O/runs.txt
echo "runs with complete W v7 isochrones (KTTAU 0/5): $(wc -l < $O/runs.txt)"
[ -s $O/refine/setup_override.json ] || { echo "no refine/setup_override.json"; exit 1; }
$PY $GC/age_limits_W.py "$GC/iso_47tuc/{run}/isos/isochrones_example.txt" $O/runs.txt $LIM 14.0 || exit 1
NP=$((240 - $(squeue -u f007058 -h -t R -A physics -o '%C' | awk '{s+=$1} END {print s+0}')))
[ $NP -gt 240 ] && NP=240; [ $NP -lt 100 ] && NP=100
echo "physics workers: $NP (+ 32 free)"

echo "=== grid $(date '+%F %T')"
st() { $PY -m isochronetoolbox.scmd status --out $O --runs $O/runs.txt 2>/dev/null | tail -1; }
G1=$(sbatch --parsable --account=physics --array=0-$((NP - 1)) --job-name=tucW_scmd --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
G2=$(sbatch --parsable --account=free --array=0-31 --job-name=tucW_scmd --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
echo "grid jobs $G1 $G2 $(date '+%F %T')" | tee -a $O/jobids.txt
until st | grep -q "'claimed': 0, 'todo': 0" || ! squeue -h -u f007058 -n tucW_scmd | grep -q .; do sleep 120; done
sleep 60; scancel -n tucW_scmd -u f007058 2>/dev/null; sleep 20
echo "grid done $(date '+%F %T')"; st
$PY -m isochronetoolbox.scmd collect --out $O 2>&1 | grep -v Warn

echo "=== refinement $(date '+%F %T')"
mkdir -p $O/refine/logs $O/refine/claims
rs() { $PY $K/refine.py $O status 2>/dev/null | tail -1; }
R1=$(sbatch --parsable --export=ALL --account=physics --array=0-$((NP - 1)) --job-name=tucW_refine --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $LIM)
R2=$(sbatch --parsable --export=ALL --account=free --array=0-31 --job-name=tucW_refine --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $LIM)
echo "refine jobs $R1 $R2" | tee -a $O/jobids.txt
until rs | grep -q "'claimed': 0, 'todo': 0" || ! squeue -h -u f007058 -n tucW_refine | grep -q .; do sleep 120; done
sleep 30; scancel -n tucW_refine -u f007058 2>/dev/null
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
B1=$(sbatch --parsable --export=ALL --account=physics --array=0-$((NP - 1)) --time=04:00:00 --output=$V/logs/boot_%A_%a.out --job-name=boot_tucW scripts/scmd_bootstrap.sbatch $V --cell $CELL --n 10000 --ntasks $NT --task-offset 0 --fresh-reference)
B2=$(sbatch --parsable --export=ALL --account=free --array=0-31 --time=04:00:00 --output=$V/logs/boot_%A_%a.out --job-name=boot_tucW scripts/scmd_bootstrap.sbatch $V --cell $CELL --n 10000 --ntasks $NT --task-offset $NP --fresh-reference)
echo "bootstrap jobs $B1 $B2" | tee -a $V/jobids.txt $O/jobids.txt
until [ "$(ls $V/bootstrap/part_*.csv 2>/dev/null | wc -l)" -ge $NT ]; do
    squeue -h -u f007058 -n boot_tucW | grep -q . || break
    sleep 60
done
sleep 30; scancel -n boot_tucW -u f007058 2>/dev/null
echo "bootstrap done $(date '+%F %T'): $(ls $V/bootstrap/part_*.csv 2>/dev/null | wc -l) parts"

echo "=== statistics $(date '+%F %T')"
$PY -m isochronetoolbox.scmd bootstrap-collect --out $V 2>&1 | grep -v Warn
echo "--- whole grid: mu 13.15-13.55, E 0.000-0.050"
$PY $B/tucf_statistics.py $V 2>&1 | grep -v Warn
echo "--- distance prior (D17): mu 13.15-13.45, E 0-0.05"
MU_MIN=13.15 MU_MAX=13.45 EVI_MIN=0 EVI_MAX=0.05 POST_SUFFIX=_D17 $PY $B/tucf_statistics.py $V 2>&1 | grep -v Warn
echo "--- box converted: mu 13.15-13.45, E 0-0.039"
MU_MIN=13.15 MU_MAX=13.45 EVI_MIN=0 EVI_MAX=0.039 POST_SUFFIX=_D17conv $PY $B/tucf_statistics.py $V 2>&1 | grep -v Warn
$PY $B/best3_and_null.py $V "W v1.4, age head v7" 2>&1 | grep -v Warn
$PY $B/refined_plots.py $V $LIM "47 Tuc, W v1.4 (age head v7) isochrones" 2>&1 | grep -v Warn
echo "--- age posteriors: DSEP4 Monte Carlo on (all runs; KTTAU 0/5 runs) vs W v1.4 age head v7 (KTTAU 0/5 runs)"
for p in strict strict_D17 shifted shifted_D17 scaled scaled_D17; do
  for g in $B/tuc_final_mc_refined $B/tuc_final_mc_k05 $V; do
    f=$g/posterior_$p/posterior_summary.csv
    [ -s $f ] && awk -F, -v p=$p -v g=$(basename $g) '$1=="age" {printf "%-12s %-24s mean %.2f median %.2f sd %.2f  16-84%% %.2f-%.2f  runs %s\n", p, g, $2, $3, $7, $5, $6, $9}' $f
  done
done | tee $O/compare_dsep4.txt
echo "all done $(date '+%F %T')"
