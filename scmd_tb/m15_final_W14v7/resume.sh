#!/bin/bash
# resume.sh (2026-11-30): run.sh stopped at "refine.py merge": grid unit 10029_8.9-9.7 failed (W isochrone points at the
# RGB tip outside the BC table -> NaN magnitudes from the mass interpolation -> NearestErrors.draw raised, as runs
# 10076/10426 of ../tuc_final_W14v7). 10029 is a poor DSEP4 fit (best KS 0.0264; strict cut 0.0154), so it is left out:
# runs.txt = runs_339.txt minus 10029 (338 runs); ../m15_final_mc_k05 rebuilt on the same 338 runs. No code change.
# 17 refinement tasks that had logged "end" but stayed RUNNING (spank-auks crash) were cancelled (zombies_cancelled.txt).
# This is run.sh from the merge on. It waits for the 47 Tuc bootstrap (boot_tucW), then uses 240/32 minus my running
# physics/free CPUs.
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export SCMD_PYTHON=$PY HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1
B=/dartfs-hpc/scratch/f007058/scmd_tb
K=$B/ks_refine
O=$B/m15_final_W14v7
V=$B/m15_final_W14v7_refined
GC=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7
LIM=$O/m15_age_limits_W14v7.json
export TUC_AGE_LIMITS=$LIM
echo $$ > $O/resume.pid
cd $O/code
until ! squeue -h -u f007058 -n boot_tucW | grep -q .; do sleep 60; done
NP=$((240 - $(squeue -u f007058 -h -t R -A physics -o '%C' | awk '{s+=$1} END {print s+0}')))
NF=$((32 - $(squeue -u f007058 -h -t R -A free -o '%C' | awk '{s+=$1} END {print s+0}')))
[ $NP -lt 20 ] && NP=20; [ $NF -lt 1 ] && NF=1
echo "=== resume $(date '+%F %T'): runs $(wc -l < $O/runs.txt); bootstrap workers $NP physics + $NF free"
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
NT=$((NP + NF))
echo "bootstrap cell $CELL ($NT tasks)"
B1=$(sbatch --parsable --export=ALL --account=physics --array=0-$((NP - 1)) --time=03:00:00 --output=$V/logs/boot_%A_%a.out --job-name=boot_m15W scripts/scmd_bootstrap.sbatch $V --cell $CELL --n 10000 --ntasks $NT --task-offset 0 --fresh-reference)
B2=$(sbatch --parsable --export=ALL --account=free --array=0-$((NF - 1)) --time=03:00:00 --output=$V/logs/boot_%A_%a.out --job-name=boot_m15W scripts/scmd_bootstrap.sbatch $V --cell $CELL --n 10000 --ntasks $NT --task-offset $NP --fresh-reference)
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
