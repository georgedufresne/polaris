#!/bin/bash
#SBATCH --job-name=lsmoke
#SBATCH --account=free
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
# End-to-end smoke test of ONE sCMD pipeline with all the 2026-12 changes (restored Python env, literature grid, KS
# refinement, bootstrap null, lit_statistics, posterior_lit with the literature prior), on a tiny NGC 4147 W (MIST)
# case: 2 runs x 2 ages on the NGC4147_W refit grid. Every stage must run; the final line is E2E_OK.
#   sbatch --output=<smoke>/e2e.out smoke_e2e.sbatch
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1 HOME=/dartfs-hpc/scratch/f007058
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export SCMD_PYTHON=$PY
L=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits
B=/dartfs-hpc/scratch/f007058/scmd_tb
K=$B/ks_refine
F=$L/fits/NGC4147_W
S=$L/smoke/e2e_NGC4147_W
V=${S}_refined
rm -rf "$S" "$V"; mkdir -p $S/refine $S/logs $V
ln -s $B/m15_final_W14v7_1000/code $S/code
$PY - <<PYEOF
import json
s = json.load(open("$F/setup.json")); s["ages"] = [11.5, 12.5]          # 2 ages (one unit per run)
json.dump(s, open("$S/setup.json", "w"), indent=1)
lim = json.load(open("$F/age_limits.json"))
runs = ["10742", "10423"]                                            # NGC4147_W best cell's run; mock A truth run
open("$S/runs.txt", "w").write("".join(r + "\n" for r in runs))
json.dump({r: lim[r] for r in runs}, open("$S/age_limits.json", "w"))
PYEOF
cp $F/refine/setup_override.json $S/refine/
echo "== grid $(date '+%T')"
(cd $S/code && $PY -m isochronetoolbox.scmd worker --out $S --runs $S/runs.txt --max-hours 3)
(cd $S/code && $PY -m isochronetoolbox.scmd collect --out $S)
echo "== refinement $(date '+%T')"
$PY $K/refine.py $S worker --age-limits $S/age_limits.json --max-hours 3
$PY $K/refine.py $S merge
echo "== bootstrap $(date '+%T')"
cp $S/setup.json $S/runs.txt $S/age_limits.json $V/
$PY -c "import json; s = json.load(open('$V/setup.json')); s.update(json.load(open('$S/refine/setup_override.json'))); json.dump(s, open('$V/setup.json', 'w'), indent=1)"
ln -s $B/m15_final_W14v7_1000/code $V/code
cp $S/combined_2d_ks_results_refined.csv $V/combined_2d_ks_results.csv
CELL=$($PY -c "
import pandas as pd; g = pd.read_csv('$V/combined_2d_ks_results.csv'); r = g.loc[g.ks_statistic.idxmin()]
print(f'{int(r.simulation_id)}:{r.age_gyr:.4f}:{r.distance_modulus:.4f}:{r.extinction_ebv:.4f}')")
echo "   cell $CELL"
(cd $S/code && SLURM_ARRAY_TASK_ID=0 $PY -m isochronetoolbox.scmd bootstrap --out $V --cell $CELL --n 300 --ntasks 1 --task-offset 0 --fresh-reference)
(cd $S/code && $PY -m isochronetoolbox.scmd bootstrap-collect --out $V)
echo "== statistics $(date '+%T')"
TUC_AGE_LIMITS=$S/age_limits.json $PY $L/lit_statistics.py $V NGC4147 | tail -15
echo "== posterior_lit $(date '+%T')"
$PY $L/posterior_lit.py $V NGC4147_W --out $V/posterior_lit --boot 20 | tail -15
ls $V/posterior_strict/posterior_summary.csv $V/posterior_lit/summary.json
echo "E2E_OK $(date '+%F %T')"
