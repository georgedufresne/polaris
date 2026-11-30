#!/bin/bash
# DSEP4 Monte Carlo-on fit (tuc_final_mc_refined) restricted to the 687 KTTAU 0/5 runs of the W v7 fit (../tuc_final_W14v7/runs.txt; 5 runs left out there) (W's training has only
# KTTAU 0 and 5), as the like-for-like baseline for the W v7 fit (2026-11-28). The rows of those runs and the fit's own
# bootstrap null are copied; statistics as production: whole grid and the box.
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
B=/dartfs-hpc/scratch/f007058/scmd_tb
O=$B/tuc_final_mc_k05; R=$B/tuc_final_mc_refined
cp $B/tuc_final_W14v7/runs.txt $O/runs.txt
cp $R/bootstrap_2d_ks_results.csv $R/setup.json $O/; cp $R/bootstrap/cell.json $O/bootstrap/
$PY - <<PYEOF || exit 1
import pandas as pd, numpy as np
runs = set(int(x) for x in open("$O/runs.txt").read().split())
r = pd.read_csv("$R/combined_2d_ks_results.csv")
s = r[r.simulation_id.isin(runs)]
s.to_csv("$O/combined_2d_ks_results.csv", index=False)
print(f"{len(s):,} rows of {s.simulation_id.nunique()} KTTAU 0/5 runs (of {r.simulation_id.nunique()}); E values {np.round(s.extinction_ebv, 4).nunique()}")
PYEOF
echo "--- whole grid"; $PY $B/tucf_statistics.py $O 2>&1 | grep -v Warn
echo "--- box"; MU_MIN=13.15 MU_MAX=13.45 EVI_MIN=0 EVI_MAX=0.05 POST_SUFFIX=_D17 $PY $B/tucf_statistics.py $O 2>&1 | grep -v Warn
