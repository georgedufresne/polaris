#!/bin/bash
# statistics agent: the full toy (Gaussian null) and the real-null scenarios, sequentially
cd /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/toy
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
$PY toy_model.py --reps 500 --scen informative_ens informative_ctr flat_ens flat_ctr flatold_ens flatold_ctr flatold_ens_t135 flat_ens_sC063 flat_ens_sC03 veryflatold_ens veryflatold_ctr mockA_veryflatold mockB_veryflatold flat_ens_M10 flat_ens_slope10 flat_ens_slope19 mockA_flatold mockB_flatold mockA_flat mockB_flat > toy_run.log 2>&1
TOY_EXTRA=none $PY -c "
import sys, os; sys.argv=['toy_model.py','--reps','400','--seed','901','--scen','realnull_flat_ens','realnull_flatold_ens','realnull_veryflatold_ens','realnull_veryflatold_g3_ens','realnull_veryflatold_g3_ctr','realnull_mockA_veryflatold']
sys.path.insert(0,'.')
import toy_model as T
T.HERE = T.HERE + '/realnull'; os.makedirs(T.HERE, exist_ok=True)
T.main()" > toy_realnull.log 2>&1
echo TOY_DONE >> toy_run.log
