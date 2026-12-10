#!/bin/bash
# A2 audit: 47 Tuc DSEP4 (D17 box), alpha -0.45 vs -0.84, two more independent seeds (crn_seed+13, +21).
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
B=/dartfs-hpc/scratch/f007058/scmd_tb
cd /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts
for a in 10.0 11.0 12.0 13.0; do
  echo "=== $a"; A2_SEEDS=13,21 timeout 290 nice -n 10 $PY age_impact_seeds.py $B/tuc_final_mc_refined -0.45,-0.84 $a 4 47Tuc_DSEP4_D17 2 13.15 13.45 0.0 0.05 2>&1 | grep 'age \|Error\|Trace'
done
echo ALLDONE
