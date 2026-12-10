#!/bin/bash
# A2 audit: 2D-KS age landscape vs PDMF slope (login node, one process at a time, niced, each run < ~5 min).
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
B=/dartfs-hpc/scratch/f007058/scmd_tb; F=$B/ying8_W14v7/fits
cd /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts
A=9,10,11,12,13,14,15,16,17
run() { echo "=== $*"; timeout 420 nice -n 10 $PY age_impact.py "$@" 2>&1 | grep -v Warn; }
run $F/NGC4147_refined 0.03,-0.47,0.53 $A 6 NGC4147_W 2
run $F/NGC5053_refined -1.26,-2.03,-0.76 $A 6 NGC5053_W 2
run $F/NGC5466_refined -1.14,-1.68,-0.86 $A 6 NGC5466_W 2
run $F/NGC6362_refined -0.58,-1.08,-0.08 $A 6 NGC6362_W 2
run $F/M55_refined -0.83,-1.33,-0.33 $A 6 M55_W 2
run $B/m15_final_mc_refined -1.0,-1.36,-0.5 12.0,12.5,13.0,13.5,14.0,14.5,15.0 4 M15_DSEP4_yingbox 2 15.3 15.6 0.08 0.1225
run $B/tuc_final_mc_refined -0.45,-0.84,-1.33 10.5,11.0,11.5,12.0,12.5,13.0,13.5 3 47Tuc_DSEP4_D17 2 13.15 13.45 0.0 0.05
