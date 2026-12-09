#!/bin/bash
# A2 audit: MS luminosity-function slope test at each fit's bootstrap (best) cell; login node, one process, niced.
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
B=/dartfs-hpc/scratch/f007058/scmd_tb; F=$B/ying8_W14v7/fits
cd /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts
while read d run age mu e lab; do
  timeout 400 nice -n 10 $PY slope_lf.py $d $run $age $mu $e $lab 2>&1 | grep -v Warn
done << LIST
$B/m15_final_mc_refined 10043 13.2 15.44 0.054 M15_DSEP4
$B/tuc_final_mc_refined 10567 10.3 13.49 0.039 47Tuc_DSEP4
$B/tuc_final_W14v7_refined 10005 11.6 13.41 0.027 47Tuc_W
$F/NGC5053_refined 11222 11.3 16.31 0.005 NGC5053_W
$F/NGC5466_refined 10767 10.0 16.21 0.002 NGC5466_W
$F/NGC6362_refined 10326 11.6 14.69 0.074 NGC6362_W
$F/M55_refined 20441 17.0 13.8 0.08 M55_W
$B/m15_final_W14v7_1000_refined 11401 16.0 15.26 0.063 M15_W
$B/m15_final_yingiso_refined 10485 12.6 15.39 0.057 M15_yingiso
$F/NGC4147_yingiso_refined 11043 12.0 16.5 0.001 NGC4147_yingiso
LIST
