#!/bin/bash
# T2 feature extraction, login node, each python call < 5 min (feat_sets.py stops itself after 240 s for W/DSEP4)
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
cd /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo
for s in 0 2500 5000 7500; do timeout 290 $PY t2/feat_sets.py ying M55 $s $((s + 2500)); done
for s in 0 2500 5000 7500; do timeout 290 $PY t2/feat_sets.py ying M15 $s $((s + 2500)); done
for cl in M30 M55; do for k in 1 2 3 4 5 6 7 8; do timeout 290 $PY t2/feat_sets.py w $cl; done; done
for k in $(seq 1 6); do timeout 290 $PY t2/feat_sets.py d4 M15; done
echo T2_EXTRACT_DONE
