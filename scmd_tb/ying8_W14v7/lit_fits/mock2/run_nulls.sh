#!/bin/bash
# login-node null realisations for the mock2 checks, 3 processes at a time, chunks of 50 (each < 2 min)
cd /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/mock2
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
jobs_list=()
for m in WC WD WE WF YN YM WM; do
  for c in 0 50 100 150; do
    [ $m = WC ] && [ $c = 0 ] && continue
    [ -s tests/$m/null_${c}_$((c+50)).csv ] && continue
    jobs_list+=("$m $c")
  done
done
n=0
for j in "${jobs_list[@]}"; do
  set -- $j
  $PY check_mock2.py $1 null $2 $(($2+50)) > tests/$1/null_$2.log 2>&1 &
  n=$((n+1)); [ $((n % 3)) -eq 0 ] && wait
done
wait
echo ALL_NULLS_DONE
