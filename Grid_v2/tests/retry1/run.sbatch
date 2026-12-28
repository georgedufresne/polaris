#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=2:00:00
# Grid_v2 retry test 1: smoke rows that stopped early at the turn-off (28, 18), rerun with other pre-MS starts and/or the
# careful namelist set (env/nml_careful). One (row, variant) per task; outputs in tests/retry1/<variant>/.
export HOME=/dartfs-hpc/scratch/f007058
G=/dartfs-hpc/scratch/f007058/Grid_v2
read -r R V REST <<< "$(sed -n "$(( SLURM_ARRAY_TASK_ID + 1 ))p" $G/tests/retry1/tasks.txt)"
export $REST
export STOREBASE=$G/tests/retry1/$V/tracks LOGBASE=$G/tests/retry1/$V/logs DSEP_TIMEOUT=100m
t0=$(date +%s)
$G/code/run_one.sh $R $V > $G/tests/retry1/$V.$R.out 2>&1; rc=$?
trk=$STOREBASE/$(printf '%03d' $((R / 1024)))/m$((8388608 + R)).gz
echo "$R $V rc=$rc lines=$(zcat $trk 2>/dev/null | awk 'NF>20' | wc -l) $(zcat $trk 2>/dev/null | awk 'NF>20 && $1+0>0 {l=$0} END{split(l,a); printf "age_gyr=%.4f he_core=%.4f logL=%.4f", a[1]/1e9, a[4], a[6]}') stop=\"$(zcat $LOGBASE/*/$R.$V.log.gz 2>/dev/null | grep -E 'OUT OF|NON-CONV|EXCEEDED|triple-alpha|ENDAGE|STOP' | tail -1 | tr -s ' ' | cut -c1-80)\" s=$(( $(date +%s) - t0 )) $REST" >> $G/tests/retry1/results.txt
