#!/bin/bash
# finish.sh (2026-11-30): driver.sh wrote an empty compare_W14v7.txt because both sCMD drivers stopped at the merge and
# were finished by resume.sh (see their READMEs). This waits for both resume.log files to say "all done", then writes
# compare_W14v7.txt. Log: finish.log.
B=/dartfs-hpc/scratch/f007058/scmd_tb
G=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7
for c in tuc m15; do
  until grep -q "all done" $B/${c}_final_W14v7/resume.log 2>/dev/null; do
    kill -0 "$(cat $B/${c}_final_W14v7/resume.pid 2>/dev/null)" 2>/dev/null || { echo "$c resume ended without 'all done'"; exit 1; }
    sleep 120
  done
  echo "$c done $(date '+%F %T')"
done
{ echo "W v1.4 + age head v7 vs DSEP4 Monte Carlo on (our pipeline, joint artificial-star errors)"
  echo "47 Tuc: 687 KTTAU 0/5 runs (W and DSEP4 k05); DSEP4 all = 996 runs. D17 = mu 13.15-13.45, E 0-0.05"
  cat $B/tuc_final_W14v7/compare_dsep4.txt
  echo "M15: 338 KTTAU 0/5 runs (W and DSEP4 k05); DSEP4 all = 500 runs. yingbox = mu 15.3-15.6, E 0.08-0.15"
  cat $B/m15_final_W14v7/compare_dsep4.txt; } > $G/compare_W14v7.txt
cat $G/compare_W14v7.txt
echo "all done $(date '+%F %T')"
