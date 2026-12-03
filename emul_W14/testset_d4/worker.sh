#!/bin/bash
# One testset_d4 worker: claim (set, mass) units from units.txt (mkdir claims/<set>_<mass>), run run_one.sh, with the
# 47 Tuc Monte Carlo-on grid's retry rules (tuc_dsep4_batch/run_tuc_dsep4_mcfix.batch):
#  - standard pre-MS seed first; a crash at the helium flash after the RGB tip (final He core >= 0.40 Msun and
#    log L >= 3.0) is kept as is; any other failure is rerun once from the mass-dependent seed (START=massdep) and the
#    longer track is kept;
#  - units with a non-empty track are skipped; every outcome goes to tracks/<set>/status/<mass>.txt.
# Stops claiming when fewer than MINLEFT_H hours of the job remain.  Usage (worker.sbatch): worker.sh <task> <deadline_epoch>
E=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4
export HOME=/dartfs-hpc/scratch/f007058 LD_LIBRARY_PATH=
TASK=$1; DEADLINE=$2; MINLEFT=$(( ${MINLEFT_H:-1} * 3600 ))
cd $E && mkdir -p claims logs/mass tracks   # claims/ must exist: mkdir claims/<unit> is the lock
nlines() { zcat "$1" 2>/dev/null | wc -l; }
at_tip() { zcat "$1" 2>/dev/null | awk 'NF>20{l=$0} END{split(l,a); exit !(a[4]+0 >= 0.40 && a[6]+0 >= 3.0)}'; }
echo "worker $TASK on $(hostname) start $(date '+%F %T')"
while read -r S M; do
  [ $(( DEADLINE - $(date +%s) )) -lt $MINLEFT ] && { echo "worker $TASK: time limit near, stopping"; break; }
  if (( M < 1000 )); then mp=0$M; else mp=$M; fi
  T=$E/tracks/$S; trk=$T/m$mp.fehT.$S.gz; iso=$T/iso_m$mp.fehT.$S.gz
  [ -n "$(zcat $trk 2>/dev/null | head -c 1)" ] && continue
  mkdir claims/${S}_$M 2>/dev/null || continue
  echo "$TASK $(hostname) $(date '+%F %T')" > claims/${S}_$M/owner
  mkdir -p $T/status logs/mass
  t0=$(date +%s)
  ./run_one.sh $S T $M > logs/mass/$S.$M.log 2>&1; c0=$?
  used=standard; c1=-
  if [ $c0 -eq 3 ] && at_tip $trk; then
    used=standard_tip
  elif [ $c0 -ne 0 ]; then
    [ -f $trk ] && mv -f $trk $trk.try0 && { [ -f $iso ] && mv -f $iso $iso.try0; }
    START=massdep ./run_one.sh $S T $M > logs/mass/$S.$M.massdep.log 2>&1; c1=$?
    used=massdep
    if [ -f $trk.try0 ]; then
      if [ "$(nlines $trk.try0)" -gt "$(nlines $trk)" ]; then
        mv -f $trk.try0 $trk; [ -f $iso.try0 ] && mv -f $iso.try0 $iso; used=standard_partial
      else
        rm -f $trk.try0 $iso.try0
      fi
    fi
  fi
  echo "$M standard_rc=$c0 massdep_rc=$c1 kept=$used lines=$(nlines $trk) seconds=$(( $(date +%s) - t0 ))" > $T/status/$M.txt
  echo "  $S $M: standard_rc=$c0 massdep_rc=$c1 kept=$used $(( $(date +%s) - t0 ))s"
done < ${UNITS:-units.txt}   # UNITS: another unit list (the 2026-12-03 retry: units_retry.txt)
echo "worker $TASK finished $(date '+%F %T')"
