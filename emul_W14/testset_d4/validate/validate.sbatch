#!/bin/bash
#SBATCH --job-name=tsd4_val
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=03:00:00
#SBATCH --array=0-2
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/logs/validate_%A_%a.out
# 0: production DSEP4 binary, production namelists (nml_mc), 47 Tuc var 10002 (cocoef > 0), 1.0 Msun
# 1: the patched binary, same inputs                       -> must give the same track as 0
# 2: the patched binary, test-set namelists, set 30000 (cocoef -0.62, LBlouin20 on), 1.0 Msun
E=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4
export HOME=/dartfs-hpc/scratch/f007058 LD_LIBRARY_PATH=
case $SLURM_ARRAY_TASK_ID in
  0) PROG=/dartfs-hpc/scratch/f007058/M15/dsep4/env/dsep4/bin NML=/dartfs-hpc/scratch/f007058/M15/dsep4/env/nml_mc VARDIR=$E/validate/var STOREBASE=$E/validate/prod $E/run_one.sh 99001 T 1000 ;;
  1) NML=/dartfs-hpc/scratch/f007058/M15/dsep4/env/nml_mc VARDIR=$E/validate/var STOREBASE=$E/validate/patched $E/run_one.sh 99001 T 1000 ;;
  2) STOREBASE=$E/validate/test $E/run_one.sh 30000 T 1000 ;;
esac
echo "exit $?"
