#!/bin/bash
#SBATCH --job-name=dsep4_mctest
#SBATCH --account=physics
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --array=0-1
#SBATCH --output=/dartfs-hpc/scratch/f007058/dsep4_upstream/logs/mctest_%a.out
# The testsuite's Monte Carlo test (2 runs) with our builds: upstream mctestrun.sh hard-codes prog=/Users/chaboyer/...,
# so testsuite/mctest_{upstream,patched} are copies with prog pointed at install_{upstream,patched}/bin. Compared with
# standardoutput by the testsuite's own compare_output.py.
U=/dartfs-hpc/scratch/f007058/dsep4_upstream; T=$U/dsep4/testsuite
v=$([ $SLURM_ARRAY_TASK_ID -eq 0 ] && echo upstream || echo patched)
cd $T/mctest_$v && rm -f fort.* poly.nml output/* && ./runmc.sh > $U/logs/mctest_${v}_run.log 2>&1; st=$?
echo "runmc exit $st"
python3 $T/compare_output.py mctest $T/mctest_$v/output $T/standardoutput $U/logs/mctest_$v.diff $U/logs/mctest_${v}_cmp.log 2>&1 | tail -30
ls -la $T/mctest_$v/output
