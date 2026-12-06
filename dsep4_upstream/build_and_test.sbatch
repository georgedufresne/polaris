#!/bin/bash
#SBATCH --job-name=dsep4_fresh
#SBATCH --account=physics
#SBATCH --cpus-per-task=26
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/dsep4_upstream/logs/build_and_test_%j.out
# Fresh DSEP4 clone (github bchaboyer/dsep4, main 4f7d881, 2026-12-06): build it unchanged and run the full testsuite
# (All_tests_parallel.sh: 25 scenarios + the Monte Carlo pipeline, compared with standardoutput at rtol 1e-5); then apply
# mc_grid_fixes.diff (our three test-set changes), build that, and run the testsuite again.
set -u
U=/dartfs-hpc/scratch/f007058/dsep4_upstream
R=$U/dsep4
cd $R
echo "=== upstream build $(date '+%F %T') $(git log --oneline -1)"
cmake -B build_upstream -DCMAKE_INSTALL_PREFIX=$U/install_upstream > $U/logs/upstream_cmake.log 2>&1 \
  && cmake --build build_upstream -j 26 > $U/logs/upstream_make.log 2>&1 \
  && cmake --install build_upstream > $U/logs/upstream_install.log 2>&1 || { echo "upstream build FAILED"; exit 1; }
ls -la $U/install_upstream/bin/dsep; md5sum $U/install_upstream/bin/dsep
echo "=== upstream testsuite $(date '+%F %T')"
cd $R/testsuite && ./All_tests_parallel.sh $U/install_upstream/bin/dsep > $U/logs/test_upstream.log 2>&1
tail -40 $U/logs/test_upstream.log
mv $R/testsuite/output $U/test_upstream_output; rm -rf "${R:?}/testsuite/parallel_run"
echo "=== patch + build $(date '+%F %T')"
cd $R && git apply -p0 $U/mc_grid_fixes.diff && git diff --stat
cmake -B build_patched -DCMAKE_INSTALL_PREFIX=$U/install_patched > $U/logs/patched_cmake.log 2>&1 \
  && cmake --build build_patched -j 26 > $U/logs/patched_make.log 2>&1 \
  && cmake --install build_patched > $U/logs/patched_install.log 2>&1 || { echo "patched build FAILED"; exit 1; }
ls -la $U/install_patched/bin/dsep; md5sum $U/install_patched/bin/dsep
echo "=== patched testsuite $(date '+%F %T')"
cd $R/testsuite && ./All_tests_parallel.sh $U/install_patched/bin/dsep > $U/logs/test_patched.log 2>&1
tail -40 $U/logs/test_patched.log
mv $R/testsuite/output $U/test_patched_output; rm -rf "${R:?}/testsuite/parallel_run"
echo "=== done $(date '+%F %T')"
