#!/bin/bash
#SBATCH --job-name=d4dbg_build
#SBATCH --account=physics
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/logs/build_debug_%j.out
# Debug build of the same patched source (-g, bounds checks, backtrace) into debug/bin, to locate the start-up SIGSEGV.
cd /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/dsep4_blouin
cmake -B build_debug -DCMAKE_INSTALL_PREFIX=debug -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_Fortran_FLAGS="-g -O0 -fbacktrace -fcheck=bounds,do,mem,pointer" > build_debug_cmake.log 2>&1 \
  && cmake --build build_debug -j 8 > build_debug_make.log 2>&1 && cmake --install build_debug > build_debug_install.log 2>&1
echo "exit $?"; ls -la debug/bin/dsep
