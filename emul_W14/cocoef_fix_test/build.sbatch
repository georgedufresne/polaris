#!/bin/bash
#SBATCH --job-name=cofix_build
#SBATCH --account=physics
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/cocoef_fix_test/logs/build_%j.out
# Build the DSEP4 copy with the cocoef mean fix (same recipe as testset_d4/dsep4_blouin/build.sbatch).
cd /dartfs-hpc/scratch/f007058/emul_W14/cocoef_fix_test/dsep4_cofix
cmake -B build -DCMAKE_INSTALL_PREFIX=. > build_cmake.log 2>&1 && cmake --build build -j 8 > build_make.log 2>&1 && cmake --install build > build_install.log 2>&1
echo "exit $?"; ls -la bin/dsep; ldd bin/dsep | grep -i free_eos
