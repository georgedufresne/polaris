#!/bin/bash
#SBATCH --job-name=noopal_build
#SBATCH --account=physics
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/m15_code_diff_test/logs/build_%j.out
cd /dartfs-hpc/scratch/f007058/emul_W14/m15_code_diff_test/dsep4_noopal
cmake -B build -DCMAKE_INSTALL_PREFIX=. > build_cmake.log 2>&1 && cmake --build build -j 8 > build_make.log 2>&1 && cmake --install build > build_install.log 2>&1
echo "exit $?"; ls -la bin/dsep
