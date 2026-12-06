#!/bin/bash
#SBATCH --job-name=d4blouin_build
#SBATCH --account=physics
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/emul_W14/testset_d4/logs/build_dsep4_%j.out
# Build the patched DSEP4 copy (README of ~/dsep4: cmake -B build; cmake --build; cmake --install) into ./bin.
cd /dartfs-hpc/scratch/f007058/emul_W14/testset_d4/dsep4_blouin
cmake -B build -DCMAKE_INSTALL_PREFIX=. > build_cmake.log 2>&1 && cmake --build build -j 8 > build_make.log 2>&1 && cmake --install build > build_install.log 2>&1
echo "exit $?"; ls -la bin/dsep; ldd bin/dsep | grep -i free_eos
