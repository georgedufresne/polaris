#!/bin/bash
#SBATCH --job-name=ying8_dl
#SBATCH --account=free
#SBATCH --array=0-5
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=06:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/logs/dl_%A_%a.out
# Download Ying et al. 2025 (ApJ 987, 52) Monte Carlo isochrones from Zenodo record 13998637, check the md5 against the
# record, and extract the HDF5. One task per cluster. M15 and 47 Tuc are not needed here (M15 is in M15/zenodo_ying2025).
set -u
C=(M30 M55 NGC4147 NGC5053 NGC5466 NGC6362)
M=(c242afab7ed5a76189b77d357f5a51dc 0ab42ec9b062065503e276197227731e f4983e3df7f0d800a1e1a310f92057d5 51fd03879e1756622fe6904a156bee9d e6a48570026a6ab479ba05e7a2964578 c805604273f45118ab63e79b63f16853)
c=${C[$SLURM_ARRAY_TASK_ID]}; m=${M[$SLURM_ARRAY_TASK_ID]}
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo/$c
mkdir -p $D && cd $D || exit 1
f=${c}_MC_iso.tar.xz
for try in 1 2 3; do
  curl -sS -L -C - --retry 5 -o $f "https://zenodo.org/records/13998637/files/$f?download=1"
  got=$(md5sum $f | cut -d' ' -f1)
  [ "$got" = "$m" ] && break
  echo "md5 mismatch try $try: $got (want $m)"; mv $f $f.bad$try
done
[ "$got" = "$m" ] || { echo "FAILED $c"; exit 1; }
echo "md5 ok $c $(date '+%F %T')"
tar -tJvf $f | head
tar -xJf $f && echo "extracted $c $(date '+%F %T')" && ls -la
