#!/bin/bash
#SBATCH --job-name=ying8_tar
#SBATCH --account=free
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --output=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/logs/extract_%j.out
# Extract the ACS Globular Cluster Treasury photometry (final/REAL) and artificial stars (final/ARTS) of our clusters from
# the user's archive tars in Files_from_Martin (Anderson et al. 2008; the data Ying et al. 2025 used). Only the files the
# sCMD inputs need. NGC 7078 (M15) is extracted too, to check the conversions against Martin's M15 files.
set -u
F=/dartfs-hpc/scratch/f007058/Files_from_Martin
O=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/acs
cd $O || exit 1
ex() {  # tar  dir  id
  local t=$1 d=$2 n=$3
  tar -tf $F/$t > /dev/null 2> $O/tarcheck_$t.err && echo "tar ok: $t" || { echo "TAR INCOMPLETE: $t"; cat $O/tarcheck_$t.err; return 1; }
  case $t in
    *REAL*) tar -xf $F/$t "$d/final/REAL/${n}R.RDVIQ.cal.adj.zpt" "$d/final/REAL/${n}R.XYVIQ" ;;
    *ARTS*) tar -xf $F/$t --wildcards "$d/final/ARTS/./ARTSTAR.LIST" "$d/final/ARTS/./${n}A.XYVIQ" "$d/final/ARTS/./${n}A.XYVIQ.cal.zpt" \
              "$d/final/ARTS/./INPUT.sm" "$d/final/ARTS/./transform.data" 2>&1 || \
            tar -xf $F/$t --wildcards "$d/final/ARTS/ARTSTAR.LIST" "$d/final/ARTS/${n}A.XYVIQ" "$d/final/ARTS/${n}A.XYVIQ.cal.zpt" \
              "$d/final/ARTS/INPUT.sm" "$d/final/ARTS/transform.data" ;;
  esac
  echo "extracted $d $t $(date '+%T')"
}
for s in REAL ARTS; do
  ex n6809_to_n7099_$s.tar NGC6809.M55 NGC6809
  ex n6809_to_n7099_$s.tar NGC7099.M30 NGC7099
  ex n6809_to_n7099_$s.tar NGC7078.M15 NGC7078
  ex n6352_to_n6584_$s.tar NGC6362 NGC6362
done
# names in the remaining tars are looked up first
for t in n0104_to_n4590 n4833_to_n5986; do
  for s in REAL ARTS; do
    tar -tf $F/${t}_$s.tar | awk -F/ '{print $1}' | sort -u > $O/members_${t}_$s.txt
  done
done
for n in NGC4147 NGC5053 NGC5466 NGC0104; do
  case $n in NGC4147|NGC0104) t=n0104_to_n4590 ;; *) t=n4833_to_n5986 ;; esac
  d=$(grep -m1 "^$n" $O/members_${t}_REAL.txt)
  [ -n "$d" ] || { echo "no $n in $t"; continue; }
  for s in REAL ARTS; do ex ${t}_$s.tar $d $n; done
done
find $O -name '*.zpt' -o -name 'ARTSTAR.LIST' | sort | xargs ls -la
echo "all done $(date '+%F %T')"
