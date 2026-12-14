#!/bin/bash
# VARIANT: VandenBerg-Clem colour transformation (LVCSCOL) instead of PHOENIX; output t3/out/iso2vcs.<run>
# T3: Ying's isochrone code (Catherine/dsep3/iso/iso2.f, copied and compiled here: t3/iso2) run on OUR DSEP4 Monte Carlo
# tracks of one M15 set (M15/tracks_dsep4mc/<run>/iso_m*.gz; the 2-line MC var header + blank line our DSEP4 writes are
# stripped, which is what the commented-out MC header read in iso2.f:1203-1208 would have skipped). PHOENIX colours
# (LPHXCOL, the tables in Catherine/dsep3/iso/phx, linked read-only), REFZ/REFX as iso.nml. Output t3/out/iso2.<run>.
# usage: run_iso2.sh RUN
set -e
R=$1
T=/dartfs-hpc/scratch/f007058/M15/tracks_dsep4mc/$R
H=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo/t3
W=$H/work/vcs$R
rm -rf $W; mkdir -p $W $H/out; cd $W
ln -s /dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/dsep3/iso/phx phx; ln -s /dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/dsep3/iso/vdb vdb
i=11; n=0
for f in $(ls $T/iso_m*.feh227.$R.gz | sort); do
    m=$(basename $f | sed 's/iso_m\([0-9]*\).*/\1/')
    zcat $f | awk 'f || /^# M=/ {f=1; print}' > m$m.iso
    ln -s m$m.iso fort.$i
    i=$((i + 1)); n=$((n + 1))
done
cat > iso.nml <<NML
 \$DATA
  LPHXCOL = .FALSE.
  LVCSCOL = .TRUE.
  REFZ = 0.01889D0
  REFX = 0.7183D0
  LAUTOEEP = .TRUE.
  NTRK = $n
  Numage = 5
  isoage(1)  = 12000
  isoage(2)  = 13000
  isoage(3)  = 14000
  isoage(4)  = 15000
  isoage(5)  = 16000
 \$END
NML
ln -s iso.nml fort.95
ln -s $H/out/iso2vcs.$R fort.92
$H/iso2 > iso2.log 2>&1 || { echo "iso2 failed for $R"; tail -5 iso2.log; exit 1; }
echo "$R: $n tracks -> $H/out/iso2vcs.$R ($(grep -c "^#NPTS" $H/out/iso2vcs.$R) ages)"
