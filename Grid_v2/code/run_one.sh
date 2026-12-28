#!/bin/bash
# Grid_v2 single-track runner (2026-12-28; user: "in /dartfs-hpc/scratch/f007058/Grid_v2 is a new grid, let's run it with mc
# mode dsep4"). A copy of emul_W14/testset_d4/run_one.sh (the validated DSEP4 Monte Carlo runner of the W test set) with:
#  - one design row per call: mkvar.py writes the 22-line var file (fort.85) and gives [Fe/H], [a/Fe], Y, mixing length,
#    Z, X and the mass of row ROW of design_2p19.h5;
#  - composition: RSCLZ/RSCLX = the design's Z and X (Brian's Z/X convention: Z/X from the upstream gs98getz at the row's
#    own Y, X = (1-Y)/(1+Z/X), Z = X Z/X), NOT the old gs98getz Z with X = 1-Z-Y;
#  - mass: SUMASS = the design's mass (6 decimals); the integer mass*1000 only picks the physics namelist and pre-MS seed
#    branch, as before;
#  - binary: env/bin/dsep = DSEP4 upstream 4f7d881 + mc_grid_fixes.diff (negative cocoef allowed under LBlouin20; MC stop
#    at log(L_3alpha/L) = -1.9; jcore/jenv clamp), md5 17aacbab, dsep4_upstream/README.md; LMonteCarlo=.TRUE. for every
#    [a/Fe] and LBlouin20/LHS16/LdeBoer17 = .TRUE. (env/nml = testset_d4/nml);
#  - inputs all copied into Grid_v2/env (scratch purge); endage 21 Gyr (W training and test set);
#  - output (block = row // 1024), all three DSEP4 formats (user 2026-12-28: "saving the data in both the mesa/history
#    file format and the normal dsep iso and track formats"): tracks/<block>/m<mc>.gz = MESA-format history (unit 35,
#    LDATA), iso_m<mc>.gz = DSEP iso file (unit 37, LISO), trk_m<mc>.gz = classic DSEP track (unit 19, LTRACK);
#    DSEP stdout -> logs/rows/<block>/<row>.<try>.log.gz.
# Usage: run_one.sh ROW [TRY]   (START=massdep | dsee | custom (TEFF0, LUM0): other pre-MS seeds; NML: another namelist
# set; STOREBASE / LOGBASE: other output folders, for tests)
# Exit 0 clean, 3 dsep stopped abnormally but left a partial track (kept), 1 no track.
G=/dartfs-hpc/scratch/f007058/Grid_v2
local=$G/env/DSEPmisc
poly=$local/poly
zams=$local/zams
prems=$local/prems
opac=$local/opac
atm=$local/surfBC
opal=$opac/OPAL
phx=$opac/phoenix
bcphx=$atm/phoenix/GS98
bckur=$atm/atmk
nml=${NML:-$G/env/nml}
prog=${PROG:-$G/env/bin}
rundir=$G/env/run
export LD_LIBRARY_PATH=$G/env/bin

[ $# -ge 1 ] || { echo "Usage: $0 ROW [TRY]"; exit 1; }
ROW=$1; TRY=${2:-std}
BLK=$(printf '%03d' $((ROW / 1024)))
out=$(mktemp -d $G/work/r${ROW}_XXXXXX) || exit 1
storeoutput=${STOREBASE:-$G/tracks}/$BLK
logdir=${LOGBASE:-$G/logs/rows}/$BLK
mkdir -p $storeoutput $logdir
cd $out

eval "$($G/env/py ${CODE:-$G/code}/mkvar.py $ROW $out/var.$ROW)" || { echo "mkvar failed for row $ROW"; exit 1; }
varfile=$out/var.$ROW
echo "row $ROW mc $mc: [Fe/H] $feh [a/Fe] $afe Y $yy mixL $mixlen Z $zz X $xx M $sumass (namelist mass $mass)"
echo "ALPHAC design $alphac_design used $alphac_used (Mcrit $mcrit; core overshoot ramp, mkvar.py)"

ID=GS98
nmod=60000
endage=2.1D10

. $rundir/subsrunmc.sh
cp $rundir/newpoly $out/.
setups
# DSEP4 Blouin20 conductive opacity: three tables (wd/sd/I) on units 75/76/77
ln -sf $G/env/opac_d4/condtab21wd.dat fort.75
ln -sf $G/env/opac_d4/condtab21sd.dat fort.76
ln -sf $G/env/opac_d4/condtab21_I.dat fort.77
setupmix        # control.nml: RSCLZ(1)=$zz, RSCLX(1)=$xx, CMIXLA, ENDAGE, the [a/Fe] Monte Carlo namelist, opacity/BC links

Ladjust=$(awk "BEGIN {print 0.13141*$mixlen+1.375}")
Tadjust=$(awk "BEGIN {print 0.04724*$mixlen+3.525}")
if [ "${START:-}" = "dsee" ]; then      # start point of W's training runner (Catherine/run/runmc_DSEE.sh), as testset_d4
  Ladjust=$(awk "BEGIN {print 0.13141*$mixlen+1.5197}")
  Tadjust=$(awk "BEGIN {print 0.04724*$mixlen+3.5936}")
fi
ln -s $varfile fort.85

get_teff_lum
if [ "${START:-}" = "massdep" ]; then
  if (( mass <= 390 )); then
    teff=$(awk "BEGIN {print 0.430 * $sumass + 3.410}")
    lum=$(awk "BEGIN {print  6.20 * $sumass  -1.20}")
  else
    teff=$(awk "BEGIN {print 3.88 + (1.0 - $sumass)*0.05}")
    lum=$(awk "BEGIN {print 2.9 + 0.2 * ($sumass-5.0)}")
  fi
fi
if [ "${START:-}" = "custom" ]; then teff=${TEFF0:?}; lum=${LUM0:?}; fi   # start-point scan (log Teff, log L)
echo "Mass= $sumass  luminosity=$lum  Teff=$teff  (start ${START:-standard})"
wrtpoly
./newpoly > newpoly.out 2>&1
rm -f poly.nml
getphysnml

fname=m$mc
fnameiso=iso_m$mc
ln -s $out/$fname fort.35
ln -s $out/$fnameiso fort.37
echo "about to start DSEP"
t0=$(date +%s)
timeout ${DSEP_TIMEOUT:-4h} $prog/dsep > dsep.out 2>&1
rc_dsep=$?
echo "dsep exit status $rc_dsep after $(( $(date +%s) - t0 )) s"
mc_on=$(grep -c "Zfinal=" dsep.out)
tip=$(grep -c "triple-alpha luminosity reached 1% of total" dsep.out)
echo "MC var file read (Zfinal lines): $mc_on; triple-alpha 1% (RGB tip): $tip"
{ cat control.nml physics.nml var.$ROW; echo "=== dsep stdout"; cat dsep.out; echo "=== fort.20 (tail 60)"; tail -n 60 fort.20 2>/dev/null; } \
  | gzip > $logdir/$ROW.$TRY.log.gz
mv -f fort.19 $out/trk_m$mc 2>/dev/null     # classic DSEP track (ITRACK = 19)
gzip -f $out/$fname $out/$fnameiso $out/trk_m$mc 2>/dev/null

if [ -z "$(zcat $out/$fname.gz 2>/dev/null | head -c 1)" ]; then
    echo "ERROR: no track for row $ROW (dsep exit $rc_dsep)" >&2
    cd $G; rm -rf $out
    exit 1
fi
cp -f $out/$fname.gz $storeoutput/.
cp -f $out/$fnameiso.gz $storeoutput/. 2>/dev/null
cp -f $out/trk_m$mc.gz $storeoutput/. 2>/dev/null
cd $G; rm -rf $out
[ "$rc_dsep" -eq 0 ] || exit 3
exit 0
