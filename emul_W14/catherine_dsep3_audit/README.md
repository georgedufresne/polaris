# Audit of Catherine's Monte Carlo DSEP (W's training code), every var-file column (2026-12-06)

**Code:** `/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/dsep3/dsepX`.
- Its binary (2025-04-18) is newer than every source file.
- `Catherine/run/runmc_DSEE.sh` runs it with `LMonteCarlo=.TRUE.`.
- `mread` reads all 22 lines in order. `parmin` calls it after reading the namelists.

**How each column was checked:**
1. **Code path:** read in `mread`, returned to a shared block, used in the physics, and the guards on that use.
2. **Training tracks:** the iso-file headers of the W training tracks (`Catherine/DSEE/tracks_1`) against `run/DSEE_labels.h5`.
3. **W's response:** how much W v1.4 responds to each input (`w_column_sensitivity.py` -> `w_column_sensitivity.txt`). W
   learned the training physics, so a dead column gives no response. W's flow itself dropped 6 inputs as dead:
   envelope overshoot, core overshoot, p+C12, p+C13, C12+He4 and high-T opacity.

| line | column | status | evidence |
|---|---|---|---|
| 1 | FeH | works | Z comes from Martin's gs98getz (solar Z 0.01889), 1.121 x the GS98 Z our and DSEP4 runners use |
| 2 | He abundance | works | X = 1 - Z - Y; header Y = label |
| 3 | alphafe | works | selects the alpha-enhanced tables and namelists |
| 4 | CMIXLA | works | W: MS Teff +0.036 dex, RGB +0.092 over the range |
| 5 | FGRY | works | W: 0.85 Msun MS lifetime -0.010 dex |
| 6 | FGRZ | works | small (-0.002 dex) |
| 7 | KTTAU | works | 0 or 5; W: Teff -0.004 dex |
| 8 | ALPHAE | works in code, no measurable effect | `LOVSTE` is returned and `oversh.f:59-66` uses it; W dropped it |
| 9 | ALPHAC | **dead** | see below |
| 10-16 | SSTANDARD(1-7) | work | `engeb.f:594-599`, `rates.f:467-472`; pp is skipped only if LPISASM (off). p+C12 and p+C13 have no measurable effect (W dropped them) |
| 17 | alexcoef | works | `alex2.f`, after `mread`; W: RGB Teff -0.015 dex |
| 18 | opalcoef2 | **dead** | see below |
| 19 | talphacoef | works | engeb and rates; acts only at the tip (W: tip log L -0.015) |
| 20 | plascoef | works | `neut.f`; W: tip log L +0.012 |
| 21 | cocoef | **works but biased** | see below |
| 22 | deboercoef | works in code, no effect | engeb and rates, but tracks stop at the RGB tip before C12+alpha burns; W dropped it |

**ALPHAC (core overshoot) is dead.**
- `mread.f:83-87` sets `LOVSTC`, but `LOVSTC` is not an argument (line 16) and `mread` has no COMMON, so it is a local
  that is thrown away.
- The real `LOVSTC` keeps its default `.FALSE.` (`parmin.f:333`). `main.f:211-216` then sets `alphac=0`, and
  `oversh.f:41` skips the core.
- The mass ramp `cco_param` is also commented out (`main.f:213`).
- **Training tracks:** 40 of 40 sampled tracks of 1.11-3.32 Msun, with labels 0.010-0.199, have `CCO=0.00` in their
  headers. Examples: mc2090990 (1.507 Msun, label 0.147), mc1809980 (2.292 Msun, 0.199), mc2013758 (1.442 Msun, 0.100).
- **W:** moving core overshoot from 0.013 to 0.187 changes the 1.5 Msun main-sequence lifetime by +0.00001 dex. Real
  overshoot of that size lengthens it by roughly 0.1 dex.

**opalcoef2 (high-T opacity) is dead.**
- `LOPCOEF` defaults to `.FALSE.` (`parmin.f:404`) and is set in no namelist found. So `parmin.f:543` sets
  `opalcoef1 = 1`, and below log T 6.30 the correction is log10(1) = 0.
- `opal95.f:776-782` applies the ramp toward opalcoef2 only to table temperatures strictly between 6.30 and 6.35, and
  applies nothing above 6.35.
- The OPAL tables (`dsep3/opac/OPAL/GS98hz*`) have nodes at 6.30 and 6.40 and none in between, so no table entry changes.
- This corrects the September audit's "acts in a 0.05-dex sliver".

**cocoef (conductive opacity) is biased.**
- `mainopac.f:239-245` (Monte Carlo branch):
  - if the SD and WD Blouin tables agree within 10%, it uses (k_SD + k_WD)(1 + 0.1 c): the sum, about 2x the opacity,
    with cocoef acting over only ±10%;
  - otherwise it uses the weighted mean k_SD(0.5 + 0.5c) + k_WD(0.5 - 0.5c): ±50%.
- `blouin_sd_wd_agreement.py` -> `blouin_sd_wd_agreement.txt`: for helium (Z = 2) in the RGB-core region (lg T 7.0-8.4,
  lg rho 4.0-6.5), 51% of table points take the doubled branch. At lg rho 5.5, lg T 7.00 and 7.33 are doubled and 7.67
  and above are not, so the conductive opacity jumps by about 2x across the degenerate core.
- The table units match the run script (WD 75, SD 76, I 77).
- DSEP4 (`~/dsep4/src/mainopac.f90:185-192`) has the same code.

**Fixes, if wanted:**
- add `LOVSTC` to `mread.f:16` and to the call at `parmin.f:539`, and decide on `cco_param`;
- for opalcoef2, a physics decision: enable LOPCOEF, or apply opalcoef2 above 6.35;
- divide the sum at `mainopac.f:240` by 2.

**Also note:** tracks stop at L_3alpha/L = 1%, the RGB-tip EEP itself, which is why pyeep misses the tip unless it is
relabelled.

## [Fe/H] -> Z in each grid's runner (checked 2026-12-06)

Each runner computes `zz=$($rundir/gs98getz $feh $afe)` and `xx = 1 - zz - yy`. I checked each grid's isochrone or track
header Z against both gs98getz builds.

| grid | runner | gs98getz | header check |
|---|---|---|---|
| W training (DSEE) | `Catherine/run/runmc_DSEE.sh` | Martin's (`Catherine/run`, md5 ac629b17) | mc2418418: Z 4.1103e-4 = Martin's (ours 3.667e-4) |
| Ying's runs | `Catherine/run/runmcying.sh` | Martin's | |
| NGC 6791 OG | `~/mcdsep/run/runmc_2.sh` | ours (`~/mcdsep/run`, md5 ef636f35) | run 20000: Z 2.78910e-2 = ours (Martin's 3.127e-2) |
| NGC 6791 New (DSEP3, physics on) | `~/mcdsep/run/runmc2_noco.sh` | ours | |
| M15 DSEP4 | `M15/dsep4` runners, `env/run/gs98getz` | ours | run 10000: 1.34767e-4 = ours |
| 47 Tuc DSEP4 | 47 Tuc runner, same gs98getz | ours | run 10000: 4.15115e-3 = ours |
| DSEP4 test set | `testset_d4/run_one.sh` | ours | |

**Against the standard Z/X = 0.023 convention** (Brian's; Z = (Z/X)(1 - Y)/(1 + Z/X), with gs98getz's own alpha factor):

| case | ours | Martin's |
|---|---|---|
| NGC 6791 ([Fe/H] +0.30, Y 0.30) | +0.032 dex | +0.082 dex |
| 47 Tuc (-0.75, alpha 0.4, Y 0.255) | +0.002 dex | +0.052 dex |
| M15 (-2.30, alpha 0.4, Y 0.247) | -0.004 dex | +0.045 dex |

- So our runners (every DSEP3 and DSEP4 grid of ours) give the right Z for their [Fe/H] to within 0.03 dex.
- W's training labels and Ying's isochrones are 0.045-0.08 dex more metal-rich than their [Fe/H] label.
- Feeding W the converted [Fe/H] ([Fe/H] - 0.050) makes it model the same, near-correct Z as our grids. W itself
  reproduces its training tracks; only the meaning of its [Fe/H] input differs.
