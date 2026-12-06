# cocoef_fix_test: how much does the Blouin SD/WD "sum instead of mean" bug matter? (2026-12-06)

**The bug** is in DSEP4 `src/mainopac.f90:191` and the same line in Catherine's dsep3 `mainopac.f:240`. It acts only
with LBlouin20 and LMonteCarlo both on (W's training grid, the DSEP4 test set). Where the SD and WD Blouin tables agree
within 10%, the code uses (k_SD + k_WD)(1 + 0.1 cocoef), twice the comment's "mean opacity".

**Fix** (`dsep4_cofix/`, a copy of `testset_d4/dsep4_blouin` with only this change):

    ol = dlog10(0.5d0*(10.0**ol_sd + 10.0**ol_wd) * (1 + cocoef * 1.0d-1))

**Test** (`runs.sbatch`, `analyze.py` -> `analyze.txt`): the same track with the original and the fixed binary, through
the unchanged `testset_d4/run_one.sh`. Cases:
- set 30002 ([Fe/H] -1.19), 0.90 Msun, and set 30056 ([Fe/H] -0.11), 1.00 Msun;
- each with its own cocoef and with cocoef forced to -1 and +1.

**Result: negligible for RGB tracks.**

| case | fix - orig: tip age | tip log L | He core at tip | log Teff on the RGB |
|---|---|---|---|---|
| 30002, own cocoef | -1.7 Myr | +0.0001 | 0.0000 | <= 0.0007 |
| 30002, cocoef -1 | -2.0 Myr | +0.0001 | 0.0000 | 0.0001 |
| 30002, cocoef +1 | -1.5 Myr | +0.0001 | 0.0000 | 0.0001 |
| 30056, cocoef +1 | -1.3 Myr | +0.0003 | 0.0000 | 0.0000 |

- **For scale:** cocoef from -1 to +1 moves the 30002 tip by -0.037 dex in log L and -0.0068 Msun in core mass, about
  100 times the bug.
- **Why so small** (`../catherine_dsep3_audit/blouin_sd_wd_agreement.txt`): in helium at lg rho 5-6, the doubled
  branch covers lg T <= 7.3. RGB cores near the flash are hotter (lg T >= 7.5), where the tables differ by more than 10%
  and the code already uses the weighted mean.
- **Numerical side effect:** for set 30056 (own cocoef and -1), the fixed binary hit a non-convergence near core-H
  exhaustion at 7.39 Gyr (`--EQRELV NON-CONV`). The original ran through. The conductive block also covers MS cores,
  where it changes nothing physically, but a tiny change can tip DSEP4's known convergence fragility there (compare the
  test set's 510 numerical early stops).
