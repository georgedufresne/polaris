# The DSEP4 side of these figures did not read its Monte Carlo inputs (found 2026-11-19)

`plot_d3_d4_isochrones.py`'s docstring says the DSEP4 isochrones (`../tuc_iso_d4v2`) had "Monte Carlo ON". They did not:
- the 47 Tuc DSEP4 tracks (`tuc_dsep4_batch/run_tuc_dsep4_mc.batch`, `NML=~/nml_dsep4_mc`) used namelists that set
  `LMonteCarlo` only for [alpha/Fe] = 0;
- all 1000 var sets (`~/mcdsep/MC_var_tuc_d4`) have [alpha/Fe] 0.2 (399) or 0.4 (601);
- DSEP4 defaults `LMonteCarlo` to false, so no run called `mread`.

The logs confirm it. The message "triple-alpha luminosity reached 1% of total", printed only inside `if (lmontecarlo)`, is
absent from the 47 Tuc DSEP4 logs (runs 10000, 10005, 10010, 10091). It is present for an M15 [alpha/Fe] = 0 run and for
the fixed M15 rerun.

DSEP3 (`../tuc_iso`, `~/dsepX_fixed`) did read its var files (`bd_montec.f`: `DATA LMonteCarlo/.TRUE./`). So in
`d3_d4_*.png`, the DSEP4-DSEP3 differences combine the code version with DSEP4's missing Monte Carlo physics.

**Redrawn** (`plot_20_panels_mcfix.py` -> `mcfix/`): DSEP4 from `../tuc_iso_d4v2_mcfix`. These are the figure's 20 runs
rerun with `LMonteCarlo` on (`tuc_dsep4_batch/run_tuc_dsep4_mcfix.batch`, `nml_dsep4_mc_fixed`) and rebuilt with the same
v2 builder. `_with_old` versions also show the old physics-off DSEP4 in grey.

Also note: the 47 Tuc production fit (`../tuc_final`) uses `../tuc_iso_d4v2`.

## Result (redrawn 2026-11-20 09:21, `mcfix/d3_d4_20_panels_{hrd,cmd}[_with_old].png`)

With both models reading their Monte Carlo inputs, DSEP4 lies on top of DSEP3 in essentially every panel. Shown as
DSEP4 - DSEP3 in log Teff (1e-3 dex), median (90% of |values| below), over the 20 runs at 8 and 12 Gyr:

| where | DSEP4 physics on | old DSEP4 (physics off) |
|---|---|---|
| lower MS (log L -0.5) | -0.4 (1.9) | +1.0 (5.4) |
| upper MS (log L 0.0) | +0.1 (1.4) | +1.1 (5.6) |
| turnoff | +0.2 (1.6) | +1.5 (5.9) |
| RGB (log L 1.0) | +0.0 (1.1) | +5.4 (14.6) |
| RGB (log L 1.5) | +0.1 (1.2) | +4.6 (14.9) |

- **The code difference is negligible.** DSEP3 and DSEP4 with the physics on agree to about 1e-3 dex (~15 K) everywhere.
- **The old figure's differences came from the missing Monte Carlo physics.** They were 5-10x larger, mostly a hotter
  RGB, from the default surface boundary condition and the missing diffusion and overshoot variations.

## RGB tip: the DSEP3 tracks stop far below it (found 2026-12-06)

The comparison above stops at log L 1.5. Higher up, `tip_d3_vs_d4.py` (-> `mcfix/tip_d3_vs_d4.txt`) finds that at 12 Gyr,
over 18 runs, the brightest isochrone point is:

| | log L | He core mass |
|---|---|---|
| DSEP3 (`~/dsepX_fixed`) | 2.58-2.63 | 0.353-0.357 Msun |
| DSEP4, Monte Carlo on | 3.34-3.44 | 0.479-0.490 Msun |

A real tip has a He core of about 0.48 Msun, so the DSEP3 isochrones lack the top ~0.75 dex of the RGB.

**Likely cause:** `~/dsepX_fixed/src/engeb.f` applies the triple-alpha density and screening factor
`RATE(12)=1.565315D21*RHO*RHO*RATE(12)*DEXP(UTOT(12))` twice (lines 837 and 847). This inflates the triple-alpha energy
rate, so the Monte Carlo stop (L_3alpha/L = 1%) fires early.
- `~/dsepX` (the OG grid) has the same duplicate.
- Catherine's dsep3 (W's training code) and DSEP4 apply it once.
- This is not yet confirmed by a rerun with the line removed.

**Not affected:** the MS, turnoff and RGB below log L ~2.5, and therefore the NGC 6791 sCMD fits, whose window is only
the turnoff region.
