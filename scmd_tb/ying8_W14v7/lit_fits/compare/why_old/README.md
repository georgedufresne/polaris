# compare/why_old: why the old ages win, especially with W (2026-12-18)

The user asked: for M30 and M15, compare a well-fitting old W isochrone, a W isochrone at the published age, the best
real-track (DSEP4) isochrone and the sCMDs; then explain why the old ages are so strong, especially once emulated.

| script | output |
|---|---|
| `why_old_numbers.py` | `why_old_numbers.txt/.png`: per shared set, best KS near the published age vs at old ages, for W, DSEP4 and Ying's isochrones; pass rates; posterior weight in each |
| `why_old_cmds.py` | `why_old_iso_<CL>.png` (isochrones at each cell's own mu, E; TO/SGB zoom with masses; F606W vs mass), `why_old_scmd_<CL>.png` (Hess residuals, LF ratio, cumulative F606W), `why_old_cmds.txt` |

Shared sets: M30, the 60 fine-mass DSEP4 sets (all models in Ying's colours); M15, the 500 DSEP4 sets (W and DSEP4 in
MIST, Ying in his own colours). Boxes: M30 Ying's; M15 mu 15.3-15.6, E 0-0.12.

## Results

**1. W fits worse than the real tracks at the published age, on the same set and age.**
- Median KS difference (W minus DSEP4): +0.0067 in M30 (1.7 null sd) and +0.0032 in M15 (1.2 sd).
- One set and age per cluster:
  - M30, set 20012 at 11.9 Gyr: DSEP4 0.0143 (p 0.19), W 0.0196 (p 0.03).
  - M15, set 10043 at 13.2 Gyr: DSEP4 0.0134, W 0.0208.
- The mass swap (`../zcheck/mass_swap.py`) traces ~70 % of this to the masses W's age head assigns along the isochrone.
- The DSEP4 reference is valid here: pyeep matches its tracks at ages up to 14 Gyr.

**2. W fits better than both references at old ages.**
- Median KS difference: -0.0093 in M30 and -0.0042 in M15.
- The references are weak there: pyeep is too faint above 14 Gyr, and the M15 DSEP4 grid stops at 15 Gyr.
- When the main sequence is rebuilt from the tracks (`../ymatch/trackfix`), 2 of 8 M30 sets go to 16 Gyr. That
  minimum comes from the brightness step at the 0.69/0.70 Msun physics switch. So part of W's old-age fit may be
  faithful to the tracks.

**3. The giant branch (our 2025 physics, W and DSEP4 alike).**
- At the published age, the giant branch is ~0.05 redder than the M30 data at F606W 17. This is visible in
  `why_old_iso_M30.png`.
- Ageing turns the giant branch bluer relative to the turnoff, at ~0.009 mag/Gyr (WHY.md 2b). The old W cell's giant
  branch sits on the data.
- Ying's 2024 isochrones have a giant branch 0.022-0.027 bluer relative to the turnoff (WHY.md 2c). Bolometric
  corrections are not the cause.

**4. The strict posterior amplifies small KS differences.**
- The null-KDE weight relative to a KS at the null mean is 0.44 at +1 sd, 0.15 at +2 sd and 0.04 at +3 sd. Cells above
  +3 sd get zero weight.
- Median z and pass rate:

| | W young | W old | DSEP4 young | DSEP4 old |
|---|---|---|---|---|
| M30, median z | +4.4 | +2.8 | | |
| M30, pass | 12 % | 59 % | 68 % | 0 % |
| M15, median z | +6.6 | +4.4 | | |
| M15, pass | 1 % | 16 % | | |

- Total weight, young vs old:

| | W | DSEP4 |
|---|---|---|
| M30 | 79 vs 580 | 814 vs 0 |
| M15 | 37 vs 755 | 345 vs 15 |

**5. The old cells sit at the corner of the box.**

| | old W cell | literature |
|---|---|---|
| M30 | mu 14.61, E 0.011 | mu0 14.60 +- 0.085, E 0.048 +- 0.011 |
| M15 | mu 15.30 (box floor), E 0.019 | E 0.101 +- 0.012 |

- In M30 the old cell's mu0 (14.58) agrees with the literature, better than the young cells (+2 sd). Its E is 3.3 sd low.
- In M15 the old cell's E is 6.6 sd below the literature, against 3.8-5.3 sd for the young cells. A literature
  reddening prior would penalise M15's old cells but not M30's.

**Reading.** The emulator worsens the published-age fit by 1-2 null sd and does not worsen the old-age fit. The weight
and the 3-sigma cut turn that into a 7-20x weight ratio, and the old ages win. Our 2025 physics (redder giant branch, and
possibly the 0.69 Msun seam) gives the old solution something real to grow from.

## sCMDs over the data, best cells anywhere, and the 95 vs 99 test (2026-12-18, later)

- `why_old_overlay_<CL>.png` shows each cell's sCMD over the fit stars.
  - The main sequence and turnoff match for every model.
  - The misfit is in the subgiant branch and lower giant branch. At the published age, our models' SGB/lower RGB lies
    too red or too faint against the data, for W and DSEP4 alike (M30: DSEP4 at 11.9, W at 12.2 and 11.9).
  - Ying's isochrones line it up at 11.8 (M30) and 12.6 Gyr (M15).
  - W's old M30 cell (16.3 Gyr) lines up the SGB and RGB too.
  - In M15, in MIST colours, every model's RGB stays too red, even at 15.7 Gyr.
- **No better cell exists in the stored grids**, including outside Ying's box. Best p values:
  - M30: W 0.20-0.22, DSEP4 0.19, Ying 0.17.
  - M15: Ying 0.40 (KS 0.0078; the null median is 0.0072), W 0.12 in the box / 0.17 anywhere (16.0 Gyr, mu 15.26),
    DSEP4 0.03.
- **`q99_test.py`** (job 11445894, 108 tasks; `q99.batch`, `q99_tasks.txt`):
  - It re-scores the 5 best stored cells per (set, age) on a 0.4 Gyr grid with the 99th percentile instead of the 95th
    (Ying used the 99th, per stats.ks_2d). It also draws a 1000-draw q95/q99 null per fit.
  - The q95 values reproduce the stored KS to 1e-14.
  - The maximum (classic KS) is contaminated by the few data stars outside the sCMD's hull (0.2-1 %, d up to 0.96).
    The 99th percentile is not: inside-hull only, M30 W old gives 0.0196 vs 0.0197.
  - Results: `q99_summary.txt`, `q99_posteriors.png`.

## Why only W uses 15-17 Gyr (`ks_vs_age.py`, `ks_vs_age.png/.txt`; M30, 8 trackfix sets)

- **On sets 20814 and 20273, the real DSEP4 tracks fit best at 16 Gyr once the main sequence is rebuilt from the tracks.**
  - KS 0.0145 and 0.0171, the same narrow minimum as W (16.3 Gyr: 0.0143; 15.9 Gyr: 0.0182).
  - pyeep isochrones of the same tracks miss it: they are wrong above 14 Gyr.
  - Ying's isochrones do not reach it in his box either.
- **Removing only the 0.69/0.70 Msun physics-switch brightness step removes the minimum.** Both sets go back to 12 Gyr
  (0.0224, 0.0222).
- **On the other 6 sets, every reference is young (11.6-12.6 Gyr).**
  - W's young fits are worse on every one of them, by 0.004-0.008 (the age-head masses).
  - W keeps a secondary 15-16 Gyr valley where the real tracks have already failed: 20228 at 15.6 (0.0222), 20934 at
    15.6, 20299 at 14.6-15.6.
- **Reading.** W takes the 16 Gyr minimum from the real tracks, where it is created by the switch seam. Its own errors
  (worse young fits, old valleys the tracks do not have) and the strict weight do the rest.
