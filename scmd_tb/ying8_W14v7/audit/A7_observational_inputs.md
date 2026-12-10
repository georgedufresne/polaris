# A7 audit: observational inputs of every cluster fit (photometry, ASTs, fit-star selection, MS width)

Auditor A7, 2026-12-10. Read-only audit; scripts and outputs in `audit/A7_work/` (first, interrupted run 2026-12-09
produced A7_common.py, A7_m15_trunc.*, A7_ast_rows.*, A7_ast_offsets*, A7_ctx_width*, A7_ngc6791_obs.*,
A7_width_valley*; they were re-read and re-checked here and are cited where reused). Paths are relative to
`/dartfs-hpc/scratch/f007058/` unless absolute. Code = frozen `scmd_tb/m15_final_W14v7_1000/code/isochronetoolbox/scmd/`.

Findings are appended as they are established.

## Summary table of inputs (from each fit's setup.json; verified by script, A7_work/A7_common.py)

All GC fits: `cut="ridge"` (ridge_width 0.15, warp from turnoff, smoothing 5e-5), `zp_correct=True` (zp_k 50),
`ast_errors="nearest"` (k 30, metric "crowding", **ast_split False**), `radial="corrected"`, `radial_source="raw"`
(radial_loose 0.3, cfloor 0.1), `crn=True`, `martin_sign=False`, window SGB +- 2.0 mag, pad 1.0,
**extra_sigma_v = extra_sigma_i = 0 and extra_sigma_table = [] (no PSF-mismatch scatter in any production fit)**.
The `obs`/`fit_stars` fields are not used with cut="ridge" (pipeline.py:307-327 replaces them by the ridge-cut
obs_raw); NGC 6362's `obs` = fiducial_lines.csv is therefore a harmless placeholder.

| fit | obs_raw | AST table | zp_v / zp_i | short/long V / I | sgb_v | BSS exclusion box (colour; F606W) | zp_mag_frac | fit stars |
|---|---|---|---|---|---|---|---|---|
| M15 (D4, W, yingiso) | Files_from_Martin/M15_data/M15.dat (TRUNCATED) | m15_grid_d4/inputs/M15artstars.csv | 31.6176 / 30.8912 | 17.50 / 16.65 | 18.64 | 0.368-0.568; 17.12-18.37 | 0.57 | 32085 |
| 47 Tuc (D4, W) | Files_from_Martin/47Tuc_data/47Tuc.dat | 47Tuc_data/47Tucartstars.dat | 30.5911 / 29.7079 | 16.48 / 15.55 | 17.02 | 0.40-0.60; 15.5-16.75 | 0.08 | 47418 |
| NGC 4147 (W, yingiso) | inputs/NGC4147/NGC4147.dat | NGC4147artstars.csv | 32.6706 / 31.7851 | 18.49 / 17.61 | 19.77 | 0.318-0.518; 18.25-19.5 | 0.57 | 4203 |
| NGC 5053 | inputs/NGC5053/NGC5053.dat | NGC5053artstars.csv | 32.6734 / 31.8202 | 18.53 / 17.61 | 19.45 | 0.299-0.499; 17.93-19.18 | 0.57 | 2014 |
| NGC 5466 | inputs/NGC5466/NGC5466.dat | NGC5466artstars.csv | 32.6730 / 31.8198 | 18.44 / 17.63 | 19.28 | 0.299-0.499; 17.76-19.01 | 0.57 | 3215 |
| NGC 6362 | inputs/NGC6362/NGC6362.dat | NGC6362artstars.csv (71,000 rows) | 31.6287 / 30.9003 | 17.33 / 16.70 | 18.24 | 0.415-0.615; 16.72-17.97 | 0.57 | 6300 |
| M55 | inputs/M55/M55.dat | M55artstars.csv | 30.9626 / 30.2245 | 16.86 / 16.08 | 17.29 | 0.417-0.617; 15.77-17.02 | 0.57 | 6206 |
| M30 | inputs/M30/M30.dat | M30artstars.csv | 31.7105 / 30.8259 | 17.60 / 16.66 | 18.00 | 0.326-0.526; 16.48-17.73 | 0.57 | 8441 |

## F1. M15: every M15 fit reads a truncated catalogue (14.3 % of rows, 8.2 % of fit stars, all at r > 800 px) -- severity medium

**What.** `Files_from_Martin/M15_data/M15.dat` (obs_raw of m15_final_mc_refined, m15_final_W14v7_1000_refined,
m15_final_yingiso_refined) is byte-identical to the first 231,847 lines of the ACS catalogue
`scmd_tb/ying8_W14v7/inputs/acs/NGC7078.M15/final/REAL/NGC7078R.RDVIQ.cal.adj.zpt` (270,681 lines; `cmp` of the
prefixes: identical) and ends in the middle of row 231,846 (`231846 2520.009 4798.502 22.728 0.0470 0.867 ` then EOF).
Its size, 41,500,672 bytes, is exactly 10,132 x 4096: an interrupted copy cut at a block boundary, not a selection.
The catalogue rows are ordered roughly by y, so the missing 38,832 rows (14.3 %) are the top of the field
(y 3988-5602, x 1200-5444): 70 % of all stars with y > 4000 are missing.
Ying's own M15 fit stars (`Files_from_Martin/M15_data/M15_fitstars_2dKS.dat`, 31,444 stars, max y 4987) come from the
same truncated file, so his published M15 age (and our "Ying's code replica") share the defect.

**Evidence** (`A7_work/A7_m15_trunc.py` -> `A7_m15_trunc.txt`, re-run 2026-12-10: identical output; production
ridge cut + zp map rebuilt with the frozen code):

| | truncated (production) | full catalogue |
|---|---|---|
| rows | 231,846 | 270,678 |
| fit stars, F606W 16.64-20.64 | 32,085 | 34,938 (2,853 = 8.2 % missing; 2,841 of them in the missing rows) |
| radial-distribution stars (radial_source raw) | 60,922, median r 843 px | 66,941, median r 925 px |

Missing share of the full fit stars by radius (px from the centre 3009.6, 2997.7): 0 % inside 800 px; 5.6 % at 800-1200;
17.8 % at 1200-1600; 20.5 % at 1600-2000; 25.7 % at 2000-2500; 43 % at 2500-3000. Median radius of the missing fit stars
1675 px vs 778 px for the kept ones. Luminosity function shares of missing vs kept stars agree within 0.01-0.035 per
0.5 mag (missing stars are slightly fainter-weighted: 0.372 vs 0.337 in the faintest bin, as expected for the less
crowded outskirts). Raw colour of the missing stars is 0.009-0.015 mag bluer than the kept stars at the same F606W
(a detector zero-point pattern); after the zp map the difference is <= 0.0035 (median ~0.001). The zp map (full run)
averages -0.0106 over the missing region vs +0.0013 elsewhere. Ridge colour, truncated minus full run: +0.0017 (MS
19.04-20.64, max 0.0020) and +0.0013 (RGB 16.64-18.04, max 0.0017) -- a near-uniform shift.

**Likely effect on ages.** The fit is internally consistent: the radial distribution the sCMD draws from is built from
the same truncated file, so the model reproduces the observed (more crowded) radial mix (radius percentiles of the
sCMD and observed fit stars agree to <= 6 px, A7_ctx_width_M15.txt). What is lost is 8 % of the statistical power
(the KS null scales ~ n^-1/2: ~4 %) and a ~0.0015 mag uniform colour shift that E absorbs (E grid step 0.001).
The truncation cannot by itself explain the M15 age disagreements (DSEP4 14.21 vs Ying 13.39), since Ying's fit used
the same truncated stars. A direct KS test of the age valley is in F1b below.

**Fix.** Replace obs_raw by the full catalogue (it is already on disk) for any future M15 fit; the radial-distribution
and zp-map inputs then follow automatically.

## F2. 47 Tuc and all ying8 raw photometry files are complete, byte-identical copies of the ACS catalogues -- info

`cmp`: `Files_from_Martin/47Tuc_data/47Tuc.dat` == `inputs/acs/NGC0104.47T/final/REAL/NGC0104R.RDVIQ.cal.adj.zpt`
(158,157 lines); `inputs/<CL>/<CL>.dat` == `acs/<dir>/final/REAL/<NGC>R.RDVIQ.cal.adj.zpt` for M30 (73,713 lines),
M55 (47,164), NGC 4147 (21,882), NGC 5053 (26,881), NGC 5466 (33,248), NGC 6362 (34,794). No truncation elsewhere.

## F3. Artificial-star tables: provenance and row matching verified -- info

`A7_work/A7_ast_rows.py` -> `A7_ast_rows.txt`. For all 8 clusters, column 19 of `<NGC>A.XYVIQ` (input number) runs
1..n in order, so row k of the output is input k of `ARTSTAR.LIST`; the setup AST tables equal ARTSTAR.LIST cols 1-4
next to A.XYVIQ cols 1-4 to 6e-4 (rounding of the %.4f CSV) for every cluster (M15artstars.csv, 47Tucartstars.dat,
and the six ying8 tables). Recovery (0.5 px and 0.75 mag in both bands): M15 0.834, 47 Tuc 0.753, M30 0.913,
M55 0.943, NGC 4147 0.936, NGC 5053 0.969, NGC 5466 0.964, NGC 6362 0.941. Median |input-output position| of all
rows 0.005-0.013 px. Inputs span F606W_inst -17 to -5, radii 0-~3200 px, spread like the field.
(The rows with |dpos| > 5 px are non-recoveries; their outputs carry real magnitudes, no sentinel values to
misinterpret.)

## F4. NGC 6362: truncated AST run (71,000 of 99,999) is an unbiased subsample -- info

The output stops at input 71,000 (prep_cluster.py:52-61 uses inputs 1-71,000 and drops the rest; never-inserted stars
are not counted as lost: correct). The inputs are randomly ordered: used vs dropped inputs have radius percentiles
10/50/90 = 594/1390/2135 vs 598/1400/2143 px, instrumental F606W 10/50/90 = -15.78/-10.99/-6.22 vs
-15.76/-10.98/-6.18, mean position (3000, 2991) vs (2993, 3001); two-sample KS p = 0.30 (radius) and 0.44 (F606W).
Recovered ASTs per 0.5 mag in the window: ~2,800-3,000 (vs ~4,100 for the other clusters): enough for 30-star
neighbourhoods. No bias; only ~30 % fewer error samples (slightly more AST-resampling noise in the bootstrap).

## F5. AST zero points: M15 and 47 Tuc setups use unexplained values 0.004-0.012 mag below the real-star rule -- low

prep_cluster.py:9-15 documents the rule (median calibrated - instrumental magnitude of the real stars in the window;
<NGC>R.RDVIQ.cal.adj.zpt minus <NGC>R.XYVIQ, `real_zero_points`, prep_cluster.py:66-71): M15 31.630 / 30.902,
47 Tuc 30.595 / 29.711. Setups: M15 31.6176 / 30.8912 (0.012 / 0.011 below; "origin not recorded", prep_cluster.py:14);
47 Tuc 30.5911 / 29.7079 (0.004 / 0.003 below; the PRESETS value 30.5742 / 29.6777 at pipeline.py:157 is not used).
The ying8 values are the rule's output (prep.json). Real stars' calibrated - instrumental offsets also drift with
magnitude by ~0.002 mag/mag and differ by ~0.02 between short and long exposures (A7_work/A7_ast_offsets_a.txt,
e.g. M15 long V 31.6338 at F606W 17.1-17.6 to 31.6255 at 21.1-21.6; short 31.6558-31.6241), but these terms are already
in the calibrated photometry; the AST outputs are on the instrumental scale of the inputs.

**Role in the model.** zp only converts a synthetic star's apparent magnitude to the instrumental frame in which its
artificial-star neighbours are looked up (ast.py:514, 336-337, 354) and selects ASTs in the zp-map reference range
(ast.py:166-171). The photometric error applied is the AST's own (input - output) difference, so a zp error does not
shift the sCMD; it only picks neighbours 0.012 mag off in magnitude, against a neighbourhood scale of 0.1 mag
(ast_scale_mag) over which the AST error distribution changes by a few per cent.

**Effect on ages.** Negligible (< 0.01 Gyr expected; error widths change by ~1 % per 0.1 mag at the turnoff).
**Fix.** Use the rule's values for M15/47 Tuc for consistency when the M15 inputs are rebuilt from the full catalogue.

## F6. AST (input - output) offsets are ~0.001 mag; no short/long scale offset leaks into the sCMDs -- info

A7_work/A7_ast_offsets.py -> A7_ast_offsets_a.txt / _b.txt: median (input - output) of recovered ASTs per 0.5 mag over
SGB +- 3 mag: |dV|, |dI| <= 0.0019 and |d(V-I)| <= 0.0011 for every cluster (M15 and 47 Tuc +0.001 at the bright end,
-0.001 at the faint end; ying8 clusters <= 0.0006 in colour). The large medians (+0.02 to +0.05) of the few faint ASTs
whose output came only from the short exposures (<= 2 % of the stars in those bins) are a recovery-selection effect.
So the error model adds no systematic colour or magnitude offset.

## F7. Short/long exposure boundaries: no colour step at the boundary; regimes mixed as in the data -- info

A7_work/A7_shortlong.py -> A7_shortlong.txt. Fit stars (zp-corrected) within +-0.4 mag of the F606W boundary, colour
offset from the ridge after removing each 0.1-mag bin's median, short-exposure minus long-exposure stars:
M15 +0.0025 +- 0.0013 (n 336/481), 47 Tuc +0.0011 +- 0.0009, M30 +0.0010 +- 0.0018, M55 +0.0000 +- 0.0015,
NGC 4147 +0.0026 +- 0.0027, NGC 5053 +0.0000 +- 0.0037, NGC 5466 -0.0014 +- 0.0017, NGC 6362 +0.0018 +- 0.0022;
at the F814W boundary all within +-0.002 (+-0.001-0.003). Only M15 is a 2-sigma step of 0.0025 mag in the 17.1-17.9
RGB region (where a 0.0025 offset is far below the RGB width 0.013-0.016). The share of long-exposure measurements vs
F606W in the ASTs tracks the real stars (e.g. M15 at 17.3/17.5/17.7: real 0.33/0.82/0.97, AST 0.21/0.72/0.98; the
ASTs are binned by input magnitude, the real stars by measured magnitude, which explains the ~0.1 lag). With
`ast_split=False` the drawn AST's own regime sets the error, which reproduces this mix. The boundaries from the 50 %
rule (prep_cluster.py:81-101) agree with Ying's by-eye M15 values (17.5 / 16.65, prep_cluster.py:15-17) and only
matter to the legacy `independent` binning, not to the production `nearest` model.
**Effect on ages:** none expected.

## F8. Fit-star selection: our ridge cut keeps 99.8-100 % of Ying's fit stars plus 1-3 % more -- info

A7_work/A7_fitstar_compare.py -> A7_fitstar_compare.txt (stars matched by x, y < 0.01 px):

| cluster | ours (ridge 0.15) | Ying's file | Ying's in ours | ours in Ying's | his - our colour (matched) |
|---|---|---|---|---|---|
| M15 | 32,085 | M15_fitstars_2dKS.dat 31,444 (max y 4987: truncated file) | 0.998 | 0.978 | -0.0007, rms 0.0087 (his not zp-corrected) |
| 47 Tuc | 47,418 | 47Tuc_fitstars_2dKS.dat 46,538 | 1.000 | 0.981 | +0.0001, rms 0.0072 (not corrected) |
| NGC 4147 | 4,203 | ying_NGC4147_fitstars_2dKS_ZPCR.dat 4,136 | 1.000 | 0.984 | -0.0001, rms 0.0026 |
| NGC 5053 | 2,014 | 1,979 | 1.000 | 0.983 | -0.0010, rms 0.0026 |
| NGC 5466 | 3,215 | 3,188 | 0.999 | 0.990 | -0.0007, rms 0.0024 |
| M55 | 6,206 | 6,130 | 0.999 | 0.987 | -0.0002, rms 0.0019 |
| M30 | 8,441 | 8,328 | 1.000 | 0.986 | +0.0000, rms 0.0024 |
| NGC 6362 | 6,300 | (no file) | | | |

The extra 1-3 % of our stars are spread over RGB, SGB/turnoff and MS in proportion (e.g. M15 RGB 1349 vs 1334,
SGB/TO 6497 vs 6428, MS 24239 vs 23680), i.e. our band is marginally wider than his 0.08-mag fiducial band in the
error tails. Since the sCMD gets the same ridge cut around a ridge traced through its own stars (ast.py:551-563), the
choice of cut is applied symmetrically. `Files_from_Martin/M15_data/M15_fitstars_2dKS_ZPCR.dat` (45,736 stars,
y up to 5576) shares no star with our M15 set (consistent with the memory note that Martin's M15 ZPCR files are M2).
Our zp-corrected colours agree with Ying's own ZPCR colours to rms 0.002-0.003 for the ying8 clusters: the two
zero-point maps are equivalent.
**Effect on ages:** none from the cut definition itself (the posterior's sensitivity to the cut width found earlier
for NGC 4147 is an isochrone-shape issue, README "NGC 4147 ...").

## F1b. M15 truncation test: the full catalogue leaves the DSEP4 age valley in place (minimum 14.0-14.5 Gyr in both) -- info (closes F1's question)

A7_work/A7_m15_full_valley.py -> A7_m15_full_valley_M15_D4.txt (+ the 13.0 Gyr row from the timing run). At the
per-age best cell of the M15 DSEP4 fit inside the Ying box (A5_work/red/M15_D4.csv), KS of production sCMDs (CRN seed
+ 2 more seeds) against the truncated observed set (production context) and against the full-catalogue set (context
rebuilt with obs_raw = the full ACS file: ridge, zp map, radial distribution and star count 34,938 all follow); E
re-optimised by +-0.002 for the full set (it always prefers E - 0.002, matching the 0.0017 mag redder ridge of the
truncated set, F1):

| age | run | mu | E | KS truncated mean (sd) | KS full at E | KS full at best E |
|---|---|---|---|---|---|---|
| 11.0 | 10499 | 15.60 | 0.099 | 0.02768 (0.00119) | 0.03714 | 0.02763 (E 0.097) |
| 12.0 | 10208 | 15.57 | 0.083 | 0.01958 (0.00089) | 0.02719 | 0.01962 (0.081) |
| 12.5 | 10386 | 15.50 | 0.082 | 0.02023 (0.00103) | 0.02697 | 0.02031 (0.080) |
| 13.0 | 10399 | 15.46 | 0.083 | 0.02054 (0.00100) | 0.02539 | 0.02219 (0.081) |
| 13.5 | 10425 | 15.50 | 0.083 | 0.02165 (0.00134) | 0.02981 | 0.02176 (0.081) |
| 14.0 | 10179 | 15.54 | 0.089 | 0.01464 (0.00011) | 0.01996 | 0.01625 (0.087) |
| 14.5 | 10280 | 15.55 | 0.087 | 0.01531 (0.00040) | 0.01987 | 0.01621 (0.085) |
| 15.0 | 10293 | 15.55 | 0.082 | 0.02012 (0.00049) | 0.02538 | 0.02271 (0.080) |

The valley has the same shape and the same minimum (14.0-14.5 Gyr) with the full catalogue; the full-set KS values
are higher by 0.000-0.0026 at the best E, mostly at old ages, partly because the best E for the full set sits at or
below the box's E >= 0.08 edge for 12-13.5 Gyr and the E scan was only +-0.002. Limitations: per-age best cells of the
truncated fit, mu not re-optimised, 3 seeds. Conclusion: the truncated catalogue is a data-integrity error worth fixing,
but it is not what separates our M15 ages from Ying's (he used the same truncated stars) and it moves the M15 age by
much less than the posterior width (estimate < 0.2 Gyr; needs a refit on the full file to quantify).

## F9. SGB point, fit window and blue-straggler exclusion box -- info

A7_work/A7_bss_box.py -> A7_bss_box.txt. The exclusion box (make_setups.py:88: colour turnoff-0.12 to turnoff+0.08,
F606W SGB-1.52 to SGB-0.27; M15/47 Tuc by hand) lies 0.03-0.05 mag blueward of the observed ridge everywhere in its
magnitude range (ridge colour there: M15 0.597-0.695 vs box red edge 0.568; 47 Tuc 0.668-0.705 vs 0.600; M30
0.568-0.659 vs 0.526; M55 0.652-0.736 vs 0.617; NGC 4147 0.570-0.651 vs 0.518; NGC 5053 0.530-0.637 vs 0.499;
NGC 5466 0.547-0.641 vs 0.499; NGC 6362 0.658-0.715 vs 0.615). Ridge-band stars it removes: M15 112 of 32,197
(0.35 %, F606W 17.87-18.37, colour ~0.52: blends/BSS just above the turnoff-colour SGB), 47 Tuc 74 (0.16 %),
NGC 6362 12, M55 5, NGC 5466 2, M30 1, NGC 4147 1, NGC 5053 0. It is applied identically to the observed and the
synthetic stars (ridge.py:258-276, `in_box` in both `select` and the trace box), so it removes information
symmetrically and cannot bias the fit.
SGB point: Ying's definition (ridge point 0.05 mag redder than the turnoff on the bright side) applied to our
production ridge gives M15 18.615 (setup 18.64), 47 Tuc 17.038 (17.02), M30 18.100 (18.0), M55 17.363 (17.29),
NGC 4147 19.790 (19.77), NGC 5053 19.526 (19.45), NGC 5466 19.386 (19.28), NGC 6362 18.214 (18.24). The ying8 setups
use Ying's own SGB values (make_setups.py:35, "fit-star window centre"), up to 0.11 mag brighter than our ridge's
(NGC 5466, M30). The SGB value only sets the window centre (SGB +- 2 mag) applied to both observed and synthetic stars
and the zp_ref/box placements, so a 0.1 mag offset moves the window, not the model: no age bias.

## F10. Colour zero-point map: mean ~0, so zp_mag_frac = 0.57 copied to the ying8 clusters cannot shift ages -- low

A7_work/A7_zpmap.py -> A7_zpmap.txt. The map (ast.py:147-184) on the production fit stars: rms M15 0.0087, 47 Tuc
0.0072, M30 0.0062, M55 0.0064, NGC 4147 0.0049, NGC 5053 0.0055, NGC 5466 0.0048, NGC 6362 0.0053; mean on the fit
stars |mean| <= 0.0010 (NGC 5053 -0.0010, others <= 0.0005), on SGB +- 0.3 mag <= 0.0008. The F606W shift that
zp_mag_frac applies (pipeline.py:321) therefore averages <= 0.0006 mag (NGC 5053 +0.00056, M55 +0.00029, NGC 5466
+0.00028, others <= 0.0002): far too small to move a turnoff/SGB age (~0.005 Gyr).
The share k itself is poorly determined: re-running the per-star test of m15_errchain/diag/diag3.py with generic
windows (SGB stars turnoff+0.045..+0.15 within 0.2 mag of the ridge, MS SGB+0.75..+2.0, K 50-100 nearest MS stars,
noise-corrected slope) gives M15 0.82 (1 sigma 0.62-1.03; diag3.py's own windows gave 0.57), 47 Tuc 0.48 (0.33-0.63;
tuc_errchain/diag gave 0.08), M30 0.45 (-0.01..0.88), M55 1.45 (0.93-1.92), NGC 4147 -0.25 (-0.93..0.37),
NGC 5053 2.17 (0.98-3.17), NGC 5466 1.04 (-0.01..1.95), NGC 6362 -0.12 (-0.67..0.40). So 0.57 has no measured basis
for the ying8 clusters, and even M15's and 47 Tuc's values depend on the windows; but because the map is mean-zero,
k only redistributes stars locally by k x 0.005 mag rms in F606W (SGB slightly blurred or sharpened).
**Effect on ages:** negligible as a bias; a small change of the SGB width.
**Fix/test:** set zp_mag_frac = 0 (colour-only correction) or measure k per cluster with fixed, documented windows;
a KS test at the best cells with k = 0 vs 0.57 would confirm (expected difference < seed noise).

## F11. NGC 6791 Gaia inputs: real catalogue is clean; all existing NGC 6791 fits used the 8.3 Gyr mock -- (already confirmed elsewhere; data side) info

The pipeline data copies are byte-identical to the home files (`cmp`): `tuc_grid_v3/code/data/ngc6791/obs_gaia_cleaned_no_blue_stragglers.csv`
== `~/cleaned_ngc6791_no_blue_stragglers.csv` (real Gaia: 2,073 stars, 1,825 "blue" + 248 "red" region, G 15.88-18.88,
BP-RP 1.02-1.44, no duplicate source ids, no NaN; 1,182 in the KS window BP-RP 0.9-1.7, G 16.25-18.0) and
`obs_referee_chaboyer_DM13.280_EBV0.200_age8.3Gyr_001.csv` == the referee mock (1,180 stars, all in the window).
A7_work/A7_ngc6791_obs.txt: no star is shared between mock and real (0 identical (BP-RP, G) pairs), but the pipeline's
2D KS between them is 0.0198 (real as reference) / 0.0238 (mock as reference), below the NGC 6791 bootstrap null
mean 0.0268 +- 0.0067 and comparable to mock-vs-mock (mock 001 vs 002-014: 0.0264 +- 0.0046). Median colours per 0.25
mag agree to <= 0.014 below G 17 (turnoff/MS) and differ by 0.012-0.033 on the sparse subgiant/RGB bins above G 17
(22-39 stars per bin). So the mock is statistically indistinguishable from the real CMD at this KS, which is why the
mock-recovery ages (8.39-8.53) look like plausible cluster ages; they remain a recovery test of the 8.3 Gyr input.
The real-data rerun (scmd_ngc6791_real, started 2026-12-10) is the fix; nothing else in the observed inputs is wrong.

## F12. Radial distribution and completeness correction (radial="corrected", radial_source="raw") reproduce the observed radii -- info

A7_work/A7_ctx_width.py / A7_ctx_width2.py -> A7_ctx_width_<CL>.txt (production context, best cell of each fit, CRN
draw). Radius percentiles 10/50/90 of the synthetic fit stars vs the observed fit stars (px): M15 240/783/1831 vs
236/778/1825; 47 Tuc 363/1125/2083 vs 360/1113/2083; M30 189/846/1936 vs 187/826/1942; M55 600/1497/2269 vs
588/1498/2271; NGC 4147 136/566/1605 vs 135/559/1589; NGC 5053 619/1473/2236 vs 597/1492/2249; NGC 5466
564/1464/2248 vs 565/1480/2261; NGC 6362 576/1452/2220 vs 572/1447/2224. Completeness of the radial-distribution
stars (k = 100 nearest ASTs): median 0.96 (M15; 0.66-0.70 inside 200 px, min 0.14), 0.97 (47 Tuc), 0.99-1.00 others;
the 1/c weight floor (cfloor 0.1) is never reached (share c < 0.1 = 0 everywhere). So the completeness-corrected radial
model, with the crowding-dependent AST losses applied afterwards, returns the observed radial mix to <= 2 % in radius:
verified OK. Minor: the cluster centre is the mean of the fit stars within 200 px of (3000, 3000) (ast.py:56-62,
343), only 20 (NGC 5053), 39 (NGC 5466), 70 (M55), 79 (NGC 6362) stars, and the AST radii use the AST centre
(ast.py:228-229): offsets 9-28 px between the two. This matters only where errors depend on radius on a 20-px scale,
i.e. the cores of M15/47 Tuc/M30 (centres there from 900-2400 stars, offsets 13-23 px): negligible.

## F13. Main-sequence width deficit: a ~0.005-0.009 mag colour floor in every cluster, not tied to crowding; evidence it is PSF mismatch -- medium

**Measurement** (A7_work/A7_ctx_width_<CL>.txt: production context, best cell of each fit, CRN draw; robust sigma of
the colour offset from each CMD's own ridge, F606W SGB+0.6..SGB+1.9; agrees with logs/test_unit_*.out to the
draw-to-draw noise of the sCMD width, e.g. NGC 4147 sCMD 0.0080 here vs 0.0090 in test_unit_11323635_3.out):

| cluster | obs width | sCMD width | excess (quadrature) | obs/sCMD | excess by radius quartile, inner -> outer | median AST completeness at MS, inner quartile |
|---|---|---|---|---|---|---|
| M15 | 0.0148 | 0.0121 | 0.0084 | 1.22 | 0.0053 / 0.0096 / 0.0074 / 0.0065 | 0.84 |
| 47 Tuc | 0.0121 | 0.0088 | 0.0084 | 1.38 | 0.0084 / 0.0080 / 0.0074 / 0.0074 | 0.90 |
| M30 | 0.0089 | 0.0061 | 0.0064 | 1.46 | 0.0096 / 0.0064 / 0.0055 / 0.0057 | 0.97 |
| NGC 4147 | 0.0095 | 0.0080 | 0.0050 | 1.19 | 0.0091 / 0.0039 / 0.0039 / 0.0042 | 0.98 |
| M55 | 0.0077 | 0.0050 | 0.0059 | 1.54 | 0.0065 / 0.0057 / 0.0056 / 0.0058 | 1.00 |
| NGC 6362 | 0.0086 | 0.0056 | 0.0065 | 1.54 | 0.0075 / 0.0051 / 0.0057 / 0.0081 | 0.99 |
| NGC 5466 | 0.0084 | 0.0058 | 0.0061 | 1.45 | 0.0078 / 0.0051 / 0.0053 / 0.0073 | 1.00 |
| NGC 5053 | 0.0113 | 0.0073 | 0.0087 | 1.55 | 0.0085 / 0.0080 / 0.0097 / 0.0094 | 1.00 |

Per F606W bin the excess is 0.004-0.009 on the upper MS and falls to 0-0.005 in the faintest bin of every cluster,
where the AST errors dominate. Tails (share with |offset| > 0.03) are reproduced: M15 0.157 obs vs 0.146 sCMD,
47 Tuc 0.114/0.104, NGC 5053 0.072/0.076; NGC 6362 0.074/0.047 and M55 0.054/0.040 have somewhat heavier observed tails.

**Not crowding.** The absolute excess is the same in the most crowded clusters (M15, 47 Tuc 0.0084) as in the
sparsest (NGC 5053 0.0087), and within each cluster it does not grow outward (it is flat, or highest in the innermost
quartile for M30 and NGC 4147). What scales with crowding is the AST width, so the *relative* deficit is largest in
sparse clusters (obs/sCMD 1.45-1.55 for M55, NGC 5053, NGC 5466, NGC 6362 vs 1.22 for M15) -- which is what Ying et al.
2025 (sect. 4.1, A1_dl_ying2025/ying2025_raw.txt lines 868-925) describe: "For a less crowded GC, such as M55, PSF
modeling can be the dominant source of uncertainty. In fitting artificial stars, the same PSF was used as that used
to create them ... Therefore, we cannot expect the same perfect match of the PSF with the real PSF of real stars
(Milone et al. 2012)". Milone et al. 2012 (A&A 540, A16, sect. 3.2-3.3; A1_pdf/m12_raw.txt lines 1466-1517) quantify
exactly this as Delta sigma_VI = sqrt(sigma_REAL^2 - sigma_ARTS^2) of the MS colour spread and add Gaussian noise of
that size in colour to the artificial stars.

**Direct PSF test** (new; A7_work/A7_qfit_psf.py -> A7_qfit_psf.txt). The catalogues carry the PSF-fit quality qfit
for real stars (RDVIQ columns qfitV/qfitI) and for the artificial stars (A.XYVIQ columns 15-16). On the MS, in matched
radius quartiles, median qfitV real / AST: M15 0.103/0.064 (core) to 0.024/0.017 (outer); 47 Tuc 0.035/0.030 to
0.019/0.013; M30 0.024/0.015 to 0.023/0.011; M55 0.019/0.011 to 0.025/0.011; NGC 4147 0.030/0.023 to 0.027/0.016;
NGC 5053 0.029/0.014 to 0.044/0.014; NGC 5466 0.026/0.014 to 0.037/0.013; NGC 6362 0.029/0.014 to 0.060/0.013.
Real stars always fit the PSF worse than artificial stars (1.2-1.6x in crowded cores, 2-4.6x in the sparse clusters'
outskirts), and in the sparse clusters the real-star qfit rises towards the field edge while the AST qfit stays flat:
the signature of PSF variations (focus/breathing, position on the detector) that injected-and-refit artificial stars
cannot contain. The observed MS width also rises steeply with qfit (A7_work/A7_width_quality.txt: width in qfit
quartiles, e.g. NGC 5053 0.0083/0.0101/0.0114/0.0151, NGC 4147 0.0067/0.0080/0.0097/0.0176, M15
0.0084/0.0115/0.0174/0.0347), and with fewer exposures (Nexp 2-6: 1.2-1.5x wider), while it does not depend on the
neighbour-flux column `oth` in the sparse clusters (NGC 5053 0.0114 in all quartiles). So the excess is real-star
PSF/measurement error, as Ying says, with no sign of a crowding or differential-reddening origin (the zp map already
removes spatially smooth colour patterns, rms 0.005-0.009, F10).

**Model consequence.** All production setups have extra_sigma = 0 and extra_sigma_table = [] (summary table), although
the code supports the Milone-style correction (ast.py:523-532) and the original 47 Tuc preset used it
(pipeline.py:174). The sCMDs are therefore ~0.003 mag (in sigma) too narrow in colour on the upper MS in every fit.
Effect on the ages: see F14.

## F14. Effect of the width deficit on the 2D-KS age valley: within seed noise for the ying8 clusters and M15 (low); a real systematic for 47 Tuc (medium)

A7_work/A7_width_valley.py (NGC 5053, first run) and A7_width_valley2.py (others; same code, output bug fixed) ->
A7_width_valley2_<KEY>.txt/.csv. At the per-age best cell of each production fit (A5_work/red/<KEY>_noagelim.csv,
inside the fit's prior box), KS of production sCMDs vs sCMDs with the missing scatter added as independent Gaussian
errors in F606W and F814W (sigma per band = measured colour excess / sqrt 2, the 47 Tuc preset's form), mean over
6 seeds (3 for M15/47 Tuc) including the CRN seed; E re-optimised by +-0.004/0.008 with the scatter (it never moved
by more than 0.004). Seed-averaged KS (production -> with scatter):

| cluster (fit) | colour excess added | ages where the scatter lowers KS | ages where it raises KS | valley minimum, production -> with scatter |
|---|---|---|---|---|
| NGC 4147 (W) | 0.0050 | 8 Gyr (-0.003), 16 (-0.002) | none > 0.0005 | 12.0 -> 12.0 Gyr (0.01899 -> 0.01894) |
| NGC 5053 (W) | 0.0087 | 8-9 (-0.09, seed-unstable cells), 16-17 (-0.002/-0.003) | 11-15 (+0.002 to +0.004) | 11.0 -> 11.0 (0.0295 -> 0.0328; 16 Gyr 0.0352) |
| NGC 5466 (W) | 0.0061 | 9 (-0.004), 14-17 (-0.003 to -0.006) | 10 (+0.002) | 10.0 -> 11.0 (0.02083 -> 0.02194; 10 Gyr 0.02278) |
| NGC 6362 (W) | 0.0065 | 8-9 (-0.003/-0.006) | 14-17 (+0.001/+0.002) | 12.0 -> 13.0 (0.01710 -> 0.01652; 12 Gyr 0.01694) |
| M55 (W) | 0.0059 | 9-10 (-0.004/-0.005) | 11-17 (+0.002 to +0.004) | 16.0 -> 17.0 (0.01485 -> 0.01677; 16 Gyr 0.01858; 11 Gyr 0.02588) |
| M15 (DSEP4, Ying box) | 0.0084 | none | 12-15 (+0.0007 to +0.0023) | 14.0 -> 14.0 (0.01436 -> 0.01552; 12 Gyr 0.02278, 13 0.02275, 15 0.02061) |
| 47 Tuc (DSEP4, D17 box) | 0.0084 | 10 (-0.0013) | 11-13 (+0.0033 to +0.0063) | **12.0 -> 10.0** (0.00981 -> 0.01245; 11 Gyr 0.01623, 12 0.01355, 13 0.01365) |

Seed noise of a cell's KS: sd 0.003-0.006 for the ying8 clusters (2,000-6,300 stars; 6 seeds, so the mean's SE is
~0.002), 0.0002-0.0016 for M15/47 Tuc (32,000-47,000 stars). Hence for the ying8 clusters all KS changes from the
scatter (<= 0.004-0.006 at the relevant ages) are at the 1-3 SE level and the minima move by 0 or 1 Gyr (NGC 5466
10 -> 11, NGC 6362 12 -> 13, M55 16 -> 17 Gyr; NGC 4147 and NGC 5053 unchanged). M15's minimum stays at 14 Gyr.
47 Tuc is the exception: its KS is precise (null 0.0054), its production valley is flat from 11 to 13 Gyr
(per-age best KS 0.0097/0.0100/0.0100), and a constant 0.0059 mag per band of extra scatter raises the 11-13 Gyr cells
by 0.0033-0.0063 (10-20 sigma of the seed noise) but lowers 10 Gyr, moving the minimum to 10 Gyr. This test keeps
each age's production-optimised (run, mu) and adds the scatter also on the SGB/RGB in F606W; the calibrated,
magnitude-dependent table of the original 47 Tuc preset (smaller near the SGB) is tested below.

**47 Tuc with the calibrated table** (A7_work/A7_width_tuc_table.py -> A7_width_tuc_table.txt, _b.txt; the original
preset's per-band sigma vs true F606W, 16.0: 0.0074, 17.8: 0.0031, 18.2: 0.0040, 18.6: 0.0049, 18.9: 0.0059,
pipeline.py:174; 3 seeds; then the best of the cell and its +-0.005 E / +-0.02 mu neighbours):

| age | run | mu | E | KS production mean (sd) | KS with table at the cell (sd) | best neighbour with table |
|---|---|---|---|---|---|---|
| 10.0 | 10880 | 13.43 | 0.011 | 0.01349 (0.00031) | 0.00907 (0.00020) | mu 13.45 (box top), E 0.011: 0.00862 |
| 11.0 | 10101 | 13.44 | 0.030 | 0.01068 (0.00107) | 0.01046 (0.00180) | same cell |
| 12.0 | 10795 | 13.35 | 0.013 | 0.00975 (0.00022) | 0.00704 (0.00037) | same cell |
| 13.0 | 10105 | 13.31 | 0.004 | 0.01075 (0.00063) | 0.00970 (0.00116) | mu 13.29: 0.00926 |
| 14.0 | 10080 | 13.29 | 0.014 | 0.01253 (0.00041) | 0.01187 (0.00069) | same cell |

With the calibrated, magnitude-dependent term the minimum stays at 12 Gyr, but the best-cell KS falls from 0.0098 to
0.0070 (the bootstrap null is 0.0054 +- 0.0017, so the misfit drops from ~2.6 to ~1 sigma), and 10 Gyr (0.0086) and
13 Gyr (0.0093) both fall below the strict cut (null mean + 3 sigma = 0.0105) that production 10 Gyr (0.0135) failed.
The 47 Tuc posterior would therefore widen towards 10 Gyr; its mean could move down by several tenths of a Gyr, and
how far depends on how the PSF term is modelled (the constant per-band version moves the minimum to 10 Gyr).
Because the null is simulated from the same (too narrow) model, the missing term also makes the strict cut too tight
relative to the observed misfit in every cluster (cf. the M15 best KS 0.0134-0.0146 vs null 0.0076 +- 0.0026).

**Conclusion.** For the sparse ying8 clusters and M15 the width deficit does not move the KS valley beyond seed noise
and cannot explain any of the large disagreements with Ying (M55 stays at 16-17 Gyr). For 47 Tuc (and in principle
M15), where the KS is precise, the missing PSF term changes the depth of the valley at 10-13 Gyr enough to change
which cells pass the strict cut: a real systematic for the 47 Tuc age of order 0.5 Gyr, sign probably towards
younger ages. **Fix:** measure the excess vs F606W per cluster (as the 47 Tuc table was) and refit, or at least rerun
the 47 Tuc and M15 posterior cells with extra_sigma_table; report the change as a systematic.

## Per-cluster summary: observational-input errors that could bias the ages

| cluster | input problems found | expected age effect |
|---|---|---|
| M15 (all three fits) | obs_raw truncated (14.3 % rows, 8.2 % fit stars, all r > 800 px, F1); AST zp 0.012 below the rule (F5); zp_mag_frac 0.57 window-dependent (F10); MS width deficit 0.0084 (F13) | valley minimum unchanged with the full catalogue (14.0-14.5 Gyr both, F1b) and with the extra scatter (14 Gyr, F14); zp and zp_mag_frac negligible. Ying's own M15 fit used the same truncated stars. |
| 47 Tuc | photometry complete; zp 0.004 below the rule (harmless); width deficit 0.0084 | the missing PSF term matters here: with the calibrated table 10-13 Gyr all fit within the strict cut, so the posterior widens to younger ages (F14) |
| NGC 4147 | width deficit 0.0050 (innermost quartile 0.0091); zp_mag_frac copied | none measurable (minimum 12 Gyr unchanged) |
| NGC 5053 | width deficit 0.0087 (largest relative, obs/sCMD 1.55); zp_mag_frac copied (map mean -0.0010) | minimum 11 Gyr unchanged |
| NGC 5466 | width deficit 0.0061 | minimum 10 -> 11 Gyr, within seed noise |
| NGC 6362 | AST run 71 % complete (unbiased, F4); width deficit 0.0065 | minimum 12 -> 13 Gyr, within seed noise |
| M55 | width deficit 0.0059 (obs/sCMD 1.54) | minimum stays at 16-17 Gyr: the width cannot explain 15.5 vs Ying's 12.2 |
| M30 | width deficit 0.0064 | not tested (grid finished during the audit); same pattern expected |
| NGC 6791 | all pipelines fit the 8.3 Gyr mock (confirmed earlier); the real Gaia file is clean and statistically close to the mock (F11) | mock-recovery numbers are not the cluster's age; real-data rerun in progress |

Bottom line for A7: the raw photometry (apart from M15's truncated copy), the artificial-star tables and their row
matching, NGC 6362's partial AST run, the zero points, the short/long boundaries, the ridge cut (equivalent to Ying's
fit stars), the blue-straggler box, the colour zero-point map and the radial/completeness model are sound or harmless.
The one systematic shortcoming of the observational model is the missing PSF-mismatch scatter: the sCMDs are
0.005-0.009 mag (quadrature) too narrow in colour, and the qfit comparison shows that this is real-star PSF error, as
Ying says. The 2D KS largely tolerates it, except for 47 Tuc (and possibly M15), whose precise KS changes enough to
widen the posterior. None of the observational inputs can produce the 1-4 Gyr disagreements with Ying for M55, M30,
NGC 4147 or M15; those come from the isochrones and prior boxes, which other auditors cover.

Scripts (all in audit/A7_work/): A7_common.py, A7_m15_trunc.py, A7_m15_full_valley.py, A7_ast_rows.py,
A7_ast_offsets.py, A7_shortlong.py, A7_fitstar_compare.py, A7_bss_box.py, A7_zpmap.py, A7_ngc6791_obs.py,
A7_ctx_width.py / A7_ctx_width2.py, A7_width_quality.py, A7_qfit_psf.py, A7_width_valley.py / A7_width_valley2.py,
A7_width_tuc_table.py, A7_write_findings.py; outputs alongside (.txt / .csv).
END OF REPORT
