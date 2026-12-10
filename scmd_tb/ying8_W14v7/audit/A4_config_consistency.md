# A4 audit: configuration consistency of every fit (2026-12-10)

Auditor A4_config_consistency. Read-only on everything outside `audit/`. Scripts and raw outputs in `audit/A4_work/`.
Partial work of the cut-off first run (2026-12-09, `A4_work/`: tab_setups.py, zpk.py, zpk_*.txt, bc_check.*, check_outputs.py,
out_NGC4147.txt, age_block.py) is reused after re-running/re-checking it here.

Severity scale: critical / high / medium / low / info (info = verified OK).

## 1. Setup tabulation (23 setup.json files)

Script `A4_work/tab_setups.py` -> `A4_work/tab_setups.txt` (re-run 2026-12-10). Fits: M15 DSEP4 (`m15_final_mc`, `_refined`),
M15 W (`m15_final_W14v7_1000`, `_refined`), M15 Ying-iso (`m15_final_yingiso`, `_refined`), 47 Tuc DSEP4/W (`tuc_final_mc`,
`tuc_final_W14v7`, both `_refined`), ying8 `fits/<CL>` and `fits/<CL>_refined` for M55, NGC4147, NGC4147_yingiso, NGC5053,
NGC5466, NGC6362, plus `fits/M30` (M30_refined added in section 3).

### F1 [info] Keys identical in all 23 setups
model "ast", obs_color/mag vi/v, exact_age true, keep 12, ks_percentile 95, window_dmag 2.0, pad 1.0, fid_width 0.08,
martin_sign false, ast_errors "nearest", ast_k 30, ast_metric "crowding", ast_split false, radial "corrected",
radial_source "raw", crn true, crn_seed 20261025, extra_sigma_v/i 0, extra_sigma_table [], zp_correct true, zp_k 50,
cut "ridge", ridge_width 0.15, ridge_margin 0.3, ridge_scales null, ridge_warp [0.04, [[0.055,-0.05],[0.095,-0.15],
[0.135,-0.3],[0.19,-0.45]], -0.5] with ridge_warp_from_turnoff true, ridge_smoothing 5e-5, reddening "evi",
ks_3sigma 0.0105, completeness/scatter_red/scatter_blue = NGC 6791 files. So the statistic (95th-percentile KS, CRN with one
seed, keep 12), AST error model and ridge cut are the same everywhere: no hidden per-cluster statistical difference.
The only differences between a base and its `_refined` setup are `ebv_grid` (0.001 step) - as intended.

### F2 [info] NGC 6791 completeness/scatter files and `ks_3sigma` 0.0105 in every HST setup are inert
`completeness`, `scatter_red/blue` are read only by the Gaia `Context._model_inputs` (`code/isochronetoolbox/scmd/pipeline.py:223-226`);
`ASTContext._model_inputs` (pipeline.py:302-359) overrides it. `ks_3sigma` (47 Tuc's 0.0105) is used only to write
`filtered_ks_scmd.csv` (pipeline.py:603) and a print in `collect` (`__main__.py:156`); every posterior uses the fit's own
bootstrap mean + 3 sigma (`ying8_statistics.py:57`, `__main__.py:185`). Effect on ages: none. Caveat: any
`filtered_ks_scmd.csv` in the ying8/M15 fit dirs is cut at 47 Tuc's 0.0105, not at the cluster's null - do not use them.

### F3 [info] NGC 6362 `obs` = `fit_stars` = `fiducial_lines.csv` is harmless
NGC 6362 has no Ying fit-star file in `Catherine/NGC6362/simulateCMD/`, so `make_setups.py:63-64` points `obs`/`fit_stars`
at the fiducial. With `cut = "ridge"` the obs file is only opened (`pipeline.py:209`) and then replaced by the ridge-cut
raw stars (`pipeline.py:305-327`, `obs = raw[keep]`); `fit_stars` is read only when cut != ridge (pipeline.py:329).
All other ying8 fits point at Ying's ZPCR fit stars, equally unused. Effect: none.

### F4 [info] zp_v, zp_i, short_long_v/i match prep.json for all six ying8 clusters
`fits/<CL>/setup.json` values = `inputs/<CL>/prep.json` (M30 31.7105/30.8259/17.60/16.66; M55 30.9626/30.2245/16.86/16.08;
NGC4147 32.6706/31.7851/18.49/17.61; NGC5053 32.6734/31.8202/18.53/17.61; NGC5466 32.6730/31.8198/18.44/17.63;
NGC6362 31.6287/30.9003/17.33/16.70), copied by `make_setups.py:85`.

### F5 [info] CMD-position settings of the ying8 setups follow their stated rules; BC nodes are the nearest 0.25-dex MIST nodes
Checked against `make_setups.py:68-88` and `inputs/<CL>/prep.json` (msto_vi): kde/ks windows = [TO-0.2, TO+0.8] x [SGB-2, SGB+2]
(M30 0.246-1.246 x 16.0-20.0 from TO 0.4456, SGB 18.00; M55 0.337-1.337 x 15.29-19.29; NGC4147 0.238-1.238 x 17.77-21.77;
NGC5053 0.219-1.219 x 17.45-21.45; NGC5466 0.219-1.219 x 17.28-21.28; NGC6362 0.335-1.335 x 16.24-20.24); ridge_box_color =
[TO-0.17, TO+0.43] (none widened); BSS ridge_exclude = [TO-0.12, TO+0.08] x [SGB-1.52, SGB-0.27]; zp_ref = [SGB+0.66, SGB+1.96].
M15 (TO 0.488, SGB 18.64) obeys the same rules (windows 0.3-1.3 = TO-0.188/+0.812, box 0.318-0.918, BSS 0.368-0.568 x
17.12-18.37, zp_ref 19.3-20.6); 47 Tuc (TO 0.52, SGB 17.02) the same except zp_ref 17.9-19.0 (SGB+0.88/+1.98, its own
errchain choice). `ridge_warp` is in turnoff-relative colours (`ridge_warp_from_turnoff` true), so one warp for all is
consistent by construction.
SGB centres: Ying's (his fit-star window midpoints) for M15, 47 Tuc and five ying8 clusters; NGC 6362 has no Ying file and
uses the prep rule 18.24 (`make_setups.py:65`), which for the other five clusters lies 0.03-0.07 mag fainter than his
(M30 18.06 vs 18.00, M55 17.32 vs 17.29, NGC4147 19.84 vs 19.77, NGC5053 19.49 vs 19.45, NGC5466 19.35 vs 19.28). For
NGC 6362 the window is therefore ~0.05 mag fainter than Ying's convention would give: a slightly different star sample
(severity info/low; a 0.05 mag window shift moves a few % of stars at the faint and bright edges, no systematic age effect
expected).
BC tables (`inputs/bc/make_bc.py`, MIST ACS/WFC, Av = 0, Rv = 3.1, scaled-solar): M15/M30/NGC5053 fehm225, M55/NGC5466
fehm200, NGC4147 fehm175, NGC6362 fehm100, 47 Tuc fehm075; nearest nodes to the MC centres -2.27/-2.31/-2.25, -1.90/-2.00,
-1.82, -1.08, -0.77. `inputs/bc/bc_mist_acs_wfc_fehm225.npz` is byte-for-byte equal in content to the M15 table (checked).
Sensitivity (`A4_work/bc_check.txt`, MIST raw tables): per 0.25 dex the colour BC changes 0.0014-0.0025 mag at the
turnoff/SGB and the F606W BC 0.008-0.012 mag nearly uniformly from MS to SGB (the uniform part is absorbed by mu); the
differential TO-SGB change is <= 0.002 mag per 0.25 dex. Using one node for runs whose [Fe/H] scatters +-0.1-0.2 dex around
it is therefore a < 0.002 mag differential effect: negligible for the age.

### F6 [low] zp_mag_frac 0.57 (M15) copied into every ying8 setup; per-cluster value poorly constrained but immaterial
Origin: `m15_errchain/diag/diag3.py` (output `diag3_10787759.out`): slope of the SGB F606W offset against the local MS
colour offset, 5.32-5.36 (noise-corrected), between the predictions for an F814W-only zero point (4.52, k = 0) and an
F606W-only one (6.01, k = 1) -> k ~ 0.57; reddening (k = 2.8, slope 9.46) excluded (`m15_errchain/README.md:15,36,41`).
47 Tuc's 0.08 came from `tuc_errchain/diag/diag_generic.py` (slope 2.54 vs 2.44 for k = 0, `tuc_errchain/README.md:16-18`).
`make_setups.py` starts from the M15 setup and never changes zp_mag_frac (it is not in the `s.update` list, lines 72-89).
Re-measurement per cluster (`A4_work/zpk.py`, the diag3 method, outputs `zpk_controls.txt`, `zpk_ying8.txt`), k for K = 100 / 150 / 300
neighbours: M15 0.36 / 0.36 / 0.57 (reproduces 0.57 only at K 300); 47 Tuc 0.48 / 0.45 / 0.35 (not 0.08: this method
differs from diag_generic's per-star slope); M30 0.73 / 0.82 / 1.33 (1-sigma +-0.4-0.45); M55 0.62 / 0.27 / 0.02 (+-0.5-0.6);
NGC5053 1.4 / 1.5 / 1.9 (+-1.5-2: unconstrained, 87 SGB stars); NGC5466 2.1 / 1.25 / 0.9 (+-1.1-1.5); NGC6362 -0.37 / -0.61 /
0.06 (+-0.6). So k is unconstrained for the sparse clusters and consistent with 0.57 within ~1 sigma everywhere except
perhaps NGC 6362 (k <= 0.2). The map is small: colour correction rms 0.0048-0.0065 mag, median -0.0011..+0.0012, so the
F606W shift with k = 0.57 has rms 0.003-0.004 mag and a mean of <= 0.0007 mag.
Impact test (`A4_work/zp_impact.py`, `zp_impact.log`, CSVs `zp_impact_<CL>.csv`): context rebuilt with zp_mag_frac 0 / 0.57 / 1.2,
KS at the best refined cell and the best cells 2 Gyr younger/older, 4 CRN seeds (seed 0 reproduces production exactly:
M55 0.01406/0.01755, NGC6362 0.01310/0.01965/0.01330, M30 0.01575/0.02540, NGC4147 0.01265/0.03498/0.01958). Mean KS changes with
k by <= 0.001 (e.g. NGC4147 best cell 0.01806 / 0.01819 / 0.01798; M55 best 0.01501 / 0.01523 / 0.01519; NGC6362 best
0.02006 / 0.01958 / 0.02034), well inside the seed scatter (sd 0.001-0.005), and the ranking young/best/old cell does not
change with k in any cluster. Effect on ages: none measurable (< seed noise). Fix (optional, for consistency): set
zp_mag_frac per cluster or 0.57 everywhere including 47 Tuc and state that it is not constrained; not worth a rerun.
Side result: seed 0 at the best cell is often well below the 4-seed mean (NGC4147 0.01265 vs 0.0182 +- 0.0038; NGC6362
0.0131 vs 0.0196), i.e. the selected best cell is a favourable CRN draw (the known "grid minima biased low").

## 2. Outputs: silent problems

Script `A4_work/check_outputs.py` (all 13 refined fits) -> `A4_work/check_outputs_all.txt`; `missing_ages.py` ->
`missing_ages_summary.txt`, `missing_<fit>.json`; dropped-run physics `dropped_runs_mc.txt`.

### F7 [info] Refined tables are on the 0.001 E grid everywhere; mu on 0.01; bootstrap cell = best cell
Every refined table has exactly the setup's E values (M15 three fits 121 values 0.000-0.120; 47 Tuc two fits 51 values
0.000-0.050; M30 101 (0-0.100); M55 71 (0.080-0.150); NGC4147/4147_yingiso/5053/5466 31 (0-0.030); NGC6362 51 (0.050-0.100)),
max deviation from the 0.001 grid 0 (float 2e-15 for mu), and 82-92 % of the `source = refine` rows lie off the coarse
grid, so the memory note `scmd-refine-override-copy` problem (refined rows stuck on the coarse E) is absent. In every fit
the bootstrap cell (`bootstrap_summary.json`) is the minimum-KS cell of the refined table within the age limits; null
n = 10,000, 0 missing realisations, no NaN KS. Best cells on grid edges: M15 W (age top 16.0), M30 (mu min 14.60), M55
(age top 17.0, mu min 13.80, E min 0.080), NGC4147_yingiso (mu max 16.50) - consistent with tests/edge_check.txt (A3's area).

### F8 [low] 1-2 % of W runs dropped because the sCMD ridge trace crashes; dropped runs are biased to low mixing length
Dropped runs (`fits/<CL>/runs_dropped.txt`, `run_all2.log:14,92,159,227,294,361`): NGC4147 17, NGC5053 8, NGC5466 3,
NGC6362 1, M55 9, M30 14 (of 1000), M15 W 16 (of 1000), DSEP4/Ying-iso/47 Tuc 0. `drop_unrefined` (`run_all2.sh:60-78`) drops a
whole run (all ~91 ages) when any 13-age unit has no grid or refine output. Cause, from the worker logs (e.g.
`fits/NGC4147/logs/11326855_174.out:3-23`, unit 10098_14.5-15.7): `ridge.py:229` `np.interp` "fp and xp are not of the same
length" while tracing the ridge of a synthetic CMD (`ast.py:556`), i.e. a degenerate sCMD at one age kills the unit;
tally over the logs: 14 (NGC4147), 3 + 2 "'x' must be finite" (NGC5053), 3 (NGC5466), 7 (M55), 6 (M30) such errors; the
rest are refine-stage failures. The dropped runs are not random in physics (`dropped_runs_mc.txt`): over the 52 ying8 drops
mean z of CMIXLA -0.45 (expected sd 0.14, 3.2 sigma), Y -0.24, KTTAU 5 in 30 of 52 (50 % expected). Effect on ages: 1-2 %
of runs removed, mildly biased to low mixing length (which sits at the old end of the age-mixing length diagonal);
expected shift << 0.05 Gyr, no correction needed for the current results. Fix: in `process_age`, catch the ridge-trace
failure per age (record the age as missing) instead of failing the 13-age unit; or rerun only the failed units.
(Leaks of dropped runs into merged tables/posteriors are in CONTEXT's "already confirmed" list; counts here: tables contain
3 (NGC4147), 4 (NGC5053), 2 (M55), 8 (M30), 4 (M15 W) dropped runs; posteriors 0-6 of them.)

### F9 [low] W isochrones have holes: 0.04-0.28 % of (run, age) pairs silently have no rows, almost all at >= 14 Gyr
Expected (run, age) pairs (runs.txt x ages below the run's limit) with no row in the refined table: M30 145 of 89,726
(0.16 %), M55 249 (0.28 %), NGC4147 161 (0.18 %), NGC5053 146 (0.16 %), NGC5466 179 (0.20 %), NGC6362 39 (0.04 %), M15 W 74
of 60,024 (0.12 %), 47 Tuc W 6 of 41,907 (0.01 %); DSEP4 (M15, 47 Tuc) and Ying-iso (M15, NGC4147) 0. They are missing from
the base grid table too, and 94-100 % are at 14-17 Gyr (e.g. NGC4147: 13-14 Gyr 7, 14-15 34, 15-16 52, 16-17 68).
Cause (checked for NGC4147 run 10002, `A4_work/age_block.py`): the W isochrone age block exists but has a hole - at 16.1 and
16.7 Gyr 804 / 684 points with F606W spanning 14.3-25.8 but no point at all in the fit window +- pad (16.77-22.77 for mu
16.35), against 2108 points (976 in the window) at 16.0 Gyr: the turnoff-SGB-lower-RGB EEPs are absent, so `process_age`
returns no cells and the age is skipped without an error. `age_limits_W.py` sets every limit to 17.1 (`fits/<CL>/
age_limits.json`: 1000 x 17.1 for NGC4147) because it only finds the top of the age range, not holes. This is the W
analogue of the "silent missing ages" of memory `home-conda-env-silent-age-gaps` but with a different cause (emulator /
isochrone construction, not Kerberos). Effect: a missing pair carries zero weight; at most 0.8 % of the 14-17 Gyr pairs
(M55: 240 of ~30,700) -> age bias < 0.01 Gyr. Fix: have age_limits_W.py (or check_iso.py) flag per-age holes; regenerate
those ages or exclude the (run, age) explicitly. Also worth checking whether neighbouring ages of a holed block are
partially defective (rows exist but SGB thinned) - not tested here.

### F10 [info] Every posterior used the right Monte Carlo var files; one script points at a now-empty directory
`A4_work/var_check.txt`: for each strict posterior (M15 DSEP4/W/Ying-iso, 47 Tuc DSEP4/W `_D17`, all seven ying8 fits)
the MC columns of `posterior_weights.csv` (FeH, Y, alphafe, CMIXLA, KTTAU, FGRY, cocoef, alexcoef, opalcoef2) equal the
CONTEXT var files for every weighted run (max |diff| 0, no NaN): M15 DSEP4 and Ying-iso `M15/dsep4/var/varfeh-227.{run}`
(43 / 175 runs), M15 W `emul_W14/gc_v7/m15_1000/var` (571), 47 Tuc `scmd_tb/tuc_d4v2_build/var/varfeh-077` (17 / 36),
ying8 `emul_W14/gc_v7/<key>_1000/var/varfeh<tag>` (159-716 runs; NGC4147_yingiso uses the W ngc4147 files, 323 runs).
Ying's own M15 var files (`M15/M15_var.tar`, 10,000 files 10000-19999) agree with `M15/dsep4/var` for runs 10000-10499
in every column except ALPHAC (Ying's non-zero, ours 0.000000) and the added `deboercoef 1.0` (checked 10000, 10001, 10002,
10043, 10485), so the Ying-iso fit's MC labels are his. Hazard: `scmd_tb/tucf_statistics.py:33` (both 47 Tuc fits) reads
`/dartfs-hpc/scratch/f007058/47Tuc_var/varfeh-077.{run}`, a directory that is now empty (0 files, mtime 2026-12-01,
probably the scratch purge); the existing 47 Tuc posteriors were made while it held the same values as tuc_d4v2_build/var,
but re-running the script now would silently give posteriors without [Fe/H], Y, [alpha/Fe], mixing length.
Fix: point tucf_statistics.py at `scmd_tb/tuc_d4v2_build/var`. No effect on the reported ages.

### F11 [low] [alpha/Fe] posteriors silently drop runs with [alpha/Fe] 0.6 and 0.8 (histogram edges stop at 0.5)
All statistics scripts use the 47 Tuc [alpha/Fe] bins (`posterior.py` `_bins_47tuc`, edges -0.1, 0.1, 0.3, 0.5) and
np.histogram drops values outside the edges. The W / Ying MC sets contain [alpha/Fe] = 0.6 (and 0.8 for NGC 4147). Share of
the strict posterior weight dropped from the afe histogram (`A4_work/hist_coverage.py` -> `hist_coverage.txt`): NGC4147
16.1 % (summary mean 0.355 vs true weighted mean 0.394), NGC4147_yingiso 17.5 % (0.373 vs 0.413), NGC5053 15.5 % (0.312 vs
0.356), M15 Ying-iso 6.5 % (0.326 vs 0.343), M15 W 2.5 %, M30 2.2 %, NGC5466 1.4 %, M55 0.1 %; CMIXLA > 2.495 dropped
0.06-0.4 % (cmix edges 0.995-2.495). Age, mu, E, [Fe/H], Y histograms lose nothing: summary means equal the direct weighted
means to 1e-4 (age exactly). Effect on ages: none; the reported [alpha/Fe] (and its 16-84 %) is biased low for NGC 4147 /
5053. Fix: afe edges -0.1..0.9 (centres 0, 0.2, 0.4, 0.6, 0.8) and cmix edges to 2.6.

### F12 [info/low] Age limits: honoured in all headline posteriors; two statistics scripts do not filter them
`ying8_statistics.py:29` drops rows at/above each run's limit; `m15f_statistics.py`, `m15_final_W14v7_1000/m15f_statistics_1000.py`,
`m15_final_yingiso/m15yi_statistics.py` and `tucf_statistics.py` do not. Rows at/above the limit in the refined tables: M15
DSEP4 36 rows of 3 runs (limits 15.0 for 10079, 10110, 10246 = the 15.0 grid top, harmless), 47 Tuc DSEP4 2796 rows of 6 runs
(limits 10188 8.0, 10534 8.2, 10716 9.5, 10193 10.7, 10246 11.0, 10890 13.9). Only the 47 Tuc DSEP4 whole-grid `scaled` posterior
picks any up: 3 rows of run 10534 (9.9, 10.3, 10.7 Gyr, above its 8.2 limit), weight 0.00024, age mean 11.2070 -> 11.2072 without
them. All `strict`, `_D17`, `_yingbox` posteriors have 0 such rows. Ying8/W fits: every limit is 17.1 (no truncation), and
the M15 W / 47 Tuc W limits likewise; all runs have all their ages except the holes of F9. Effect: none. Fix: add the
age-limit filter to the four scripts for safety. Age-grid ceilings (from tests/edge_check.txt): weight at the top age M15
W 26.4 % (16.0, binding - known), M30 4.4 %, M55 2.3 %, NGC4147 1.5 %, NGC5053 0.3 %, others 0 (17.0 or 15.0/14.0 ceilings).

### F13 [info] Raw photometry and ASTs: 47 Tuc and the six ying8 clusters complete; M15 truncated (known)
Line counts vs the ACS Treasury files in `ying8_W14v7/inputs/acs/*/final/REAL/*R.RDVIQ.cal.adj.zpt` (non-# lines):
`Files_from_Martin/47Tuc_data/47Tuc.dat` 158,157 = ACS 158,157 (complete; x 396-5617, y 517-5535); ying8 `inputs/<CL>/<CL>.dat`
equal to ACS for M30 73,713, M55 47,164, NGC4147 21,882, NGC5053 26,881, NGC5466 33,248, NGC6362 34,794; ASTs 99,999 stars
(100,000 lines) for all except NGC6362 71,000 (known: the ACS ARTS file itself has 71,003 lines, so it is the source, not
our extraction). `Files_from_Martin/M15_data/M15.dat` 231,848 lines vs ACS 270,681 (known truncation, 14 %; y max 4988 vs
47 Tuc 5535). M15 AST (`m15_grid_d4/inputs/M15artstars.csv`) 99,999 stars, complete. The M15 fit-star selection, radial
distribution (`radial_source = raw`) and zp map all use the truncated file in all three M15 fits.

### F14 [low] M15 DSEP4 / Ying-iso: coarse E grid starts at 0.05 but the refined setup and whole-grid posterior span 0-0.12
Base `ebv_grid` [0.05, 0.1225, 0.005] (m15_final_mc, m15_final_yingiso) vs refined [0.0, 0.1205, 0.001]. Stage 2 / 3 never
saw E < 0.05; E < 0.05 is reached only by the KS descent of `ks_refine/refine.py` (8-neighbour steps of 0.001 from the kept
cells), so that strip is explored only near the coarse cells' (run, age) paths. The headline M15 DSEP4 number uses the Ying box
(E >= 0.08), unaffected. The M15 Ying-iso headline (12.57 +- 0.78, whole grid) has strict weight on E 0.008-0.112, partly in
the under-explored strip, so its E < 0.05 part is incompletely sampled (direction of any age bias unknown). The M15 W coarse
grid starts at 0.0 (fine). Test: rerun the Ying-iso grid with a coarse E grid from 0.0 (or quote it in the Ying box).
Also: Ying's M15 box is E 0.08-0.15 (`Catherine/<CL>/simulateCMD/global_var.py:56-61`, red_max 0.15) while every M15 grid stops
at 0.12; not binding (0 % weight at E 0.12, tests/edge_check.txt; A3 F7).

### F15 [info] Binary fractions, PDMF slopes and boxes vs Ying's own `global_var.py`
`Catherine/NGC5466/simulateCMD/global_var.py:1-86` (same tables in the M30/M55/NGC4147/NGC5053/47Tuc copies): binary / pdmf
M55 0.04/-0.83, M15 0.013/-0.99, M30 0.012/-0.80, NGC4147 0.029/+0.03, NGC5053 0.073/-1.26, NGC5466 0.066/-1.14,
47 Tuc 0.009/-0.84 (`47Tuc/simulateCMD/global_var.py:35-38`); boxes (dm, red) M55 13.8-14.1/0.08-0.15, M15 15.3-15.6/0.08-0.15,
M30 14.6-14.9/0.0-0.10, NGC4147 16.2-16.5/0-0.03, NGC5053 16.1-16.4/0-0.03, NGC5466 15.95-16.25/0-0.03. The ying8 setups
(make_setups.py:35-42) match these exactly (NGC6362 has no Catherine dir; 14.40-14.80 / 0.05-0.10 / 0.046 / -0.58 per make_setups.py:40, said to be his
Table 4/5). Deliberate departures: M15 binary 0.017 (vs his 0.013) and 47 Tuc slope -0.45 (vs his -0.84), from
`literature/scmd_cluster_inputs.csv` (Milone f(q>0.5) / Ebrahimi global); whether these are right is A1/A2's subject.
Inconsistency inside Ying's file: `define_range` gives NGC4147 feh=225 and NGC5053 feh=182 (swapped relative to `sCMD_vars`,
182 and 225); `define_range`'s feh is used only by `47Tuc/simulateCMD/vorbin_chi2.py` (chi-square, not 2D KS) and
`M15/simulateCMD/iso_fit.py`, so it does not touch the KS ages; our var tags (ngc4147 -182, ngc5053 -225) follow sCMD_vars.

### F16 [info] SGB window centres equal Ying's fit-star windows to 0.01 mag
Midpoint of Ying's fit-star F606W range vs setup `sgb_v`: M15 18.640 / 18.64 (31,444 stars, `Files_from_Martin/M15_data/
M15_fitstars_2dKS.dat`), 47 Tuc 17.020 / 17.02, M30 17.996 / 18.00, M55 17.288 / 17.29, NGC4147 19.773 / 19.77, NGC5053 19.447
/ 19.45, NGC5466 19.282 / 19.28 (ying8 files `inputs/<CL>/ying_<CL>_fitstars_2dKS_ZPCR.dat`). NGC 6362: prep rule (F5).

### F17 [info] Statistical and error-model settings are identical in every fit (no per-cluster tuning)
ks_percentile 95, keep 12, crn true with one seed 20261025 (all clusters share the random numbers - by design), ast_errors
"nearest" k 30 with the crowding metric, ast_split false, radial "corrected" from raw stars, extra_sigma 0 (no PSF-mismatch
term anywhere, although the observed MS is 0.003-0.009 mag wider than the sCMDs in every cluster - CONTEXT), zp map on
(k 50). `chunk` (9 for M15/47 Tuc, 13 for ying8) only groups ages into work units. Effect: none beyond what the
model choices themselves imply; the missing MS width is common to all fits (A5/A6's subject).

## 3. NGC 6791 Gaia pipeline (OG / New "noco" / W14 / W14feh)

### F18 [info] The legs are configured identically; binaries are 0 in all of them (the "2 %" code is never called)
`diff` of the generator, KS and KDE scripts: `scmd_noco_pipeline/scmd_grid_red_dist_chaboyer_g_err_3err_test_noco.py`,
`scmd_W14_pipeline/..._emul.py`, `scmd_W14feh_pipeline/..._emul.py` and the OG home script
`~/scmd_grid_red_dist_chaboyer_g_err_3err_test.py` differ only in paths (isochrone/output dirs, the W14feh scratch copies of
home inputs) and in W14feh's explicit BC file (same content as the others' choice, F19). In all of them
`binary_fraction = 0.0` under the comment "Apply binary stars with 2% fraction." (noco lines 330-331) sits in
`simulate_stars`, which is never called (only its `def` at line 296 matches `simulate_stars(`); the grid uses
`quota_sample_stars(..., imf_slope=-1.02)` (lines 837, 1101), which has no binary step. So every NGC 6791 leg (and the
referee script `~/..._for_referee.py:376`) fits with zero binaries and a PDMF slope -1.02 (A1/A2 assess whether that is
right). KS: 95th percentile of |ECDF diff| (`2d_ks_comparison_grid_chaboyer_kde_noco.py:158`) in colour 0.9-1.7, G 16.25-18.0
(`run_comparison` call, lines 452-457, overriding the 1.0-1.5 / 15-19 defaults), same in all legs. Cut: `KS_3SIGMA = 0.0468`
in all three prefilters (`prefilter_*.py:29`), = mean 0.02676 + 3 x 0.00667 of `analysis_noco/Bootstrap/bootstrap_2d_ks_results.csv`
(10,000 realisations, n_observed 1180 = the DSEP mock), which is the same file (md5 0d7ee28abf4f752096e5ce7e354fabca) as
`~/Bootstrap/` and `scmd_W14feh_pipeline/inputs/`; the weights (`analyze_scmd_only.py:150-170`) and `scmd_6way_compare.py:35`
use that one null for every leg. Age bins 3.95-12.15 cover the 4-12 Gyr grids. Consistent across OG/New/W14/W14feh.
(The observed file of every leg is the 8.3 Gyr mock - CONTEXT "already confirmed".)

### F19 [medium] Every NGC 6791 leg uses the MIST [Fe/H] = -3.0 bolometric corrections for a super-metal-rich cluster
`_get_bc_interpolators()` (noco script lines 57-77) loads `os.listdir(~/.fidanka/bol/MIST/UBVRIplus)[3]`; the listing order
there is fehm250, fehp075, fehm125, **fehm300**, ... (checked today), so G, BP, RP corrections come from fehm300.UBVRIplus.
NGC 6791 has [Fe/H] ~ +0.3. The user already documented this in `scmd_W14feh_pipeline/README.md:28-34` ("pre-existing quirk
shared by all legs ... does matter for the absolute NGC 6791 ages"); `pipeline.py:61` (the frozen package) keeps
`bc_mist_gaia_edr3_fehm300.npz` as the NGC 6791 default. Consequences: (a) leg-to-leg differences are unaffected;
(b) the absolute ages of any NGC 6791 fit to real Gaia data with this code are biased by the metal-poor BCs (size not
measured here; BP-RP BC differences between [Fe/H] -3 and +0.25 for cool dwarfs/giants are typically several hundredths
of a mag); (c) for the mock-recovery runs, the recovered 8.49 vs input 8.3 Gyr is a clean test only if the mock
(`~/NGC6791_referee_isochrones_sCMDs/chaboyer_DM13.280_EBV0.200_age8.3Gyr_001.csv`) was made with the same fehm300 BCs; no
generator script is in that folder, so this is unverified. Test: find the mock's generator/BC; refit a few runs with the
fehp025 table.

## 4. Summary

No configuration error that moves a reported GC age by more than ~0.05 Gyr was found. The 23 setups differ only where they
should (cluster inputs, CMD positions derived by one documented rule, BC node, boxes, ages); the refined tables are on the
0.001 E grid; every bootstrap is at the best cell; every posterior's MC labels match its var files; the ying8 inputs are
complete copies of the ACS Treasury files. Problems found, by importance:
- F19 (medium): all NGC 6791 legs use [Fe/H] = -3.0 MIST BCs (documented quirk); matters for absolute ages and for the
  mock test unless the mock used the same BCs (unverified).
- F14 (low): M15 Ying-iso whole-grid posterior has weight at E < 0.05, a strip the coarse grid never sampled.
- F8 (low): 52 ying8 + 16 M15-W runs dropped whole because a sCMD ridge trace crashes at one age; dropped runs lean to
  low mixing length (3.2 sigma).
- F9 (low): W isochrone age blocks with holes -> 0.04-0.28 % of (run, age) pairs silently missing, almost all 14-17 Gyr;
  age_limits_W.py does not detect them.
- F11 (low): [alpha/Fe] posteriors drop the 0.6/0.8 runs (up to 17.5 % of the weight; reported [alpha/Fe] biased low).
- F6 (low): zp_mag_frac 0.57 copied from M15 is not re-measured per cluster, but changing it 0 -> 1.2 moves KS < seed noise.
- F10/F12 (low, hygiene): tucf_statistics.py points at an emptied var directory; four statistics scripts lack the age-limit
  filter (only 3 rows / 0.00024 weight affected).
Verified OK (info): F1-F5, F7, F13, F15-F18.

END OF REPORT
