# Audit context: sCMD 2D-KS ages for 9 clusters (read this first)

The user (George Dufresne, Dartmouth, Chaboyer group) fits globular/open-cluster ages with synthetic CMDs (sCMDs) and a
2D Kolmogorov-Smirnov statistic, for Monte Carlo (MC) sets of stellar-physics inputs. Some clusters reproduce Martin
Ying's published ages (Ying, Chaboyer et al. 2025, ApJ 987, 52, arXiv:2505.02969; **Martin Ying is "he"**), others do
not. The user wants a full audit: are the inputs (binary fractions, mass-function slopes, distances, reddening, data,
ASTs, settings), the isochrone sets and the statistics right, and are there glaring mistakes? **Only the 2D KS matters**
(do not use calibration stars or chi-square). Do not just quote Ying's Table 5: the user believes it is wrong; check the
original papers.

## Rules for every auditor
- Read-only on everything except your own output file(s) under `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/`.
  Never edit setups, results, code or READMEs elsewhere. No git commits.
- **No Slurm jobs** (the CPUs are fully used by a running M30 grid). Small analyses on the login node only, each under
  ~5 minutes. Large CSVs (100-250 MB): read only the columns you need (`usecols`). W isochrone files are 145 MB each:
  never read hundreds of them whole; reuse the block reader `w_block` in `scmd_tb/ying8_W14v7/tests/medoid_4147.py`.
- Python: `/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python` (use `-I` for scripts that read downloaded data).
- Cite file paths with line numbers and exact numbers; for literature, the paper, table and the exact entry.
- Distinguish what you verified from what you infer. Flag severity honestly; "this is fine" is a valid finding.

## Pipeline (our code)
- Frozen code used by all GC fits: `/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code/isochronetoolbox/scmd/`
  (`pipeline.py` Setup + grid, `ast.py` sCMD generation with artificial stars, `ridge.py` ridge cut, `stats.py` 2D KS,
  `bootstrap.py` null, `posterior.py` weights, `model.py` isochrones/BCs). KS refinement: `scmd_tb/ks_refine/refine.py`.
- Key settings: `reddening="evi"` (E is a shift of F606W-F814W; the distance modulus is added to F606W with no extinction
  term, so mu is an apparent F606W modulus), sCMD star count = observed fit-star count (two-sample KS), KS = 95th
  percentile of |ECDF diff| at the observed points, common random numbers (one seed for every cell), stage-2 KDE keeps 12
  cells per age, then KS refinement in E steps of 0.001, bootstrap null of 10,000 (fresh references + resampled AST
  lists) at the best cell, posterior "strict" = cells with KS <= null mean + 3 sigma weighted by the null's KDE density.
- NGC 6791 uses an older Gaia pipeline (`/dartfs-hpc/scratch/f007058/scmd_noco_pipeline/`, `scmd_W14_pipeline/`,
  `scmd_W14feh_pipeline/`): binary_fraction set to 0.0 in code (a comment says 2 %), imf_slope -1.02, 1180 fit stars,
  KS cut 0.0468 from its original bootstrap (`analysis_noco/Bootstrap/bootstrap_2d_ks_results.csv`).

## Fits (all paths under /dartfs-hpc/scratch/f007058/)
Each GC fit dir has `setup.json`, `combined_2d_ks_results.csv` (refined), `bootstrap_2d_ks_results.csv`,
`posterior_<variant>/posterior_summary.csv` and `posterior_weights.csv` (weights + MC inputs), `runs.txt`, `statistics.txt`
(ying8 fits), `analysis/best3_and_null.png`.

| cluster | fit (isochrones) | dir | age limits | MC var files | prior box used |
|---|---|---|---|---|---|
| M15 | DSEP4, MC on, 500 runs | scmd_tb/m15_final_mc_refined | scmd_tb/m15_final_mc/m15_age_limits_d4mc.json | M15/dsep4/var/varfeh-227.{run} | posterior_*_yingbox: mu 15.3-15.6, E >= 0.08 (grid stops at E 0.12) |
| M15 | W v1.4 emulator, 984 runs | scmd_tb/m15_final_W14v7_1000_refined | scmd_tb/m15_final_W14v7_1000/m15_age_limits.json | emul_W14/gc_v7/m15_1000/var/varfeh-227.{run} | same (_yingbox); grid wider |
| M15 | Ying's own isochrones in our pipeline | scmd_tb/m15_final_yingiso_refined | M15/iso_ying2025/age_limits_ying.json | Ying's (M15/M15_var.tar) | mu 15.3-15.6, E 0-0.12 |
| M15 | Ying's own code (replica) | scmd_tb/m15_martin_replica (README) | | | |
| 47 Tuc | DSEP4, MC on, 996 runs | scmd_tb/tuc_final_mc_refined | scmd_tb/tuc_final_mc/tuc_age_limits_d4mc.json | scmd_tb/tuc_d4v2_build/var/varfeh-077.{run} | posterior_*_D17: mu 13.15-13.45, E 0-0.05 |
| 47 Tuc | W v1.4, 687 runs | scmd_tb/tuc_final_W14v7_refined | scmd_tb/tuc_final_W14v7/tuc_age_limits_W14v7.json | same | _D17 |
| NGC 4147, 5053, 5466, 6362, M55 | W v1.4, ~990 runs each | scmd_tb/ying8_W14v7/fits/<CL>_refined | scmd_tb/ying8_W14v7/fits/<CL>/age_limits.json | emul_W14/gc_v7/<key>_1000/var/varfeh<tag>.{run} (key/tag: ngc4147 -182, ngc5053 -225, ngc5466 -200, ngc6362 -108, m55 -190, m30 -231) | whole grid = Ying's Table 4 box |
| NGC 4147 | Ying's isochrones in our pipeline | scmd_tb/ying8_W14v7/fits/NGC4147_yingiso_refined | iso_ying/NGC4147/age_limits_ying.json | same runs | same |
| M30 | W v1.4 | scmd_tb/ying8_W14v7/fits/M30 (grid running now; no results yet) | | | |
| NGC 6791 | OG isochrones / DSEP3 dsepX_fixed physics on ("noco"/"New") / W v1.4 (W14, W14feh) | /dartfs-hpc/scratch/f007058/analysis_noco, analysis_W14, analysis_W14feh; OG per-run results /dartfs-hpc/rc/lab/C/ChaboyerB/2d_ks/; comparison scmd_6way_comparison.txt; MC inputs analysis_noco/initial_vars.csv | | | DM 13.23-13.51, E(B-V) 0.10-0.21 |

Inputs of the ying8 clusters: `scmd_tb/ying8_W14v7/inputs/<CL>/` (raw ACS photometry `<CL>.dat`, `<CL>artstars.csv`,
`fiducial_lines.csv`, `prep.json` derived values, Ying's fit stars `ying_*.dat`); derivations in `inputs/prep_cluster.py`
and `make_setups.py`; full story in `scmd_tb/ying8_W14v7/README.md` and `tests/`.
M15/47 Tuc inputs: `Files_from_Martin/M15_data`, `Files_from_Martin/47Tuc_data`, `scmd_tb/m15_grid_d4/inputs`.
Isochrones: W `emul_W14/gc_v7/iso_<key>w1000/{run}/isos/isochrones_example.txt` (generator `emul_W14/gc_v7/gen_gc_iso.py`,
z-factor 1.121, conductive opacity 0, KTTAU 0/5 only); DSEP4 M15 `M15/iso_dsep4mc` or as named in the setup's `iso`;
Ying's `scmd_tb/ying8_W14v7/zenodo/<CL>/<CL>_MC_iso.h5` (NGC 6362's is defective) and `M15/zenodo_ying2025/`.
Literature tables on disk (verify them, do not trust them): `scmd_tb/literature/` (milone2012_binary_fractions.csv,
gc_mass_functions.csv, scmd_cluster_inputs.csv, raw text, parse_tables.py, impact/ tests of IMF/binary impact).
Ying's own files: `/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/<CL>/simulateCMD/` (global_var.py: his binary fraction,
PDMF, boxes; MakeTestCMD.f90; vorbin_chi2.py his KS), his per-unit KS results `Catherine/<CL>/utile*/*.csv`, his DSEP
trees `Catherine/dsep3/dsepX` (2025 build, W's training code) and `dsepX_stable` (2023 source).
Memory notes with earlier findings: `/dartfs-hpc/rc/home/8/f007058/.claude/projects/-dartfs-hpc/memory/*.md`.

## Current results (Gyr; strict posterior mean +- sd; Ying = his Table 7, 2D KS)

| cluster | our fit | strict | runs with weight | Ying |
|---|---|---|---|---|
| M15 | DSEP4 (Ying box) | 14.21 +- 0.18 (whole grid 13.75 +- 0.43) | 12 | 13.39 +- 0.39 |
| M15 | W (Ying box) | 15.83 +- 0.14 (whole grid 15.55 +- 0.43) | 5 | |
| M15 | Ying's isochrones in our pipeline | 12.57 +- 0.78 | 175 | (his own code: 13.2) |
| 47 Tuc | DSEP4 (D17) | 11.72 +- 0.66 | 17 | 11.76 +- 0.76 |
| 47 Tuc | W (D17) | 11.87 +- 0.61 | 36 | |
| NGC 4147 | W | 13.89 +- 1.59 | 554 | 12.48 +- 0.54 |
| NGC 4147 | Ying's isochrones in our pipeline | 12.55 +- 0.79 | 323 | |
| NGC 5053 | W | 13.27 +- 1.68 | 549 | 13.14 +- 0.54 (his own result file gives ~12.0) |
| NGC 5466 | W | 11.36 +- 0.83 | 222 | 11.82 +- 0.73 |
| NGC 6362 | W | 12.47 +- 1.31 | 716 | 11.61 +- 0.98 |
| M55 | W | 15.47 +- 1.20 | 452 | 12.22 +- 0.56 |
| M30 | W | running | | 12.57 +- 0.54 |
| NGC 6791 | OG / DSEP3 physics on / W14feh | 8.50 +- 0.62 / 8.53 +- 0.65 / 8.39 +- 0.67 | | (not in Ying 2025) |

## Known issues already found (re-check them, but also look for new ones)
- W v1.4 is trained on Catherine's 2025 dsepX code, in which the high-T OPAL scaling (opalcoef2) and core overshoot
  (ALPHAC) do nothing; W drops 6 inputs; the M15 W fit was unusable (opacity scaling missing; runs into the grid edge).
- Ying's isochrones (2024 build): main-sequence colour jumps 0.035 mag at cocoef = 1.0 (half his sets never fit);
  alexcoef overwritten to 1.5 in the 2023 source (`dsepX_stable/src/alex.f:117-118`); /montec/ common-block mismatch;
  his Z is 1.121x ours for a given [Fe/H] (Martin's gs98getz); NGC 6362 Zenodo isochrones all identical; his published
  NGC 5053 age does not follow from his saved results.
- `Files_from_Martin/M15_data/M15.dat` (obs_raw of all M15 fits, and Ying's M15 fit stars) is a truncated copy of the
  ACS catalogue: 14 % of stars (top of the field) missing. NGC 6362's AST run stops at 71,000 of 99,999 stars.
- `zp_mag_frac` 0.57 (measured for M15) was copied into all ying8 setups; 47 Tuc uses 0.08.
- NGC 4147 (`README.md` sections "NGC 4147 ..."): for identical physics and age, W's turnoff is 0.067 mag brighter and
  0.013 bluer and its subgiant 0.012 fainter than Ying's; W ages like his; W's best fits leave 3-4 sigma residuals on
  the subgiant branch/lower RGB; posterior very sensitive to the cut; passing cells lie on an age-distance-mixing
  length-[Fe/H] diagonal; young end piles on the mu box edge 16.50; grid KS noise per cell sd ~0.0035, grid minima biased
  low ~0.007; seed-averaged W landscape flat from 11.5 to 16.5 Gyr while Ying's isochrones show a clear minimum.
- Observed main sequences are 0.003-0.009 mag wider in colour than the sCMDs for all clusters (M15 0.008); Ying's paper
  attributes this to artificial-star tests underestimating PSF errors in less crowded clusters.
- Ying 2025 Table 5 (binary fraction / PDMF slope) as used: M15 0.013/-1.00, M30 0.012/-0.80, M55 0.04/-0.83,
  NGC 4147 0.029/+0.03, NGC 5053 0.073/-1.26, NGC 5466 0.066/-1.14, 47 Tuc 0.009/-0.84, NGC 6362 0.046/-0.58
  (binary from Milone et al. 2012; PDMF from Ebrahimi et al. 2020 for NGC 104, 5053, 5466, 6362, 6809, 7099,
  Sollima & Baumgardt 2017 for NGC 4147, Paust et al. 2010 for NGC 7078). Our setups use M15 0.017/-1.0, 47 Tuc
  0.009/-0.45, the ying8 clusters his Table 5 values.

## Update 2026-12-10 (read this)
- The first audit run (2026-12-09 18:05) was cut off after ~23 minutes by the account usage limit; no auditor reported.
  Its partial work is in this folder (A1_scripts, A1_impact_*.csv, A2_scripts/slope_lf.csv, A3_distance_reddening_data/fit_box_audit.txt,
  A4_work, A5_work (stats_table.csv, stats_profiles.png, profiles.csv), A6_work, A7_work, A8_work, downloaded papers in A*_dl*, A1_pdf, A2_lit).
  Reuse what is sound; re-check what you rely on.
- M30 finished: W strict 16.36 +- 0.39 (Ying 12.57 +- 0.54), scmd_tb/ying8_W14v7/fits/M30_refined (986 runs). Best cells 16.7 Gyr,
  mu 14.60 (box bottom), E 0.004-0.009; 59% of the strict weight at mu = 14.60.
- Box-edge table for all fits: scmd_tb/ying8_W14v7/tests/edge_check.txt (tests/edge_check.py). M55 best cell 17.0 Gyr / mu 13.80 / E 0.080
  (box corner and age ceiling; 26% weight at mu bottom, 18% at E bottom). NGC 4147/5053/5466 pile at the mu top and E = 0 edges;
  NGC4147_yingiso 54% at mu 16.50; M15 W (Ying box) 26% at the age ceiling; 47 Tuc and NGC 6362 stay clear of the edges.
- ALREADY CONFIRMED (do not re-derive; only assess consequences where your area needs it):
  * Every NGC 6791 sCMD pipeline (OG results in /dartfs-hpc/rc/lab/C/ChaboyerB/2d_ks/, scmd_noco_pipeline "New", scmd_emul_pipeline,
    scmd_W14_pipeline, scmd_W14feh_pipeline) reads the DSEP mock CMD
    /dartfs-hpc/rc/home/8/f007058/NGC6791_referee_isochrones_sCMDs/chaboyer_DM13.280_EBV0.200_age8.3Gyr_001.csv as its observed file
    (input 8.3 Gyr, DM 13.28, E(B-V) 0.20; the mock-recovery test of Dufresne et al. 2026, arXiv:2605.21682, which reports 8.49 +- 0.62
    recovered). The real Gaia file /dartfs-hpc/rc/home/8/f007058/cleaned_ngc6791_no_blue_stragglers.csv is commented out. n_observed = 1180
    = the mock. So the NGC 6791 numbers in scmd_6way_comparison.txt are mock-recovery results, not the cluster's age.
  * Minor: runs absent from runs.txt leak into some merged tables/posteriors (M30 21265, NGC4147 10725, NGC5053 10899, M15 W grid
    10647/10757), <= 0.1% of the weight, <= 0.004 Gyr.
- The user rejects calibration-star weights and chi-square: only the 2D KS matters.
