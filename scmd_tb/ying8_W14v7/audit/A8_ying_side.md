# A8 audit: Martin Ying's inputs and results (Ying, Chaboyer et al. 2025, ApJ 987, 52)

Auditor A8_ying_side, 2026-12-10. Read-only except files in this folder. Martin Ying is "he".
Findings are appended as they are established. Severity: critical|high|medium|low|info.

## Sources used
- Ying's code: `/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/<CL>/simulateCMD/` (global_var.py, path_config.py, runsCMD.py,
  runlauncher.py, vorbin_chi2.py, TestCMDPAR.sh, MakeTestCMD.f90, define_errors.f90, inputfiles/); his results
  `Catherine/<CL>/utile*/*.csv` (built by `utile*/combine_files.py` from `outchi2*/`). There is **no NGC 6362 directory**
  in Catherine/ (his NGC 6362 code, inputs and results are not on disk; only his GitHub notebooks `A8_dl/martin_github_nb/NGC6362_*.ipynb`).
- Paper: arXiv:2505.02969 source, `audit/A8_dl/ying2025_src/x/main.tex` (Table 1 = tab_uni_MC l.50, Table 2 calibration
  stars l.87, Table 4 = tab_indi_MC l.146-221, Table 5 = tab:sCMD l.254-296, 2D-KS method l.346-376, Table 7 = tab:results l.443-520).
- Work files: `audit/A8_work/` (utile_summary.py/.txt, ying_rule_check_rerun.txt, combine_outchi2.py, sgbartstar_effect.py/.txt,
  later scripts named below).

## Finding 1 (info): which code ran his published 2D-KS fits, and what it does
- `runlauncher.py <CL> <task> KS2d` (each `2dKS_analysis.sbatch`, e.g. `NGC4147/simulateCMD/2dKS_analysis.sbatch`, array
  10000-19999) -> `runsCMD.sCMD` -> `TestCMDPAR.sh` (MakeTestCMD, 4,000,000 stars, deltaMag 3.0) -> `vorbin_chi2.KS_2d`.
  Each cluster runs the copies of global_var.py / path_config.py in its **own** directory.
- `KS_2d.evaluate` (`NGC4147/simulateCMD/vorbin_chi2.py:595-611`): one-sample test of the observed stars against the 4M-star
  sCMD ECDF (LinearNDInterpolator of quadrant ranks); the statistic is the **99th percentile** of |dECDF|, not the maximum the
  paper describes (main.tex l.361 "return the maximum difference"). (mu, E) are found by `gp_minimize` with **50 calls,
  20 random starts** (l.629-634: M15 and 47 Tuc copies use 50 starts), so each (run, age) value is a noisy optimum.
  vorbin_chi2.py is identical in M30, M55, NGC 4147, NGC 5053, NGC 5466 (diff empty); M15 and 47 Tuc differ only in n_initial_points.
- Severity info (method difference already noted by A5); the gp_minimize noise adds scatter to his per-cell KS (see Finding 9).

## Finding 2 (info): his Table 5 binary fractions / PDMF slopes equal his code for the 7 clusters with code
Per-cluster own `global_var.py` `sCMD_vars` (feh, binary, pdmf) vs Table 5 (main.tex l.254-296):

| cluster | own copy: feh, binary, pdmf (line) | Table 5 alpha / f_bin | match |
|---|---|---|---|
| M15 | 227, 0.013, -0.99 (M15/simulateCMD/global_var.py:14-17) | -1.00 / 0.013 | yes (-0.99 vs -1.00 rounding) |
| M30 | 231, 0.012, -0.80 (M30 copy:18-21) | -0.80 / 0.012 | yes |
| M55 | 190, 0.04, -0.83 (M55 copy:2-8) | -0.83 / 0.04 | yes |
| NGC 4147 | 182, 0.029, 0.03 (NGC4147 copy) | 0.03 / 0.029 | yes |
| NGC 5053 | 225, 0.073, -1.26 (NGC5053 copy) | -1.26 / 0.073 | yes |
| NGC 5466 | 200, 0.066, -1.14 (NGC5466 copy:31-34) | -1.14 / 0.066 | yes |
| 47 Tuc | '077', 0.009, -0.84 (47Tuc copy:35-38) | -0.84 / 0.009 | yes |
| NGC 6362 | no code on disk | -0.58 / 0.046 | unverifiable |

The literature checks (A1, A2, re-read here) show the **Table 5 errors are in the citations and the M15 binary value, not in
code-vs-table**: M15 f_bin 0.013 is Milone et al. 2012 Table 2's NGC 7089 (M2) row (M15/NGC 7078 = 0.017; A1);
47 Tuc alpha -0.84 is not Ebrahimi et al. 2020 (who give -0.45 for NGC 104) but Paust et al. 2010's value, and M15 -1.00 is
Ebrahimi's, not Paust's: the Table 5 note swaps the two citations (A2). See Finding 3 for my own re-check of those entries.

## Finding 3 (low): define_range [Fe/H] codes for NGC 4147 / NGC 5053 swapped in several copies - harmless for the 2D KS
- `define_range` (box + feh) in the M15, NGC 5466 and M55 copies has NGC 4147 feh=225 and NGC 5053 feh=182
  (`M15/simulateCMD/global_var.py:68-79`), i.e. swapped; the NGC 4147 (feh 182), NGC 5053 (225) and 47 Tuc copies are right.
  The M55 and NGC 5053 copies also have NGC 5466's sCMD feh commented out (`# feh=225`, M55 copy l.32, NGC5053 copy l.32),
  which would crash an NGC 5466 run from those directories.
- Consequence: none for the published 2D-KS fits. define_range's feh is used only by `find_two_eeps` (vorbin_chi2.py:145-177,
  Voronoi path with UniSN=False, not used), never in `KS_2d`; the isochrone file is picked by `sCMD_vars` feh through
  `TestCMDPAR.sh` (`$inputiso/feh${feh}cmd.$r`), and each cluster's own copy has the right sCMD feh (Finding 2).
- Fix: none needed for the ages; tidy the copies if his code is reused.

## Finding 4 (medium): his synthetic-star errors are anchored to the wrong magnitude in M55, NGC 5466 and 47 Tuc (SGBartStar)
- MakeTestCMD gives a synthetic star of magnitude V the artificial-star (AST) error/completeness histogram of bin
  `V - Vsgb_iso + SGBartStar` (`Catherine/M55/simulateCMD/MakeTestCMD.f90:346-402`, `deltamag = Vsgb - SGBartStar(ifilter)`).
  SGBartStar (define_errors.f90 l.5-6, "magnitude of SGB in the artificial stars") must be the cluster's SGB in AST
  (instrumental) units = V_SGB - V_diff, I_SGB - I_diff, which his `<CL>_AS_test.ipynb` notebooks print ("V for AS test").
- Values in each cluster's define_errors.f90 (the copy TestCMDPAR.sh compiles) vs the SGB from his own AS-test notebooks:

| cluster (file date) | SGBartStar used (V, I) | SGB from his notebook (V, I) | used - right | what the used value is |
|---|---|---|---|---|
| M15 (2024-03-11) | -13.01, -12.825 | -12.998, -12.808 (`Files_from_Martin/M15_data/M15_AS_test.ipynb`: 18.64-31.638, 18.64-0.538-30.910) | -0.01, -0.02 | right |
| M30 (2024-04-25) | -13.71, -13.327 | -13.71, -13.327 (17.99-31.70; M30_AS_test.ipynb) | 0, 0 | right |
| NGC 4147 (2024-05-02) | -12.891, -12.486 | -12.891, -12.486 (19.76-32.651; 19.76-0.492-31.754) | 0, 0 | right |
| NGC 5053 (2024-05-07) | -13.213, -12.817 | -13.213, -12.817 (19.44-32.653; 19.44-0.47-31.787) | 0, 0 | right |
| **NGC 5466** (2024-05-22) | **-14.173, -14.147** | -13.373, -12.980 (19.28-32.6533; 19.28-0.472-31.78755; `A8_dl/martin_github_nb/NGC5466_AS_test.ipynb` cells 4-5) | **-0.80, -1.17** | = his short/long-exposure boundary 18.48-32.6533 = -14.173, 17.64-31.78755 = -14.148 (same notebook, cells 8-9) |
| **M55** (2024-05-21) | **-14.08, -14.14** | -13.70, -13.553 (his own earlier define_errors, `Files_from_Martin/Analysis_code/cmd_fitting/define_errors.f90:6`; our zero-point rule gives -13.67, -13.53) | **-0.38, -0.59** | = the short/long boundary: bin-6 edges of his M55 `inputfiles/VerrBoundary.dat` -14.08 and `IerrBoundary.dat` -14.14 |
| **47 Tuc** (2024-08-28) | **-13.01, -12.825** (M15's numbers) | -13.554, -13.228 (17.02-30.5742; 17.02-0.57-29.6777; `Files_from_Martin/47Tuc_data/47Tuc_AS_test.ipynb`) | **+0.54, +0.40** | copied from M15 |
| NGC 6362 | no code | notebook: V for AS test -13.419 | | unverifiable |

- Effect on the synthetic errors (`A8_work/sgbartstar_effect.py` -> `.txt`, his own Verr/Ierr histograms, 16-84 % half width,
  "used / right" in mmag at V - V_SGB):
  - NGC 5466: SGB-0.5 to SGB: V 5.1-5.6 / 1.6 (short-exposure bins used for long-exposure stars); MS at +1.0: V 1.9/2.5,
    I 1.7/3.9; +1.5: I 2.2/5.1. MS colour errors ~30-55 % too small, SGB/turnoff errors ~3x too large.
  - M55: SGB-0.25 to SGB: V 7.1/1.7, I 8.0/1.8 (at -0.5); MS +1.0: V 1.8/2.4, I 1.9/2.6.
  - 47 Tuc (opposite sign): errors taken 0.4-0.5 mag fainter, e.g. SGB+1.0 V 10.8/7.9, I 14.3/11.1; +1.5 I 19.0/14.3.
  - Completeness is >= 0.98 in all these bins, so only the error widths change.
- Effect on the ages: not measured (his KS needs his full sCMD grid). The 2D KS is fairly insensitive to few-mmag width
  changes (A5, README "Observed main sequences are 0.003-0.009 mag wider..."), so I expect a small effect (<~0.3 Gyr),
  but it is an error in the published M55, NGC 5466 and 47 Tuc sCMDs. It also bears on the paper's argument
  (main.tex l.334-344, Fig. "M55_compare") that ASTs underestimate the errors of less crowded clusters: the M55 sCMD
  used there (if made with this file) had MS errors ~25 % too small for a bookkeeping reason. Our own sCMDs, which do not
  use SGBartStar, still show the width excess (M55 0.0077 vs 0.0052), so the width problem itself is real.
- Our pipeline is not affected (it derives the zero points by rule; `inputs/prep_cluster.py`). The M15 replica
  (`scmd_tb/m15_martin_replica`) used the M55 value [-13.7,-13.553] instead of M15's (README caveat 1): that caveat stands.
- Fix/test: set SGBartStar to the notebook SGB values and rerun his MakeTestCMD + KS for a few hundred of his best
  cells per cluster (needs Slurm).

## Finding 5 (info): the prior boxes his code used match his Table 4, but two code copies were changed afterwards
Ranges actually present in his result tables (`A8_work/utile_summary.txt`) vs Table 4 (main.tex l.146-221) and the
current global_var.py:

| cluster | Table 4 mu / E | his 2D-KS results file range | current own global_var.py |
|---|---|---|---|
| M15 | 15.3-15.6 / 0.08-0.15 | 15.3-15.6 / 0.08-0.15 (`M15/outchi2_2dks_rerun`, Finding 8) | same |
| M30 | 14.6-14.9 / 0-0.10 | same (`M30/utile/M30_chi2_2dks.csv`) | same |
| M55 | 13.8-14.1 / 0.08-0.15 | same (`M55/utile/M55_2dks_chi2.csv`) | **13.7-14.2 / 0.05-0.15** (changed later; used by `M55_chi2_simple_iso.csv`, 2024-07) |
| NGC 4147 | 16.2-16.5 / 0-0.03 | same | same |
| NGC 5053 | 16.1-16.4 / 0-0.03 | same | same |
| NGC 5466 | 15.95-16.25 / 0-0.03 | same | same |
| 47 Tuc | 13.15-13.45 / 0-0.05 | same (`47Tuc/outchi2`, Finding 7) | **13.30-13.45** / 0-0.05 (13.15 commented out, 47Tuc copy l.89-98) |
| NGC 6362 | 14.40-14.80 / 0.05-0.10 | no file | no code |

- M55 provenance verified (`A8_work/m55_dir_provenance.py` -> `.txt`): 400/400 sampled files of `M55/outchi2` (408,703
  files written 2024-05-21..26, after the fit-star file `M55_fitstars_2dKS_ZPCR.dat` and define_errors.f90 of 2024-05-21)
  are identical to `M55_2dks_chi2.csv`. `outchi2_ZPCR` (2023-10) = `M55_chi2_2dks_wide_range.csv` (13.65-14.25 /
  0.045-0.185): an older set-up (older fit stars: its best KS 0.0183 is *worse* than the narrow box's 0.0135 although the
  box is a superset), so it is not a clean box test.
- The labels are wrong (A3): Table 4 "mu" is the apparent F606W modulus and "E(V-I)" is E(F606W-F814W), as his code uses
  them (`KS_2d.evaluate`: obs - [red, -dm] in (F606W-F814W, F606W)).

## Finding 6 (high): his published NGC 5053 "2D KS" row is the fiducial-line (simple isochrone) fit, not the 2D KS
- Rule check re-run (`scmd_tb/ying8_W14v7/tests/ying_rule_check.py` -> `A8_work/ying_rule_check_rerun.txt`): weighting every
  (run, age) cell of his 2D-KS file by exp(-0.5((KS-KSmin)/s)^2), s = 0.003, reproduces his Table 7 2D-KS rows:

| cluster | his 2D-KS file, s = 0.003: age, [Fe/H], mu, E | Table 7 2D KS (main.tex l.443-520) |
|---|---|---|
| M30 | 12.60 +- 0.55, -2.24, 14.816, 0.031 | 12.57 +- 0.54, -2.20, 14.81, 0.03 |
| M55 | 12.28 +- 0.62, -1.79, 14.037, 0.102 | 12.22 +- 0.56, -1.77, 14.03, 0.10 |
| NGC 4147 | 12.42 +- 0.45, -1.73, 16.481, 0.007 | 12.48 +- 0.54, -1.74, 16.48, 0.01 |
| NGC 5466 | 11.64 +- 0.72, -1.89, 16.148, 0.014 (s 0.004: 11.75 +- 0.74, -1.92) | 11.82 +- 0.73, -1.93, 16.14, 0.02 |
| NGC 5053 | **11.93 +- 0.53, -2.18, 16.337, 0.008** | **13.14 +- 0.54, -2.31, 16.25, 0.01** |

- No rule turns his NGC 5053 2D-KS file into the published row (`A8_work/ngc5053_alternatives.py` -> `.txt`): Gaussian widths
  0.002-0.01 or 0.1-1.0 x best give 11.5-12.5 Gyr, [Fe/H] -2.10 to -2.25, mu 16.33-16.34; even keeping only sets with
  [Fe/H] < -2.35 gives 12.33 Gyr and mu 16.35. mu 16.34 vs published 16.25 is 2 published sigma off at any width.
- **The same rule applied to his NGC 5053 fiducial-line fit file `Catherine/NGC5053/utiles/NGC5053_chi2_simple_iso.csv`
  (2024-07-04; `iso_fit.py`: sum of squared colour differences between the isochrone and his fiducial line
  `NGC5053_obs_iso.dat` over SGB +- 2 mag, gp_minimize over the same box) gives 13.16 +- 0.57 Gyr, [Fe/H] -2.33 +- 0.12,
  mu 16.257 +- 0.041, E 0.008 +- 0.007**: all four published numbers (13.14 +- 0.54, -2.31 +- 0.11, 16.25 +- 0.04,
  0.01 +- 0.01) within a few hundredths. Uniform weighting of cells within 1.5x the best gives 13.19 +- 0.51, -2.33, 16.256.
- So Table 7's NGC 5053 "2D KS" row was computed from the wrong results file (the fiducial-line chi2 fit made two months
  after the 2D-KS run), most likely a file mix-up when the table was assembled. His actual NGC 5053 2D-KS result is
  **~11.9 +- 0.5 Gyr** ([Fe/H] -2.18, mu 16.34). This explains the long-noted "his published NGC 5053 age does not follow
  from his saved results" (CONTEXT.md). It also matters for the comparison: our W fit (13.27 +- 1.68) agrees with his
  published value only by accident; against his real 2D-KS value W is ~1.3 Gyr older (as for NGC 4147).
- Fix: replace the NGC 5053 Table 7 row by the 2D-KS-file value (~11.9 +- 0.5 Gyr with his rule) or state the method.
  Control: the same rule on the other clusters' simple_iso files (`A8_work/simple_iso_rule_all.txt`, below) does not give
  their published rows.

- Control (`A8_work/simple_iso_rule_all.py` -> `.txt`): the same rule on the other simple_iso files gives M30 14.08 +- 0.74
  (pub. 12.57), M55 15.32 +- 0.55 (12.22), NGC 5466 12.74 +- 0.63 (11.82): only NGC 5053's coincides with its Table 7 row.
  The match is specific, so the mix-up conclusion has high confidence.

## Finding 7 (medium): his published 47 Tuc 2D-KS age cannot be reproduced from his files; the 2D-KS run on disk is 15 % complete and favours ~13.4 Gyr
- `Catherine/47Tuc/outchi2` (2D-KS values 0.020-0.11; directory last changed 2024-09-22) holds only 38,264 (run, age)
  cells from 1,529 of 10,000 runs; only 118 runs have >= 50 of the 51 ages (`A8_work/combine_outchi2.py` ->
  `tuc_outchi2_2dks.csv`, `tuc_rules.py` -> `tuc_rules.txt`). Box 13.15-13.45 / 0-0.05 (= Table 4).
- Best KS by age: 11 Gyr 0.0266, 12: 0.0214, 13: 0.0200, 14: 0.0206, 15: 0.0219. The Gaussian rule (s 0.001-0.005 or
  0.05-0.25 x best) gives **13.3-13.5 +- 0.7-0.9 Gyr, mu 13.36-13.38**, not the published 2D KS 11.76 +- 0.76, mu 13.40.
- His Voronoi file (`47Tuc/utiles/47Tuc_vorbin_chi2.csv`, 7,787 runs) gives 11.7-12.3 Gyr depending on the width; with
  s = 0.003 it gives 11.72 +- 0.89, mu 13.401, E 0.018, i.e. the published **2D-KS** row (11.76 +- 0.76, 13.40, 0.02)
  better than the published Voronoi row (11.89 +- 0.84, 13.37 +- 0.05; s 0.005 gives 11.99 +- 0.84, 13.385). This
  suggests (low-medium confidence) that the 47 Tuc 2D-KS row too was computed from the Voronoi results; it cannot be
  confirmed because the complete 2D-KS run is not on disk.
- Set-up of the on-disk 47 Tuc 2D-KS run: obs_type 'fitstars.dat' (`47Tuc/simulateCMD/path_config.py:4`; the +-2 mag
  `47Tuc_fitstars_2dKS.dat` exists but is not what the path points to), and M15's SGBartStar (Finding 4).
- Impact: his 47 Tuc 2D-KS age is unverified; the evidence on disk points ~1.5 Gyr older. (Our DSEP4/W 47 Tuc fits, 11.7-11.9,
  agree with the published number, so this matters for the record more than for our comparison.)
- Fix/test: ask Martin Ying for the complete 47 Tuc 2D-KS outputs, or rerun his KS2d for the missing runs (Slurm).

## Finding 10 (medium, context): his own fiducial-line fits put M30 and M55 at 14-15 Gyr, like our W fits
- Same rule on his `iso_fit.py` results (fiducial line, his isochrones): M30 14.08 +- 0.74 Gyr (mu 14.70), M55 15.32 +- 0.55
  (mu 13.81, E 0.074; M55 box then 13.7-14.2 / 0.05-0.15), NGC 5466 12.74, NGC 5053 13.16 (`simple_iso_rule_all.txt`).
  His 2D-KS values for the same isochrones are 12.6 (M30), 12.3 (M55), 11.6-11.8 (NGC 5466), 11.9 (NGC 5053).
- So with his own isochrones and data, the ridge-line shape prefers ages 1.5-3 Gyr older than his 2D KS for M30 and M55
  (the same two clusters where our W fits run to 15.5-16.4 Gyr). The M55 fiducial fit also drives mu to the bottom of its
  box (13.81 of 13.7-14.2) and E down, the same corner our W M55 fit goes to (13.80 / 0.080, edge_check.txt).
- Impact: the M30/M55 disagreement with Ying is not only "W vs his isochrones": his isochrones also want old ages when the
  ridge line dominates the fit; his 2D KS (99th percentile, gp_minimize box) is what lands them at 12.2-12.6. Worth a
  check of which CMD region drives our W preference for old ages (e.g., the SGB residuals noted for NGC 4147).
- Confidence medium: the fiducial fit is a different statistic, and its prior box (M55) was wider.

## Finding 9 (medium): his null and his weighting are not what sec. 4.2 describes; the published spreads come from a relative rule
- Null code (not on Discovery; his GitHub copy `Files_from_Martin/Analysis_code/cmd_fitting/vorbin_chi2.py:1249-1340`,
  class `KS_2d_resample`, output to `/home/mying/Desktop/resample/...`, so his null values are not on disk):
  reference = one 1,000,000-star sCMD of the base model (deltaMag 3.0); each of the resamples draws n_obs stars from a
  fresh 100,000-star sCMD of the same model (deltaMag 2.0) and scores it with the same 99th-percentile KS **at the true
  (mu, E): no distance/reddening optimisation**. The fits, in contrast, minimise KS over (mu, E) with gp_minimize, and
  carry real-data misfit. (It calls TestCMDPAR.sh with 10 arguments; the Discovery TestCMDPAR.sh exits unless given 9,
  another sign the null ran elsewhere.)
- Paper (main.tex l.368-374): "Set an isochrone with the lowest 2D KS test metric as the base model ... Construct 10,000
  resamples ... The final distribution ... will be used as testing statistics." It does not say how a KS value becomes a
  weight. The M15 replica (`scmd_tb/m15_martin_replica/README.md`) with this null design gets 0.0044 +- 0.0011 for 31,444
  stars and finds **every M15 fit 9.4-9.6 sigma above it**: read as a test, his null would give zero weight to all of M15.
- What reproduces the published rows (Finding 6) is a Gaussian weight in KS - KS_min with s ~ 0.003, i.e. the null width
  applied *relative to the best fit* (KS_min, not the null mean, is the zero point). Scaling the M15 null sd by
  1/sqrt(N) gives 0.0021 (M30, 8,328 stars), 0.0025 (M55, 6,130), 0.0030 (NGC 4147, 4,136), 0.0034 (NGC 5466, 3,188),
  0.0044 (NGC 5053, 1,979): the widths that reproduce the rows (0.002-0.004) are consistent with that. So his posteriors are
  "relative" (like our "shifted"), whatever the absolute fit quality; the paper should say so.
- Why his errors barely scale with N (M15 31k stars 0.39 Gyr ... NGC 5466 3.2k stars 0.73 Gyr): with a relative rule
  the spread is set by how many (physics, age) cells lie within ~1 null sd of the best, which is dominated by the
  age-physics-distance degeneracy, not by N; e.g. NGC 4147's age sd is 0.45-0.46 for s = 0.002-0.004
  (`ying_rule_check_rerun.txt`). Not an error, but the quoted uncertainties are conditional on that rule and on the box.
- Fix: state the rule; build the null with the same (mu, E) optimisation (A5's recommendation).

## Finding 11 (low): Table 2 calibration-star names are Hipparcos numbers written as HD numbers
- Table 2 (main.tex l.87-102) lists "HD103269, HD108200, HD46120, HD106924". These are the Chaboyer et al. 2017 /
  O'Malley et al. 2017 metal-poor dwarfs, known by **HIP** numbers: his own bibliography quotes Joyce & Chaboyer 2018's
  abstract "four single, main sequence stars with well-determined parallaxes: HIP 46120, HIP 54639, HIP 106924, and WOLF 1137"
  (`A8_dl/ying2025_src/x/reference.bib:1467`). HD 46120 etc. are unrelated stars. NGC 5053 and NGC 5466 rows are blank
  (no star listed). Calibration weights do not enter our 2D-KS comparison (the user rejects them); the KS-only rule already
  reproduces his M55 and NGC 4147 rows, so his calibration weights cannot have changed those much.
- Fix: rename to HIP; say which stars (if any) calibrate NGC 5053 / NGC 5466.

## Finding 8 (medium): the only M15 2D-KS output on disk is a half-finished rerun stuck on the box corner; the published M15 2D-KS row cannot be checked against his files
- `Catherine/M15/outchi2_2dks_rerun` (last write 2024-07-11 17:57): 218,911 cells, 9,956 runs, **no run with more than
  half its 41 ages** (~22 each), all combined here (`A8_work/combine_outchi2.py` -> `m15_outchi2_2dks_rerun_all.csv`;
  `m15_2dks_rules.py` -> `.txt`). **73 % of the cells sit exactly on the box corner mu = 15.6, E = 0.08**; best KS 0.0360
  (his own code with the +-2 mag M15 fit stars gives 0.0152 in the replica). Best KS by age falls monotonically to
  14 Gyr (0.0365) and stays flat to 16. The rule gives 14.2-14.35 +- 0.7 Gyr at mu 15.59 (77-83 % of the weight at
  mu >= 15.59, E = 0.080-0.082): not the published 13.39 +- 0.39, mu 15.49.
- Likely cause: `M15/simulateCMD/path_config.py:4` obs_type = 'fitstars.dat' -> `M15_fitstars.dat` = 69,648 stars,
  F606W 15.15-22.14 (SGB 18.64 +- 3.5), while the sCMDs are drawn within +- deltaMag = 3.0 of the SGB (runsCMD.py:13) and
  the paper says +-2 mag (main.tex l.115). Observed stars beyond the model's range can only be reduced by pushing mu to the
  box edge. The +-2-mag file `M15_fitstars_2dKS.dat` (31,444 stars, 16.64-20.64) is what the paper describes and what the
  replica used. 47 Tuc's path_config also says 'fitstars.dat' (78,435 stars, 13.52-20.52 = SGB 17.02 +- 3.5;
  `47Tuc_fitstars_2dKS.dat` has 46,538), so his 47 Tuc 2D-KS run may have the same mismatch (its cells are not corner-pinned,
  so unproven).
- His M15 Voronoi file (`M15/utile/M15_vorbin_chi2.csv`, complete, 9,974 runs) gives 13.3 +- 0.3-0.4, mu 15.45, E 0.082-0.086
  under the rule (13.17 +- 0.55 at s = 0.1 x best): consistent with his published Voronoi row 13.23 +- 0.51, 15.45, 0.08.
- The published M15 2D-KS row must come from an earlier run that is no longer on disk. The replica of his code
  (`scmd_tb/m15_martin_replica`, +-2-mag file, 500/1000 runs) gives 13.2 Gyr, mu 15.43, E 0.080, but with SGBartStar of M55
  and deltaMag 2.0 (its README caveat; Finding 4 confirms M15's own SGBartStar is right in `M15/simulateCMD/define_errors.f90`).
  The replica cannot reproduce +-0.39 because every fit is 9.5 null-sigma out (Finding 9).
- M15 ZPCR (memory note martin-m15-zpcr-files-are-m2): his `M15_fitstars_ZPCR.dat` / `_2dKS_ZPCR.dat` are M2 stars. M15's
  path_config does not point to them (unlike the six other clusters, which use `<CL>_fitstars_2dKS_ZPCR.dat`), and his
  published mu 15.49 is M15-like, so his published M15 fit most likely used genuine M15 stars without a zero-point map.
  Consequence: M15 is the only cluster in his Table 7 fitted without his zero-point correction (47 Tuc has none either).
- Impact on the comparison: our M15 DSEP4 14.21 vs his 13.39: his 13.39 rests on files that no longer exist; the
  replica's 13.2 is the best available check of his number.

## Finding 12 (medium for M55, low otherwise): his MC sets vs his Tables 1 and 4
From his Zenodo var tables, first 2,500 sets per cluster (`A8_work/zenodo_var_vs_tables.py` -> `.txt`):
- **M55 [alpha/Fe]: sets have mean 0.202 +- 0.113** (values 0.0: 380, 0.2: 1721, 0.4: 392, 0.6: 6, -0.2: 1), but Table 4
  (main.tex l.155) says Normal 0.40 +- 0.1 (Rain et al. 2019). Every other cluster matches its Table 4 mean: M30 0.399
  (0.40), NGC 4147 0.381 (0.38), NGC 5053 0.345 (0.35), NGC 5466 0.211 (0.21), NGC 6362 0.350 (0.32). So M55 was modelled
  with a prior centred 0.2 dex below the one published; the 0.40 looks like the intended value (the paper (main.tex l.536)
  discussion calls the [alpha/Fe] = 0.4 M55 set "well-calibrated"). [Fe/H] priors all match (M55 -1.900 +- 0.100, etc.).
  - Effect on the M55 age: at fixed turnoff, 0.2 dex less [alpha/Fe] = ~0.14 dex less [M/H] -> bluer, brighter models,
    so the fit needs an older age or more reddening/distance to compensate; a typical d(age)/d[M/H] of ~ -1 to -1.5 Gyr/dex
    suggests the M55 age with [a/Fe] 0.4 would be ~0.2 Gyr **younger** (estimate, not measured). His weighted [Fe/H] for M55
    (-1.77 published, vs prior -1.90) is pulled metal-rich, consistent with the fit compensating for the low [alpha/Fe].
  - Our W M55 fit uses his var files, so it inherits [alpha/Fe] ~0.2 (README table): same caveat for our 15.47 Gyr.
- **[alpha/Fe] is snapped to a 0.2-dex grid** in every set (only values -0.2 ... 0.8). For NGC 6362 the published prior
  0.32 +- 0.03 becomes 0.2 (25 %) / 0.4 (75 %): mean 0.35, sd 0.086, three times the stated width. Similar inflation for
  47 Tuc (0.31 +- 0.05; not in Zenodo here). Low impact, but Table 4's widths are not what the models sampled.
- Table 1 vs the var columns: mixing length U(1.0, 2.5), diffusion U(0.5, 1.3), KTTAU ~1/3 each, alexcoef U(0.7, 1.3),
  opalcoef2 N(1, 0.03), plascoef N(1, 0.05), cocoef N(1, 0.20), ALPHAE/ALPHAC U(0, 0.2): all match. Not in Table 1:
  **talphacoef** (triple-alpha rate factor, sd 0.15) is sampled; Table 1's dY/dZ (U 1.75-2.5) has no var column (only the
  resulting Y). Table 1's last reaction "16N + p -> 17F" should read 16O + p. All minor for the turnoff age.
- But two sampled inputs do not act as sampled in his 2024 models (A6, README "cocoef switch", "alexcoef hack"):
  alexcoef is overwritten to 1.5 in every run (`Catherine/dsep3/dsepX_stable/src/alex.f:117-118`), and cocoef acts as a
  step at 1.0 (Finding 13). So the published per-parameter error budget (Johnson indices, main.tex l.590-610) cannot be
  right for low-T opacity and conductive opacity.

## Finding 14 (medium): NGC 6362 - nothing of his published fit can be checked
- No `Catherine/NGC6362` directory (no global_var.py, define_errors.f90, fit stars, outchi2 or utile file); his Zenodo NGC 6362
  isochrones are all one identical isochrone (README "Ying's Zenodo NGC 6362 isochrones are defective"; redder than
  [Fe/H] -0.77 47 Tuc models, so not the models behind his 11.61 +- 0.98 Gyr); the ACS AST run itself stops at star 71,000
  of 99,999. Only his var tables and his GitHub notebooks exist (`A8_dl/martin_github_nb/NGC6362_AS_test.ipynb`,
  `NGC6362_data_cut.ipynb`).
- From the notebooks: his SGB is V = 18.19, VI = 0.587 (data_cut cell "V_SGB = 18.19"); zero points V_diff 31.6087,
  I_diff 30.88; "V_long_short = 18.19, I_long_short = 16.76" (the V value equals the SGB, probably a typo: our rule gives
  17.33 / 16.70). Our NGC 6362 setup uses our rule SGB 18.24 and zp 31.6287 / 30.9003 (`inputs/NGC6362/prep.json`)
  because the README believed he had no value: a 0.05 mag shift of the +-2-mag fit window relative to his. Small, but
  for strict "his inputs" consistency use 18.19.
- Impact: his NGC 6362 row (2D KS 11.61 +- 0.98, DEBs 11.83 +- 0.52) is unverifiable; our W 12.47 +- 1.31 is consistent
  with it within errors anyway.

## Finding 15 (low): smaller inconsistencies inside the paper
- "Each of the 10,000 sets of isochrones (in total of 420,000 isochrones)" (main.tex l.547): 41 ages x 10,000 = 410,000
  (runlauncher.py: `np.linspace(8000,16000,41)`); 51 ages (6-16 Gyr) for 47 Tuc / NGC 6362. His M55 file has 408,703 cells.
- "For GCs hosting DEBs (i.e., M55, 47 Tuc, and NGC 6809)" (l.553): NGC 6809 is M55; NGC 6362 is meant.
- M55 age 12.22 +- 0.56 in Table 7 but 12.22 +- 0.57 in the text (l.579).
- The 2D-KS statistic is the 99th percentile of |dECDF|, not "the maximum difference" (l.361; Finding 1).
- Sec. 2.2 (l.115): fit stars "within +-2 magnitudes" of the SGB; M15 and 47 Tuc path_config point to the +-3.5-mag files
  (Finding 8).
- Table 4 labels "mu" and "E(V-I)" are really the apparent F606W modulus and E(F606W-F814W) (A3; his code).
- Table 5 note: PDMF citations for NGC 104 (Paust, not Ebrahimi) and NGC 7078 (Ebrahimi, not Paust) swapped; M15 binary
  0.013 is M2's (A1, A2; Finding 2).
- Table 1 omits the sampled triple-alpha factor; "16N + p" should be 16O + p (Finding 12).
- Table 2: HIP numbers written as HD (Finding 11).
- Johnson-index error budget (l.590-610) treats alexcoef and cocoef as continuous inputs although the models ignore
  alexcoef and switch on cocoef (Findings 12, 13).

## Finding 16 (low; re-check of Table 5 against the original papers)
Re-read here from the sources on disk (not from his table):

| cluster | Table 5 alpha | source entry | Table 5 f_bin | Milone et al. 2012 Table 2, "WFC field" f(q>0.5) |
|---|---|---|---|---|
| M15 (NGC 7078) | -1.00 ("Paust 2010") | **Paust 2010 Table 3 has no NGC 7078** (`A8_dl/paust2010/paust2010_table3.txt`); Ebrahimi 2020 Table 2: 7078 -1.00 +- 0.04 (`A8_dl/ebrahimi2020_src/x/H_Ebrahimi.tex:745`) | **0.013** | **0.017 +- 0.003** (NGC 7089 = M2 is 0.013 +- 0.003) |
| M30 (7099) | -0.80 | Ebrahimi -0.80 +- 0.03 (l.747) | 0.012 | 0.012 +- 0.003 |
| M55 (6809) | -0.83 | Ebrahimi -0.83 +- 0.07 (l.744) | 0.04 | 0.040 +- 0.003 |
| NGC 4147 | +0.03 | Sollima & Baumgardt 2017 Table: 4147 0.03 +- 0.05 (`A8_dl/sollima2017_src/x/SollimaR1_plain.tex:228`) | 0.029 | 0.029 +- 0.005 |
| NGC 5053 | -1.26 | Ebrahimi -1.26 +- 0.04 (l.723) | 0.073 | 0.073 +- 0.005 |
| NGC 5466 | -1.14 | Ebrahimi -1.14 +- 0.06 (l.726) | 0.066 | 0.066 +- 0.004 |
| 47 Tuc (104) | **-0.84** ("Ebrahimi") | **Ebrahimi: 104 -0.45 +- 0.12** (l.714); -0.84 +- 0.12 is Paust 2010 Table 3 NGC 104 | 0.009 | 0.009 +- 0.003 |
| NGC 6362 | -0.58 | Ebrahimi -0.58 +- 0.07 (l.737) | 0.046 | 0.046 +- 0.003 |

Milone values from `scmd_tb/literature/milone2012_binary_fractions.csv` (A1 checked it equals Milone's Table 2).
So Table 5 has three wrong entries: M15 f_bin (M2's row), the M15 PDMF citation (Paust has no M15), and 47 Tuc's slope
(Paust's, not the cited Ebrahimi's). Effects (A1, A2 tests): M15 0.013 vs 0.017 negligible; 47 Tuc -0.84 vs -0.45 worsens
the KS and biases young in our pipeline (A2: our -0.45 is data-preferred). For his 47 Tuc result the steeper slope is
what he used (his code -0.84). Our setups: M15 0.017 (correct), 47 Tuc -0.45 (correct per cited paper); ying8 = Table 5 (correct).

## Finding 13 (high): his published ages come only from the cocoef >= 1 half of his models; the other half would give different ages
From his own 2D-KS files with the published rule (`A8_work/ying_posterior_diagnostics.py` -> `.txt`; MC inputs from his
Zenodo var tables cached by `cache_zenodo_var.py` -> `zvar_<CL>.csv`):

| cluster | weight on cocoef >= 1 | best KS cocoef >= 1 / < 1 (gap in s = 0.003) | age, all (= published rule) | age of the cocoef < 1 half ranked against its own best (mu, E, mixing length) |
|---|---|---|---|---|
| NGC 4147 | 1.000 | 0.0100 / 0.0278 (+5.9) | 12.42 +- 0.45 | 12.70 +- 0.54 (mu 16.496, E 0.001, alpha_MLT 2.36) |
| NGC 5053 | 1.000 | 0.0149 / 0.0289 (+4.7) | 11.93 +- 0.53 | 12.99 +- 0.44 (16.383, 0.003, 2.24) |
| NGC 5466 | 1.000 | 0.0167 / 0.0225 (+1.9) | 11.64 +- 0.72 | 11.37 +- 0.79 (16.220, 0.006, 2.23) |
| M55 | 1.000 | 0.0135 / 0.0297 (+5.4) | 12.28 +- 0.62 | 12.76 +- 0.50 (14.080, 0.085, 1.87) |
| M30 | 1.000 | 0.0114 / 0.0237 (+4.1) | 12.60 +- 0.55 | 13.27 +- 0.43 (14.853, 0.010, 1.95) |

- The cocoef switch (his 2024 models: lower-MS colour jumps 0.035 mag at cocoef = 1.0, turnoff and SGB move too; README
  "cocoef switch", A6 confirms in M15 and five ying8 clusters) means half of each 10,000-set ensemble never fits. The
  conductive-opacity prior N(1, 0.20) of Table 1 is effectively truncated to cocoef >= 1 in every published age.
- The other half, if it were the "right" side, prefers ages **0.3-1.1 Gyr older** in four of five clusters (NGC 5466
  -0.3), at the edges of the boxes (mu top, E ~ 0) and at high mixing length: so its colour offset is partly absorbed by
  age. Neither side is physically meaningful (the jump is a code artefact), so the ages carry a model-construction
  systematic of order +-0.5 Gyr that is not in his error bars.
- Other model problems (A6, README) and their direction:
  - alexcoef overwritten to 1.5 in every run (`dsepX_stable/src/alex.f:117-118`): 1.5x low-T opacity is ~2.9 sd of the
    stated U(0.7, 1.3); with W's sensitivities (+4.5 mmag/sd lower MS, +9.3 mmag/sd RGB) that is ~+13 mmag redder lower MS
    and ~+27 mmag redder RGB in all his models, compensated by higher mixing length (his weighted alpha_MLT 1.74-2.03 vs
    the prior mean 1.75) and E. Age effect not measurable from his files; likely a few tenths of a Gyr.
  - /montec/ common-block mismatch in the 2023 source: Monte Carlo switches read alphafe's storage; sets with
    [alpha/Fe] = 0 would run without the MC multipliers (M55 has 380 of 2,500 such sets). Effect limited to those sets.
  - His Z is 1.121x ours for a given [Fe/H] (Martin's gs98getz; memory note gs98getz-two-builds-w-feh): +0.05 dex in Z,
    i.e. his models are slightly metal-richer, so his ages are ~0.2 Gyr younger than models with the standard Z would give
    (A6 estimate).
  - NGC 6362 Zenodo isochrones identical (Finding 14).
- Fix/test: rebuild a few hundred of his sets with a continuous cocoef (2025 code) and refit; at minimum quote the
  cocoef < 1 vs >= 1 age difference as a systematic.

## Finding 17 (medium): his published posteriors are cut by the Table 4 boxes (distance top, reddening floor)
Weight of the published rule on box edges (mu within 0.01 of a bound, E within 0.002; `ying_posterior_diagnostics.txt`):

| cluster | box mu / E | w(mu top) | w(mu bottom) | w(E floor) | published mu, E |
|---|---|---|---|---|---|
| NGC 4147 | 16.2-16.5 / 0-0.03 | **0.57** | 0.00 | 0.25 | 16.48 +- 0.03, 0.01 +- 0.01 |
| NGC 5053 (2D KS) | 16.1-16.4 / 0-0.03 | 0.16 | 0.00 | 0.21 | (16.34 from 2D KS; 16.25 published = fiducial fit, Finding 6) |
| NGC 5466 | 15.95-16.25 / 0-0.03 | 0.08 | 0.00 | 0.08 | 16.14 +- 0.06, 0.02 |
| M55 | 13.8-14.1 / 0.08-0.15 | 0.22 | 0.00 | 0.03 | 14.03 +- 0.05, 0.10 |
| M30 | 14.6-14.9 / 0-0.10 | 0.13 | 0.00 | 0.01 | 14.81 +- 0.06, 0.03 |
| M15 (Voronoi file; 2D-KS file corner-pinned, Finding 8) | 15.3-15.6 / 0.08-0.15 | 0.00 | 0.00 | 0.33-0.38 (E <= 0.082) | 15.49 +- 0.03, **0.08 +- 0.01 = floor** |

- The weight piles on the **long-distance** edge, never the short one, and on E ~ 0 or the E floor. Along the
  age-distance degeneracy a longer allowed distance means younger fits, so his NGC 4147 (and M55, M30) ages are held up by
  the box top; his quoted mu errors (0.03) are box-truncated. The wide-box M55 run (2023 set-up, 13.65-14.25) moved the
  best cells to 13.8 +- 1.7 Gyr at mu 13.91 (`utile_summary.txt`), so the box matters, although that run used older inputs.
- M15's published E = 0.08 +- 0.01 is exactly the box floor (0.08-0.15 from Dutra et al. 2000); his own code's best fit in
  the replica is also E = 0.080. A3 reports W/DSEP4 M15 fits want even less reddening.
- Fix/test: rerun with boxes wide enough that no edge carries weight, or use independent distance priors (A3: BV21).

## Finding 18 (low): undocumented colour zero-point map in five of his fits
- path_config obs_type for M30, M55, NGC 4147, NGC 5053, NGC 5466 = `<CL>_fitstars_2dKS_ZPCR.dat`: his notebooks
  (`A8_dl/martin_github_nb/<CL>_data_cut.ipynb`, e.g. NGC4147 cells 10-13) subtract from each star's F606W-F814W the
  median colour offset from his fiducial (CubicSpline of `fiducial_lines.csv`) of its 50 nearest stars on the sky
  (the star itself included), with F606W unchanged. The paper never mentions this step (sec. 2.2, l.112-116 cites
  Legnardi et al. 2023 for no differential reddening). M15 (genuine-M15 file without map) and 47 Tuc (no ZPCR file) were
  fitted without it, so the clusters were not treated alike. The map is applied to the data only (not to the sCMD).
- Effect: our pipeline has its own map (zp_mag_frac); the memory note martin-m15-zpcr-files-are-m2 shows his recipe on
  our M15 data leaves the age unchanged, but no map at all flattens the M15 KS-age curve. So the map choice can matter
  for sparse clusters; untested for the ying8 clusters.
- Fix: document; test the ying8 fits with his recipe vs ours vs none.

## Finding 19 (low): his per-cell KS values carry optimiser noise comparable to his weighting width at large N
- gp_minimize with 50 calls / 20 random starts and no seed (Finding 1). The M15 replica's seed check
  (`scmd_tb/m15_martin_replica/README.md`, "Seed check"): refitting the same unit changes KS by 0.00107 per fit near the
  floor, DM by 0.007, E by 0.0004 - about one null sd for M15 (0.0011). For the ying8 clusters (s ~ 0.003) the noise is
  ~1/3 of the weighting width: it broadens and slightly lowers the minima (winner's curse, A5) but is not dominant.
- Also, in his 2D-KS files 3-9 % of cells have KS >= 1 (failed fits; e.g. NGC 4147 24,357 of 402,818), many pinned at a
  box corner (e.g. NGC 5053 "14600,16.1,0.03,1.22"); the rule check drops them (KS < 1), as his weighting would.

## Finding 20 (info): verified OK
- Each cluster's published 2D-KS fit used its own directory's code; sCMD [Fe/H] file codes (feh182/225/200/190/231) are
  right; vorbin_chi2.py identical across the ying8 clusters (Finding 1, 3).
- Binary fractions and PDMF slopes in his code = his Table 5 for all 7 clusters with code (Finding 2); NGC 4147, 5053, 5466,
  6362, M55, M30 Table 5 entries = the cited papers (Finding 16).
- Boxes in his result files = Table 4 (Finding 5); his fit-star windows are SGB +- 2 mag for the five ZPCR files
  (M30 16.00-19.99, M55 15.30-19.28, NGC 4147 17.79-21.76, NGC 5053 17.45-21.44, NGC 5466 17.28-21.28; 8,328 / 6,130 /
  4,136 / 1,979 / 3,188 stars).
- SGBartStar correct for M15, M30, NGC 4147, NGC 5053 (Finding 4).
- M55's published 2D-KS row comes from `M55/outchi2` (2024-05), made after his final M55 fit-star and error files (Finding 5).
- His published M30, M55, NGC 4147 and NGC 5466 2D-KS rows follow from his own result files with one rule (Finding 6),
  and his M15 Voronoi row from his M15 Voronoi file (Finding 8).
- Zenodo [Fe/H] priors match Table 4 for all six clusters; Table 1 distributions match the var columns (Finding 12).

## Summary (A8)
Which of his Table 7 2D-KS rows are backed by his own files (rule: Gaussian weight in KS - KS_min, s ~ 0.003):

| cluster | published 2D KS | from his files | status |
|---|---|---|---|
| M30 | 12.57 +- 0.54 | 12.60 +- 0.55 | reproduced (13 % weight at mu top) |
| M55 | 12.22 +- 0.56 | 12.28 +- 0.62 | reproduced; but sets use [a/Fe] ~0.2 not Table 4's 0.40; SGBartStar wrong |
| NGC 4147 | 12.48 +- 0.54 | 12.42 +- 0.45 | reproduced; 57 % weight at mu = 16.5 box top |
| NGC 5466 | 11.82 +- 0.73 | 11.64-11.75 +- 0.72 | reproduced; SGBartStar wrong |
| NGC 5053 | 13.14 +- 0.54 | **11.93 +- 0.53** | **published row = his fiducial-line fit file (13.16 +- 0.57, all four numbers match)** |
| M15 | 13.39 +- 0.39 | none (on-disk 2D-KS rerun half done, 73 % of cells at the box corner) | unverifiable; replica of his code 13.2 |
| 47 Tuc | 11.76 +- 0.76 | partial run (15 % of runs): ~13.4 | unverifiable; his Voronoi file with the same rule gives 11.72, mu 13.40 = the published 2D-KS row |
| NGC 6362 | 11.61 +- 0.98 | no code, no results, defective Zenodo isochrones | unverifiable |

Inputs: Table 5's wrong entries are M15 f_bin (M2's 0.013; M15 0.017), the M15 PDMF citation (Paust has no M15) and 47 Tuc
alpha (-0.84 is Paust's; cited Ebrahimi gives -0.45). His code matches his Table 5 everywhere it exists. His M55 sets use
[alpha/Fe] ~0.2 (Table 4 says 0.40). His synthetic errors are mis-anchored (SGBartStar) for M55, NGC 5466 (short/long
boundary typed in) and 47 Tuc (M15's value). Models: only the cocoef >= 1 half ever fits (the other half gives 0.3-1.1
Gyr older ages in 4 of 5 clusters); alexcoef fixed at 1.5; Z 1.121x. Statistics: his weighting is relative to the best
fit (not an absolute null test), his posteriors pile on the long-distance box edge, and his errors are conditional on
that rule and those boxes.

Consequences for the user's comparison: NGC 5053's "agreement" (our W 13.27 vs his 13.14) is an accident - his actual
2D-KS result is ~11.9, so W is ~1.3 Gyr older there as for NGC 4147. M15, 47 Tuc and NGC 6362 published 2D-KS ages cannot
be checked from his files. M30/M55: his own isochrones fitted to his fiducial lines give 14.1 / 15.3 Gyr, close to our
W 2D-KS ages, so the old-age preference is not unique to W.

END OF REPORT
