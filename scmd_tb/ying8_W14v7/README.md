# ying8_W14v7: the other six clusters of Ying et al. 2025 with W v1.4 isochrones (2026-12-07)

**Purpose.** The user asked to replicate the rest of Ying et al. 2025 (ApJ 987, 52, arXiv:2505.02969, Table 7):
M30, M55, NGC 4147, NGC 5053, NGC 5466 and NGC 6362, each with 1000 W-emulated isochrone sets, then sCMDs, as was done
for M15 (`../m15_final_W14v7_1000`) and 47 Tuc. "Just the first 1000 for each, then let's see how close we are."

## Inputs

### Physics sets: Ying's own, from his Zenodo deposit

- Zenodo: doi:10.5281/zenodo.13998637 ("Data for The Absolute Age of Milky Way Globular Clusters"): one HDF5 per
  cluster, 10,000 sets each, with every set's 21 var-file values in `<run>/var`.
  - Downloaded by `zenodo/download.sbatch` (md5 checked against the record) to `zenodo/<cluster>/`.
  - On M15 run 10001 the `var` table equals `M15/M15_var.tar`'s `varfeh-227.10001` digit for digit.
- `../../emul_W14/gc_v7/make_ying8_var.py` writes `gc_v7/<key>_1000/var/varfeh-<XXX>.<run>`. The rule is the M15
  1000-set one (checked: it rewrites all 1000 M15 files byte for byte from the M15 HDF5):
  - the first 1000 sets in run order with KTTAU 0 or 5 (W was trained on those only; KTTAU 1 is skipped);
  - ALPHAC set to 0;
  - deboercoef = 1 appended.
- [Fe/H] of the 1000 sets against Ying's Table 4 priors:

| cluster | runs | [Fe/H] of the sets | Table 4 | [a/Fe] values in the sets (Table 4) |
|---|---|---|---|---|
| M30 | 20001-21487 | -2.314 +- 0.098 | -2.31 +- 0.10 | 0.4 mostly (0.40 +- 0.1) |
| M55 | 20002-21509 | -1.900 +- 0.100 | -1.90 +- 0.10 | **0.2 mostly, mean ~0.23 (Table: 0.40 +- 0.1)** |
| NGC 4147 | 10000-11515 | -1.819 +- 0.099 | -1.82 +- 0.10 | 0.4 mostly (0.38 +- 0.10) |
| NGC 5053 | 10001-11516 | -2.253 +- 0.119 | -2.25 +- 0.12 | 0.4 / 0.2 (0.35 +- 0.11) |
| NGC 5466 | 10002-11441 | -2.005 +- 0.150 | -2.00 +- 0.15 | 0.2 mostly (0.21 +- 0.11) |
| NGC 6362 | 10001-11483 | -1.081 +- 0.050 | -1.08 +- 0.05 | 0.4 / 0.2 (0.32 +- 0.03) |

  [a/Fe] is snapped to the 0.2 grid in his var files. M55's sets do not follow his Table 4 [a/Fe]; we use the sets as
  they are (they are what his models used).

- **Ying's Zenodo NGC 6362 isochrones are defective:** all 10,000 sets hold the same isochrone. At 12 Gyr and 0.7 Msun
  every set has colour 0.729 and F606W 6.134, sd 0.0000, whatever its physics; that is why the file compresses to 69 MB
  against 4.5 GB for the others. They are redder than our 47 Tuc DSEP3 models at [Fe/H] -0.77 (0.63-0.66), so they cannot
  be the models behind his NGC 6362 age. Only the var tables, which do differ per set, are used here. The other five
  clusters' isochrones vary normally (colour sd 0.02-0.03 at that point).

### W isochrones

`gc_v7/gen_gc_iso.py --cluster <key>w1000` (W v1.4, age head v7, z-factor 1.121 as for M15 and 47 Tuc, conductive opacity
0), ages 8.0-17.0 Gyr in 0.1 (his grid is 8-16; the M15 W fit ran into a 16 Gyr top), written to
`gc_v7/iso_<key>w1000/`. Completeness: `check_iso.py` (91 ages). One run takes 255 s on 4 CPUs and gives 145 MB.

### Photometry and artificial stars: ACS Globular Cluster Treasury

- Source: the user's archive tars in `Files_from_Martin/` (`n0104_to_n4590`, `n4833_to_n5986`, `n6352_to_n6584`,
  `n6809_to_n7099`, `_REAL` and `_ARTS`; Anderson et al. 2008, the data Ying used).
- `inputs/acs/extract.sbatch` pulls `final/REAL/<NGC>R.RDVIQ.cal.adj.zpt`, `<NGC>R.XYVIQ` and the `final/ARTS` files.
- **NGC 6362's artificial-star run is incomplete:** the output lists inputs 1-71,000 of 99,999 (contiguous); the
  remainder is dropped, not counted as lost.
- NGC 5053 and NGC 5466 have no `A.XYVIQ.cal.zpt` (only `.cal`).
- **Martin's `M15_data/M15.dat` is a truncated copy of `NGC7078R.RDVIQ.cal.adj.zpt`:**
  - its first 231,846 rows are identical to the archive's;
  - it ends mid-line at 41,500,672 bytes, missing the last 38,834 stars (14 %, the top of the field, y > ~3300);
  - Ying's M15 fit stars and ours were cut from it. 47 Tuc's `47Tuc.dat` is complete.

`inputs/prep_cluster.py` derives the per-cluster numbers, with Ying's by-eye steps replaced by rules and checked on M15
and 47 Tuc (`prep.sbatch`, tasks 6-7):

| quantity | rule | M15: rule (Ying / our setup) | 47 Tuc: rule (Ying / setup) |
|---|---|---|---|
| AST table | `ARTSTAR.LIST` + first 4 columns of `<NGC>A.XYVIQ` | identical to `M15artstars.csv` | identical to `47Tucartstars.dat` |
| AST zero points | median of real-star calibrated minus instrumental mags (`R.RDVIQ.cal.adj.zpt` - `R.XYVIQ`), SGB +/- 2 | 31.630 / 30.902 (31.638 / 30.910 by eye; setup 31.6176 / 30.8912) | 30.595 / 29.711 (setup 30.5742 / 29.6777) |
| short/long boundary | long-exposure share (flag wV / wI = 1) reaches 50 %, 41-star running mean | 17.45 / 16.75 (17.5 / 16.65) | 16.47 / 15.53 (16.48 / 15.55) |
| MSTO, SGB | ridge (our tracer) bluest point; SGB = 0.05 redder on the bright side | SGB 18.66 (18.64) | 17.06 (17.02) |
| fiducial | traced ridge, SGB +/- 3.3 | vs Ying's: MS <= 0.008, RGB <= 0.011 mag | MS <= 0.006, RGB <= 0.006 |

The zero point from the artificial stars' own calibration (`A.XYVIQ.cal.zpt`) agrees within 0.003 mag; only the
real-star rule works for NGC 5053 and 5466. The zero points only choose which artificial stars give a synthetic star its
errors.

Derived values (`inputs/<cl>/prep.json`, `prep.png`):

| cluster | MSTO V, colour | SGB rule (Ying's, used) | short/long V / I | zp V / I |
|---|---|---|---|---|
| M30 | 18.54, 0.446 | 18.06 (18.00) | 17.60 / 16.66 | 31.711 / 30.826 |
| M55 | 17.91, 0.537 | 17.32 (17.29) | 16.86 / 16.08 | 30.963 / 30.225 |
| NGC 4147 | 20.33, 0.438 | 19.84 (19.77) | 18.49 / 17.61 | 32.671 / 31.785 |
| NGC 5053 | 20.10, 0.419 | 19.49 (19.45) | 18.53 / 17.61 | 32.673 / 31.820 |
| NGC 5466 | 19.92, 0.419 | 19.35 (19.28) | 18.44 / 17.63 | 32.673 / 31.820 |
| NGC 6362 | 18.74, 0.535 | 18.24 (none; rule used) | 17.33 / 16.70 | 31.629 / 30.900 |

Ying's SGB is read off his fit-star files (`Catherine/<cl>/simulateCMD/<cl>_fitstars_2dKS_ZPCR.dat`, window SGB +/- 2);
our rule lies 0.02-0.07 fainter in all seven clusters that have one. His values are used, as for M15 and 47 Tuc.

### sCMD setups

`make_setups.py` writes `fits/<cl>/setup.json` from `../m15_final_W14v7_1000/setup.json` (our pipeline unchanged), with
the cluster's photometry, ASTs, zero points, short/long boundaries, SGB, BC node (MIST ACS/WFC at the nearest 0.25 dex),
Ying's prior box (Table 4: mu and E(V-I), steps 0.01, E refined in 0.001), his Table 5 mass-function slope and binary
fraction, ages 8-17 Gyr, and the M15 CMD-position settings moved with the turnoff and SGB (colour windows, ridge box,
blue-straggler box, zero-point reference stars).

One-unit tests (`fits/test_unit.py`, `test_units.sbatch`; run at 12 Gyr):

| cluster | our fit stars (Ying's) | s per age | full grid | MS colour width data / sCMD |
|---|---|---|---|---|
| M30 | 8441 (8328) | 69 | ~1740 CPU-h | 0.0089 / 0.0055 |
| M55 | 6206 (6130) | 50 | ~1270 | 0.0077 / 0.0052 |
| NGC 4147 | 4203 (4136) | 31 | ~780 | 0.0095 / 0.0090 |
| NGC 5053 | 2014 (1979) | 30 | ~750 | 0.0113 / 0.0071 |
| NGC 5466 | 3215 (3188) | 33 | ~820 | 0.0084 / 0.0070 |
| NGC 6362 | 6300 (none) | 39 | ~990 | 0.0086 / 0.0063 |

## Driver

`run_all.sh` (log `run_all.log`) waits for the generation, then for each cluster (cheapest first) runs the M15 steps:
check -> age limits -> grid -> refinement -> drop failed runs -> merge -> bootstrap (10,000) -> `ying8_statistics.py`
(strict / shifted / scaled) -> `ying8_best3_and_null.py`, `../refined_plots.py` -> `summary.txt` next to Ying's 2D-KS age.

## Results (W v7 fits; `summary.txt`)

| cluster | strict | shifted | scaled | Ying 2D KS (Table 7) |
|---|---|---|---|---|
| NGC 4147 | 13.89 +- 1.59 | 13.75 +- 1.60 | 13.42 +- 1.60 | 12.48 +- 0.54 |
| NGC 5053 | 13.27 +- 1.68 | 13.42 +- 1.54 | 13.50 +- 1.49 | 13.14 +- 0.54 |
| NGC 5466 | 11.36 +- 0.83 | 11.52 +- 0.96 | 11.73 +- 1.09 | 11.82 +- 0.73 |
| NGC 6362 | 12.47 +- 1.31 | 12.47 +- 1.33 | 12.48 +- 1.35 | 11.61 +- 0.98 |
| M55, M30 | running | | | 12.22 +- 0.56, 12.57 +- 0.54 |

## Why NGC 4147 differs from Ying (2026-12-08/09; `tests/`)

1. Same data: all of his fit stars are in our catalogues (positions to 0.01 px, magnitudes to the last digit).
2. His published numbers follow from his own per-unit 2D-KS results (`Catherine/<cl>/utile/*.csv`, from `outchi2/`):
   weighting every (run, age) fit by a Gaussian in KS of width ~0.003 reproduces M30, M55, NGC 4147 and NGC 5466
   (`tests/ying_rule_check.py`). That is what weighting by his bootstrap null does when his null is ~0.012 +- 0.003
   (his M15 null, 0.0044 +- 0.0011 for 31k stars, scaled to 4.2k stars). **NGC 5053 is the exception:** his own file
   gives ~12.0 Gyr, [Fe/H] -2.18, mu 16.34, not the published 13.14, -2.31, 16.25.
3. **One-change test, his isochrones in our pipeline** (`fits/NGC4147_yingiso`, his Zenodo isochrones for the same 983
   runs, `tests/convert_ying_iso.py`; everything else, including our bootstrap null and 3-sigma rule, unchanged):
   strict 12.55 +- 0.79, shifted 12.37 +- 0.60, scaled 12.19 +- 0.42 -> his 12.48 +- 0.54. Our null is the same
   width with either isochrone set (0.0154 +- 0.0053). Best KS 0.0095 (p = 0.90) with his isochrones vs 0.0126 with W;
   best fit per age with his isochrones 12: -1.1, 14: +0.9, 15: +1.7, 16: +1.8 sigma; with W 12: -0.4, 14: +0.9,
   15: +0.7, 16: +0.5. **So the W isochrones, not our statistics, make the NGC 4147 age older and wider.**
4. One-sample check (`tests/onesample_check.py`): W cells rescored against sCMDs 20x the data, with a one-sample null
   (0.0103 +- 0.0035, close to Ying's). W's 15-17 Gyr fits stay within 0.4-0.9 sigma of its best: a narrower null does
   not rescue W. (The grid's best cell scores 0.0152 instead of 0.0126 against the big sCMD: the grid minimum is
   partly model noise.)
5. W vs his isochrones for the same physics (40 runs, 12 and 14 Gyr): W's turnoff is 0.07-0.11 mag brighter in F606W and
   0.02 bluer, the subgiant branch is the same. Candidates: our Z convention (z-factor 1.121; his models are 0.05 dex
   metal-richer in Z), bolometric corrections (MIST vs his), isochrone construction (pyeep + W vs his code).

## NGC 4147: Martin Ying's isochrones vs W, set by set (2026-12-09; `tests/medoid_4147.py`, `tests/sensitivity_4147.txt`)

- **Medoid plot** (`tests/medoid_4147.png`, the user's medoid / +-1 sigma method, colour on an M_F814W grid because his
  files have no log L): at 12.4 Gyr W's medoid is 0.029 mag bluer at the turnoff and on the lower MS, with the same
  turnoff M814; his ensemble is wider (lower-MS 1-sigma boundary 0.029 vs W 0.019) and skewed red. W at 14.0 Gyr has
  about his 12.4 Gyr turnoff colour, 0.12 mag fainter: W(14 Gyr, mu ~16.36) mimics his (12.4 Gyr, mu 16.48), the age
  and distance shift of the W fit (E is boxed to 0-0.03, so a colour offset goes into age).
- **cocoef switch in his isochrones** (`tests/cocoef_step_4147.png`): his lower-MS colour jumps by 0.035 mag exactly at
  cocoef = 1.0 (mixing-length trend removed: +0.017 below, -0.018 above, flat on both sides); turnoff M814, subgiant
  point and RGB colour move too (10-22 mmag per sd of cocoef). cocoef >= 1 is uncorrelated with every other input and
  with run number. W (conductive opacity set to 0) shows nothing. **His fits use only the cocoef >= 1 half:** 100 % of
  the weight of his own results and 99.8 % in our pipeline with his isochrones; the other ~5,000 sets never fit.
- **alexcoef (low-T opacity) does nothing in his isochrones** (W: +4.5 mmag per sd on the lower MS, +9.3 on the RGB).
  The 2023 source in his tree (`Catherine/dsep3/dsepX_stable/src/alex.f:117-118`, "BC 07/15 put in a hack") sets
  alexcoef = 1.5 whenever LMonteCarlo is true: every run gets 1.5x low-T opacity and no variation. The 2025 code W was
  trained on (`dsepX/alex2.f`) has the assignment removed.
- **Common-block mismatch in the 2023 source:** /montec/ ends "plascoef, cocoef, LMonteCarlo" in alex.f, opal95.f,
  engeb.f, main.f, neut.f and condopac.f (HUNTOPAC) but "cocoef, alphafe, Yprim, feh, LMonteCarlo" in parmin.f,
  condopac.f (Hubbard69) and wrthead.f, so in the first group LMonteCarlo reads the storage of alphafe: those Monte Carlo
  switches would be off for [a/Fe] = 0 sets (M55: 149 of its 1000 sets). The 2025 code has one layout everywhere.
- **Provenance:** his NGC 4147 results are dated 2024-05; the dsepX binary W's training used was rebuilt 2025-04. The
  2023 source does not use cocoef in its Blouin branch, so his 2024 build lies between the two trees we have.
- Physics responses otherwise agree (mixing length -15/-22/-52 mmag per sd on MS / turnoff / RGB colour in both; [Fe/H],
  [a/Fe], He diffusion, KTTAU within ~1-2 mmag), except turnoff M814 vs [Fe/H] (W 36, his 25 mmag per sd) and vs He
  diffusion (W 4, his 11).
- **What is wrong with W for NGC 4147** (`tests/age_signal_4147.py` -> `.txt`, 121 cocoef >= 1 runs, i.e. the half his
  fit uses):
  - W does not carry less age information: its 14.0 Gyr isochrone, shifted in colour and F606W onto its 12.4 Gyr one,
    leaves 14 % more mismatch than his (every run), and W ages like his (12.4 -> 14.0 Gyr: turnoff colour +0.019 vs
    +0.017, turnoff F606W +0.136 vs +0.132, subgiant +0.119 vs +0.120).
  - The difference is a fixed shape offset at the same physics and age: W's turnoff is 0.067 mag brighter and 0.013 bluer,
    its subgiant point 0.012 fainter, so the turnoff-subgiant gap is 0.08 mag smaller. Ageing moves that gap by only
    ~0.01 mag per Gyr, so no age removes it.
  - W's three best fits leave 3-4 sigma residual pairs along the subgiant branch (V 19.5-19.8) and lower RGB (18.5-19.2)
    and pick low mixing lengths (1.43-1.54) and metal-rich sets (-1.60 to -1.75); with his isochrones the residuals are
    weak (mixing length 1.60-1.67, [Fe/H] -1.78 to -1.83). The fit offsets the misfit with older ages and smaller mu.
  - The same structure difference appears in M15 between our DSEP4 isochrones (real tracks) and his, and survives
    matching the colour tables (`../m15_isochrone_bc_test`: subgiant-turnoff gap -0.05 with MIST or PHOENIX BCs). So it is
    not emulator error: it is the stellar models (2024 vs 2025 code) or the track-to-isochrone step (pyeep vs his code).

## NGC 4147 statistics look (2026-12-09; `tests/stats_overview.py` -> `stats_overview_4147.png/.txt`, `tests/ks_noise_4147.py` -> `ks_noise_4147.png/.txt`)

Observations only, for the W fit and the Ying-isochrone fit in our pipeline (same 983 runs, same statistics):
- Under the 3-sigma cut: 554 W runs carry weight (56 under 1 sigma), 323 with his isochrones (149 under 1 sigma).
  Runs passing at each age: his isochrones peak at 12.5-13 Gyr (~200) and fall to ~20 by 15-16 Gyr; W peaks at 13 Gyr and
  stays at 100-135 runs per age from 14 to 17 Gyr.
- Posterior age against the cut: his isochrones barely move (12.25 at 0.5 sigma -> 12.55 at 3 sigma); W moves from
  12.0 (0.5 sigma) to 13.9 (3 sigma), 14.2 with uniform weights. 80 % of W's strict weight comes from fits with
  KS > 0.022 (best 0.0126).
- Passing cells lie on an age-distance diagonal; at young ages they sit on the box's upper edge mu = 16.50, and the old
  end runs down to the lower edge 16.20 at 16-17 Gyr. Along the diagonal the weighted fits raise the mixing length
  (W 1.62 -> 2.16, his 1.80 -> 2.13) and lower [Fe/H] (W -1.66 -> -1.85, his -1.69 -> -1.80).
- KS noise: one sCMD draw has KS scatter 0.0034 (W) / 0.0038 (his) for a fixed cell; the grid's single-seed value of the
  best cells is 0.007-0.008 lower than their 20-seed mean (choosing the minimum picks favourable draws).
- Seed-averaged, his isochrones have a clear minimum at 11.6-12.0 Gyr (0.0155-0.016), rising to 0.030 at >= 14.5 Gyr
  (4x the per-cell scatter). W's seed-averaged best cells are flat from 11.5 to 16.5 Gyr (0.0197-0.027; lowest at 16.0);
  its grid minimum at 12.1 Gyr is not there after averaging. The one-sample rescoring (20x sCMDs) gives the same flat
  W curve (12.0: 0.0154 ... 16.0: 0.0168).

## Subfolders added 2026-12-09/10
- `audit/`: the logout-proof multi-agent audit of all sCMD fits (`audit/CONTEXT.md`, `audit/AUDIT_REPORT.md` when done).
- `lit_boxes/`: literature research for new distance/reddening boxes (isochrone-independent distances, reddenings,
  conversion to mu606/E68), previews with the existing grids, and a literature-age table in the style of
  `age_table.png` (`lit_boxes/README.md`; start with `lit_boxes/REPORT.md` when done).
- `lit_fits/`: literature-prior refits on Slurm (new grids = production grid U +-4 sigma literature box), the statistics
  of the reported posterior (STATS.md, posterior_lit.py, injection-recovery mocks), the M30/M55/M15-W diagnosis (WHY.md),
  M55 with the corrected [alpha/Fe] prior, and the LaTeX summary (`lit_fits/writeup/summary_v1.pdf`, final
  `summary.pdf`). See `lit_fits/README.md`.
