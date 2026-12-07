# ying8_W14v7: the other six clusters of Ying et al. 2025 with W v1.4 isochrones (2026-12-07)

**Purpose.** The user asked to replicate the rest of Ying et al. 2025 (ApJ 987, 52, arXiv:2505.02969, Table 7):
M30, M55, NGC 4147, NGC 5053, NGC 5466 and NGC 6362, each with 1000 W-emulated isochrone sets, then sCMDs, as was done
for M15 (`../m15_final_W14v7_1000`) and 47 Tuc. "Just the first 1000 for each, then let's see how close we are."

## Inputs

### Physics sets: Ying's own, from her Zenodo deposit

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

  [a/Fe] is snapped to the 0.2 grid in her var files. M55's sets do not follow her Table 4 [a/Fe]; we use the sets as
  they are (they are what her models used).

- **Ying's Zenodo NGC 6362 isochrones are defective:** all 10,000 sets hold the same isochrone. At 12 Gyr and 0.7 Msun
  every set has colour 0.729 and F606W 6.134, sd 0.0000, whatever its physics; that is why the file compresses to 69 MB
  against 4.5 GB for the others. They are redder than our 47 Tuc DSEP3 models at [Fe/H] -0.77 (0.63-0.66), so they cannot
  be the models behind her NGC 6362 age. Only the var tables, which do differ per set, are used here. The other five
  clusters' isochrones vary normally (colour sd 0.02-0.03 at that point).

### W isochrones

`gc_v7/gen_gc_iso.py --cluster <key>w1000` (W v1.4, age head v7, z-factor 1.121 as for M15 and 47 Tuc, conductive opacity
0), ages 8.0-17.0 Gyr in 0.1 (her grid is 8-16; the M15 W fit ran into a 16 Gyr top), written to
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

Ying's SGB is read off her fit-star files (`Catherine/<cl>/simulateCMD/<cl>_fitstars_2dKS_ZPCR.dat`, window SGB +/- 2);
our rule lies 0.02-0.07 fainter in all seven clusters that have one. Her values are used, as for M15 and 47 Tuc.

### sCMD setups

`make_setups.py` writes `fits/<cl>/setup.json` from `../m15_final_W14v7_1000/setup.json` (our pipeline unchanged), with
the cluster's photometry, ASTs, zero points, short/long boundaries, SGB, BC node (MIST ACS/WFC at the nearest 0.25 dex),
Ying's prior box (Table 4: mu and E(V-I), steps 0.01, E refined in 0.001), her Table 5 mass-function slope and binary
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

## Results

(pending)
