# DSEP4 isochrone test set for the W emulator: 1, 5, 9, 12 and 14 Gyr

Built 2026-12-03. **115 isochrones from 29 physics sets.** They are DSEP4 stellar models with the Monte Carlo physics
read from each set's var file, turned into isochrones with pyeep 1.4, the EEP definition W v1.4 uses.

| age | isochrones | [Fe/H] range |
|---|---|---|
| 1 Gyr | 8 | -1.47 to -0.11 |
| 5 Gyr | 29 | -2.30 to +0.13 |
| 9 Gyr | 27 | -2.30 to +0.12 |
| 12 Gyr | 26 | -2.30 to +0.12 |
| 14 Gyr | 25 | -2.30 to +0.13 |

Seven sets have all five ages: 30002, 30020, 30030, 30040, 30056, 30080 and 30090.

## Files

| file | contents |
|---|---|
| `isochrones/iso_<set>.txt` | MIST-format isochrones of one set: only its included ages, 24 columns, blocks copied unchanged from pyeep's output |
| `all_isochrones.csv.gz` | every included isochrone in one table: set, EEP, age, masses, log Teff, log L, log g, log R, core masses and abundances, log L_H, log L_He |
| `var/var.<set>` | the DSEP Monte Carlo var file of each set (22 lines, see below) |
| `params.csv` | every physics value of each set, its Sobol coordinates, Z and initial Y |
| `manifest.csv` | all 100 sets x 5 ages, with the checks and `included` |
| `mc_check.csv` | the Monte Carlo check per set |
| `isochrone_vs_tracks.csv` | each included isochrone against its own tracks |
| `provenance/` | the DSEP4 namelists (Monte Carlo and physics switches), the three DSEP4 source changes (`dsep4_changes.diff`), the sampler, the runner and the isochrone builder |

## Physics sets

The 100 candidate sets (30000-30099) were drawn from a scrambled Sobol sequence in 23 dimensions. The distributions
are those of W's training grid:
- **Uniform:** mixing length 1.0-2.5, He and heavy-element diffusion 0.6-1.3, envelope and core overshoot 0-0.2,
  low-T opacity 0.7-1.3, conductive opacity -1 to 1, y_prim 0.244-0.249, dY/dZ 1.75-2.5.
- **[Fe/H]:** uniform from -2.5 to +0.45.
- **Normal, truncated at 2σ:** the nuclear rates, high-T opacity, triple-alpha, C12+He4 and plasma neutrinos.
- **Discrete:** [alpha/Fe] from -0.2 to 0.8 in 0.2 steps; KTTAU 0 or 5.
- **Excluded:** sets with Z > 0.06 were skipped.

The 29 sets here cover [Fe/H] -2.30 to +0.13, Y 0.245-0.329, every [alpha/Fe] (2-6 sets each) and KTTAU 0/5
(16/13).

**Var files** (`var/var.<set>`, the DSEP Monte Carlo format):
- Lines 1-22: [Fe/H], initial Y, [alpha/Fe], mixing length, FGRY, FGRZ, KTTAU, ALPHAE, ALPHAC, the 7 SSTANDARD rates
  (pp, He3+He3, He3+He4, p+C12, p+C13, p+N14, p+O16), alexcoef, opalcoef2, talphacoef, plascoef, cocoef, deboercoef.
- **Line 2** is the initial helium Y = y_prim + dY/dZ x Z. The runner sets X = 1 - Z - Y.
- **cocoef** is the Blouin (2020) conductive-opacity perturbation in [-1, 1], as in W's training. It is not a
  multiplier around 1.
- **Overshoot floors:** both codes switch envelope overshoot off below ALPHAE = 0.01 (set 30010, 0.0057, is
  affected). They differ for core overshoot (`mread`: "turn off overshoot for stability"):
  - DSEP4 switches it off below ALPHAC = 0.005. Sets 30018, 30084 and 30091 (0.0004, 0.0045, 0.0017) therefore ran
    without it. Their track headers show 0, and all three are in this package (30018 at 5 and 14 Gyr, 30084 at 5, 9,
    12 and 14 Gyr, 30091 at 1 and 5 Gyr).
  - dsepX, the code of W's training grid, switches it off below 0.01. Sets 30012 and 30040 (0.005-0.01) kept a very
    small core overshoot here that dsepX would have switched off.
  - Give W the var-file values, which is how its training labels were made.

## Stellar models: DSEP4 with the Monte Carlo physics on

**Monte Carlo on.**
- `LMonteCarlo=.TRUE.` is set in the control namelist of every [alpha/Fe] (`provenance/nml/*_3_DATA.nml`).
- **Checked for every track:** with LMonteCarlo on, DSEP writes the physics it read into each track's header.
  - All 1,920 tracks of the 29 sets carry their var file's 22 values: 1,711 exactly, and the 209 tracks of sets
    30018, 30084 and 30091 differ only by the ALPHAC floor above (`mc_check.csv`).
  - Track logs show the Monte Carlo branch's "triple-alpha luminosity reached 1% of total" message.

**Physics switches** (`provenance/nml/phys*.nml`): LBlouin20, LHS16 and LdeBoer17 are on. These are the defaults of
dsepX, the code of W's training grid; DSEP4 defaults them to off.

**Binary:** DSEP4 (HEAD ee8ed48 of `~/dsep4`) with three changes, in `provenance/dsep4_changes.diff`. None changes the
physics of a model that ran before.
1. `mread.f90`: a negative cocoef is allowed under LBlouin20, where it is a perturbation.
2. `main.f90`: the Monte Carlo run stops at log(L_3alpha/L) = -1.9 instead of -2, so every giant passes the RGB-tip
   EEP (log(L_He/L) = -2).
3. `starin.f90`: a start-up index guard (jcore >= 1).

On a run that does not need these changes, the output is bit-identical to the production binary.

**Other settings:** tracks run to 21 Gyr. Masses run from 0.2 to 3.0 Msun, 80 per set: 0.02 Msun steps at 0.5-1.0 and
0.025 at 1.0-1.6.

## Isochrones

**EEPs:** pyeep 1.4 (isochrone-toolbox 8dfe850), W v1.4's definition:
- 202 ZAMS; the central-hydrogen ladder;
- 454 TAMS; 626 base of the red giant branch;
- 1017 at log(L_He/L) = -4; **1055 the RGB tip** (log(L_He/L) = -2).

Isochrones are built by Dotter's (2016) method: Steffen monotonic cubic interpolation, smoothing and monotonic mass.

**Coverage:** each included isochrone runs from the lower main sequence to the tip, with 796-841 points and initial
masses 0.36-1.98 Msun. Stars below about 0.36 Msun do not get past X_c/X_c(ZAMS) = 0.95 in 21 Gyr, so no isochrone
starts lower. Neither do W's training tracks.

**Build notes:**
- DSEP4 writes the linear L_H and L_He under the names log_LH and log_LHe. The builder converted them to logs.
- Tracks that ended early on numerical problems were not used.

**Format:** the columns are those of MIST isochrone files (EEP, isochrone_age_yr, initial_mass, star_mass, ..., log_L,
log_LH, log_LHe, log_Teff, log_R, log_g, surface and central abundances). Only the columns DSEP provides are filled.

## Selection: what "included" means

Of the 500 set x age combinations, an isochrone is included only if all three hold:
1. It is **smooth** (no step between neighbouring points larger than 0.03 dex in log Teff or 0.15 dex in log L),
   **monotonic** in initial mass, and runs to the **RGB tip**.
2. **Every track of the set within its mass range is complete**, from its lowest mass to 0.05 Msun past its highest.
   - About a fifth of the 8,000 tracks of the full grid failed: start-up crashes in metal-poor stars above about
     1 Msun, numerical early stops near core hydrogen exhaustion, and a few hung runs.
   - An isochrone interpolated across such gaps can look smooth and still be wrong near the turn-off. In the worst case
     it was 0.11 dex off in log L.
3. It agrees with its own tracks.
   - Check: at main-sequence points (initial mass below 0.95 x the turn-off mass), log Teff and log L are compared with
     the two bracketing tracks, each interpolated in age to the isochrone's age and then in mass.
   - Limit: within 0.005 dex in log Teff and 0.02 dex in log L at worst.
   - For the 115: median offsets 5 x 10^-5 dex (log Teff) and 2 x 10^-4 dex (log L). The worst points are 0.004 and
     0.008 dex.

## Comparing with W

- **[Fe/H]:** W's training grid computed Z with a gs98getz that gives 1.121 x the Z of the one DSEP4 used here. To
  model the same Z, give W [Fe/H]_W = getz^-1(getz([Fe/H]) / 1.121) at the set's [alpha/Fe]. Z is in `params.csv`.
- **All other physics:** give W the var-file values (including cocoef and ALPHAC as written).
- **EEPs:** compare EEP by EEP, since the isochrones carry W's EEP numbers.

## Limitations

- These are 29 of the 100 sampled sets. The missing ones are mostly metal-poor at the young ages and sets whose
  ~1 Msun tracks failed, so the coverage is not the uniform Sobol design.
- At 1 Gyr only 8 sets, from [Fe/H] -1.47 to -0.11, are included.
- Code and full documentation: `emul_W14/testset_d4/` on Discovery scratch and in the polaris repository.
