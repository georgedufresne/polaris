# gc_v7: M15 and 47 Tuc with W v1.4 isochrones and age head v7 (2026-11-28)

**Purpose.** The user asked:
- to update the W package to its new age head;
- to emulate the M15 and 47 Tuc isochrones with it;
- to redo both sCMD fits with our pipeline: joint artificial-star errors (not the advisor's independent draws),
  strict posterior, D17 box.

The fits are one-change versions of the Monte Carlo-on DSEP4 fits (`scmd_tb/tuc_final_mc`, `scmd_tb/m15_final_mc`):
only the isochrones change.

## Package update

- **What changed:** `~/CONF1DENCE-W` (GitHub `georgedufresne/CONF1DENCE-W`). The remote has no commit after fcfac3c
  (2026-11-18). The new age head, `age_head_v7.pt`, was already in the bundle but not the default; its README gives
  about 40 % lower held-out age error than v6.
- **Edit:** the default is switched to v7 in `predict_W.py` (`MODELS["v14"]["age"]`), with matching lines in
  `isochrone_W.py`, `README_W.md` and `data/model/DSEE_W_v14/README.md`.
- **Not committed or pushed:** that needs the user's say-so.
- **Snapshot for batch jobs:** `../CONF1DENCE-W_fcfac3c_v7` (COMMIT file; W_v14.pt and age_head_v7.pt md5 identical to
  home).

## Inputs and choices (`gen_gc_iso.py` docstring)

- **Var files:** the DSEP4 Monte Carlo sets of the production fits, in the same 22-line layout as NGC 6791's.
  - Line 2 (Yprim) is the initial Y in both the DSEP4 runner and W's training runner (X = 1 - Z - Y).
- **Z:** the DSEP4 runs used our `gs98getz`; W's grid used Martin's (1.121 x).
  - So W gets [Fe/H]_W = getz^-1(getz([Fe/H]) / 1.121), as in the NGC 6791 W14feh leg.
  - The bracket is W's [Fe/H] domain, -4 to +0.5.
- **W's training domain** (`DSEE_labels.h5`, sampled):
  - [Fe/H] -4.0 to +0.5; [alpha/Fe] -0.2 to 0.8 in 0.2 steps; Y 0.244-0.746.
  - Surface boundary condition: only 0 and 5.
- **Runs:** KTTAU 0/5 only, since W cannot emulate KTTAU 1 (`runs_<cluster>.txt`).
  - 47 Tuc: 692 of 996 production runs. M15: 339 of 500.
- **Conductive opacity:** `--cond zero`, W's default (mean Blouin20).
  - Our DSEP4 runs used Hubbard x cocoef (LBlouin20 off), which W's training does not contain.
  - Half of the cocoef values exceed W's range [-1, 1].
  - Effect below log L 1.5: up to 6e-4 dex in log Teff (validation below).
- **Ages:** the production grids, 47 Tuc 8.0-14.0 and M15 8.0-15.0 in 0.1.
- **Unchanged recipe** (`../gen_W14_iso.py`): masses 0.10-2.5 Msun on 1200 points; the flow's mode; MIST-format files
  (`iso_<cluster>/<run>/isos/isochrones_example.txt`, about 100 MB each).

## Validation (`validate_gc.py`, `validate_gc.batch`, `logs/validate_gc_11250196.out`)

- The generator's isochrones are identical to `isochrone_W.w_isochrone` (v7) at every age tested.
- **v7 vs v6:**
  - main sequence and subgiant/giant branch: 0.01-0.03 mdex in log Teff at fixed log L;
  - turn-off log L: by -4.9 to +1.3 mdex (the age-sensitive part).

  | run | age | MS median abs dlogTeff (mdex) | turn-off dlogL (mdex) | SGB/RGB median abs dlogTeff (mdex) |
  |---|---|---|---|---|
  | 47 Tuc 10002 | 11 Gyr | 0.01 | +1.28 | 0.03 |
  | 47 Tuc 10002 | 12 Gyr | 0.01 | +1.19 | 0.03 |
  | M15 10001 | 13 Gyr | 0.03 | -1.32 | 0.03 |
  | M15 10001 | 14 Gyr | 0.03 | -4.90 | 0.02 |

- **W v7 vs our Monte Carlo-on DSEP4 isochrone of the same var file:**

  | run | age | MS (mdex) | turn-off dlogL | turn-off dlogTeff | SGB/RGB (mdex) |
  |---|---|---|---|---|---|
  | 47 Tuc 10002 | 11 Gyr | 1.18 | -3.2 | -0.12 | 0.25 |
  | 47 Tuc 10002 | 12 Gyr | 0.80 | +11.0 | -0.17 | 0.22 |
  | M15 10001 | 13 Gyr | 0.95 | +4.3 | +0.31 | 0.29 |
  | M15 10001 | 14 Gyr | 1.47 | -6.2 | +0.48 | 0.28 |

  The "turn-off" is the hottest point; on the flat turn-off its log L is noisy.
- One full 47 Tuc run: 61 ages, 141,376 rows, 98 MB, 158 s on 4 CPUs.

## Runs (`driver.sh`, log `driver.log`)

1. **Generation** (`gen_gc.batch`, home conda env for torch): 47 Tuc 40 physics + 5 free tasks, M15 20 + 3, 4 CPUs
   each.
2. **Check** (`check_iso.py`):
   - every run has all ages (61 or 71);
   - truncated ages are flagged (fewer than 90 % of the neighbours' points);
   - missing runs are regenerated once (a lapsed Kerberos ticket can make home-env jobs fail silently);
   - output files: `complete_`, `incomplete_` and `truncated_<cluster>`.
3. **sCMD fits:**
   - `scmd_tb/tuc_final_W14v7/run.sh` -> `tuc_final_W14v7_refined`;
   - then `scmd_tb/m15_final_W14v7/run.sh` -> `m15_final_W14v7_refined`.
   - Both use 240 physics + 32 free CPUs; grid, refinement (E in 0.001), bootstrap, statistics.
4. **Baselines on the same runs:**
   - `scmd_tb/tuc_final_mc_k05`: DSEP4, 692 KTTAU 0/5 runs. strict 11.21 +/- 0.84 (29 runs); strict_D17
     11.72 +/- 0.66 (17 runs, all of production's).
   - `scmd_tb/m15_final_mc_k05`: 339 runs. strict 13.71 +/- 0.45 (32 runs); strict_yingbox 14.26 +/- 0.16 (9 runs).
5. **Final table:** `compare_W14v7.txt`.

**Boxes.**
- 47 Tuc: D17 = mu 13.15-13.45, E 0-0.05.
- M15: D17 is 47 Tuc's box, so M15 uses Ying's own M15 prior, mu 15.3-15.6, E 0.08-0.15 (`_yingbox`), as
  `scmd_tb/m15_final_mc_refined` did.

## Progress and issues (2026-11-30)

**Isochrones** (done 2026-11-28 20:27).
- Every run is complete: 692/692 for 47 Tuc with 61 ages, 339/339 for M15 with 71.
- `check_iso.py` flagged truncated ages: 9 in 9 runs for 47 Tuc, 30 in 24 runs for M15 (`truncated_<cluster>.tsv`).

**47 Tuc** (`scmd_tb/tuc_final_W14v7`).
- The grid took 24 h, 2026-11-28 20:31 to 2026-11-29 20:33.
- Five runs had failed grid units, so refinement could not finish them and `run.sh` stopped at the merge:
  - 10027: empty ridge trace, as run 10128 of `tuc_final_mc_indeperr`;
  - 10076 and 10426: NaN magnitudes. W's RGB-tip points (log g < -0.34, log Teff < 3.40) are outside the BC table, and
    hundreds of near-equal tip masses let the mass interpolation hit them;
  - 10732 and 10831: claimed units that never finished, in runs with a truncated age near 13.4 Gyr.
- All five are poor DSEP4 fits (best KS 0.039-0.21; scaled cut 0.0175).
- **Fix:** they are left out, with no code change.
  - `runs.txt` now has 687 runs; the 692 are in `runs_692.txt`.
  - `tuc_final_mc_k05` was rebuilt on the same 687 runs and is unchanged: strict 11.21, strict_D17 11.72. The 692-run
    version is `tuc_final_mc_k05_692`.
  - `resume.sh` runs from the merge on.
- **Merge:** best KS 0.00857 on the grid, 0.00795 refined. The DSEP4 best was 0.00891.
- **Bootstrap cell:** run 10005, 11.6 Gyr, mu 13.41, E 0.027.

**M15** (`scmd_tb/m15_final_W14v7`).
- The grid started early, 2026-11-29 22:05 to 2026-11-30 04:55, because its wait ended when the 47 Tuc driver
  stopped.
- One failed unit, 10029_8.9-9.7: NaN magnitudes, as above. DSEP4 best KS 0.0264.
- 17 refinement tasks had logged "end" but stayed RUNNING (spank-auks crash at exit). They were cancelled
  (`zombies_cancelled.txt`), and `run.sh` then stopped at the merge.
- **Fix:** 10029 is left out (338 runs; `runs_339.txt` kept).
  - `m15_final_mc_k05` was rebuilt on 338 runs and is unchanged: strict 13.71 +/- 0.45, scaled 13.75. The 339-run
    version is `m15_final_mc_k05_339`.
  - `resume.sh` runs from the merge on, after the 47 Tuc bootstrap.

**Final table:** `finish.sh` (log `finish.log`) writes `compare_W14v7.txt` once both resumes log "all done". The
`compare_W14v7.txt` from `driver.sh` was empty.

## Results (2026-11-30 14:41; `compare_W14v7.txt`, `../../scmd_tb/{tuc,m15}_final_W14v7/resume.log`)

**47 Tuc** (687 KTTAU 0/5 runs).
- W best fit: KS 0.00795, 1.4σ above its null (run 10005, 11.6 Gyr, mu 13.41, E 0.027). The DSEP4 best on these runs
  is 0.00891 (2.0σ).

| posterior (Gyr) | DSEP4, all 996 runs | DSEP4, same 687 runs | W v1.4 + age head v7 |
|---|---|---|---|
| strict | 11.20 +/- 0.84 (30 runs) | 11.21 +/- 0.84 (29) | 11.64 +/- 0.73 (42) |
| **strict_D17** | 11.72 +/- 0.66 (17) | 11.72 +/- 0.66 (17) | **11.87 +/- 0.61 (36)** |
| shifted_D17 | 11.72 +/- 0.68 | 11.76 +/- 0.69 | 12.00 +/- 0.76 |
| scaled_D17 | 11.83 +/- 0.76 | 11.87 +/- 0.77 | 12.05 +/- 0.83 |

- Other parameters, W strict_D17: [Fe/H] -0.743, mu 13.383, E 0.0245. DSEP4: -0.752, 13.390, 0.020.
- In the D17 box, W is 0.15 Gyr older than DSEP4 on the same runs; Ying's 2D KS is 11.76.

**M15** (338 runs). The W fit runs into the grid edges, so its posteriors are not usable.

- Best fit at each age (σ above each fit's own null):

| age (Gyr) | 12.0 | 13.0 | 13.5 | 14.0 | 14.5 | 15.0 (top of grid) |
|---|---|---|---|---|---|---|
| DSEP4, same runs | 3.9σ (E 0.072, mu 15.56) | 2.5σ (0.057, 15.45) | 2.7σ (0.050, 15.42) | 2.8σ (0.057, 15.49) | 2.8σ (0.087, 15.55) | 3.6σ (0.061, 15.31) |
| W v7 | 3.9σ (0.081, 15.54) | 4.0σ (0.044, 15.38) | 3.0σ (0.037, 15.32) | 2.4σ (0.031, 15.31) | 2.7σ (0.030, 15.30) | 2.2σ (0.027, 15.36) |

- The W minimum moves steadily older with lower E and smaller mu. It ends at the top of the age grid (15.0 Gyr) and
  the bottom of the distance grid (15.30), with E about 0.03, well below Ying's prior (0.08-0.15) and our DSEP4 fit
  (0.062).
- W strict over the whole grid gives 14.60 +/- 0.40, but this is truncated by the grid.
- Inside Ying's box (E >= 0.08), no W fit passes 3σ (best 3.7σ). Box shifted gives 12.83 +/- 1.30 and scaled
  13.01 +/- 1.03: broad, and pulled to the young end.
- **Why** (`colour_offsets.py`, `logs/colour_offsets.out`: W v7 minus DSEP4, 25 runs, mmag):
  - M15 at 13.5 Gyr: main sequence -6 (M606 4.5) and -5 (5.5); turn-off +2; subgiant branch +3. 47 Tuc at 12 Gyr:
    every offset within 3 mmag.
  - So the M15 isochrones differ by under 10 mmag, but the main-sequence-to-subgiant colour span grows. M15's fit
    valley is flat along the age-E-mu degeneracy (the DSEP4 fit is within 0.3σ from 13.0 to 14.5 Gyr), and that span
    change slides the W minimum along it to the grid corner.
  - So M15's age is sensitive to isochrone shape at the few-mmag level, consistent with the per-run ±1 Gyr spread of
    `../../scmd_tb/m15_ying_isochrones`.
- **Possible next steps** (not run):
  - extend the M15 grid to older ages and smaller mu, to see where W's unconstrained minimum lies;
  - impose a reddening prior.

## Why the M15 W fit differs from DSEP4 (2026-12-06)

1. **The [Fe/H] conversion is not it** (`feh_conversion_test/compare_z1.txt`, 10 runs).
   - Converted minus unconverted W at 13.5 Gyr: turn-off colour -2.0 mmag, turn-off M606 -16 mmag.
   - 0.5 Gyr of age gives +6.6 and +40 mmag, so the conversion is worth about +0.15-0.2 Gyr.
2. **opalcoef2 drives the run-to-run W - DSEP4 differences** (`w_minus_d4_vs_physics.py` ->
   `logs/w_minus_d4_vs_physics.out`, 100 runs at 13.5 Gyr).
   - Spearman rho with opalcoef2: -0.78 (MS colour), -0.92 (turn-off colour), +0.46 (SGB-MS span). No other column
     reaches |0.4|.
   - DSEP4 applies the Chaboyer & Krauss scheme (opalcoef1 = 0.98(2 opalcoef2 - 1) below log T 6.0, a ramp to opalcoef2
     at 7.0). In Catherine's code (W's training) it is dead (`../catherine_dsep3_audit/README.md`).
   - Slope: about 3 mmag in MS and turn-off colour per 0.03 (1 sigma) of opalcoef2. After removing it, the scatter is
     1-2 mmag.
3. **A systematic offset remains at opalcoef2 = 1:**
   - W - DSEP4: MS colour -4.4, turn-off +1.5, SGB +2.3, SGB-MS span +6.7 mmag;
   - this span offset is what slides the fit to low E and old ages.
4. **It is not emulator error** (`w_vs_training_tracks_m15.py` -> `logs/w_vs_training_tracks_m15.out`).
   - W reproduces 25 of its own training tracks at [Fe/H] -2.45 to -2.15 and 0.72-0.86 Msun: MS log Teff +0.1 mdex,
     turn-off +0.24 mdex, SGB +0.3 mdex (about 1 mmag), turn-off age +0.2%.
   - So the offset is a difference between Catherine's dsep3 and DSEP4 at the same var-file physics, not yet pinned down.
     Candidates: opalcoef1 = 0.98 at opalcoef2 = 1 in DSEP4, FreeEOS 2.2.1 vs 3.0.0, the opacity and boundary-condition
     tables.
5. **Resolved** (`../m15_code_diff_test/README.md`): DSEP4 with its OPAL Monte Carlo scaling switched off matches W to
   about 2 mmag and 0.5% in turn-off age. With the scaling on, the differences reach ±25 mmag and ±0.7 Gyr in turn-off
   age. Each run's best-fit age in the DSEP4 M15 fit tracks opalcoef2 (rho +0.48); in the W fit it does not (0.0).
   - 47 Tuc is less affected: its turn-off colour responds 1.2 mmag per 1 sigma of opalcoef2 against 3.2 for M15
     (`logs/w_minus_d4_vs_physics_47tuc.out`), and the D17 box fixes distance and reddening.
   - Both clusters respond to age about equally: turn-off colour 4.6 and 6.6 mmag per 0.5 Gyr
     (`logs/age_sensitivity.out`).
