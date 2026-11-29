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
