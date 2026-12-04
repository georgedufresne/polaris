# m15_final_W14v7_1000: M15 with W v1.4 (age head v7) isochrones for 1000 Monte Carlo sets (2026-12-04)

**Purpose.** The user asked for "M15 with 1000 sCMDs from W". This is the 338-run W fit (`../m15_final_W14v7`, see
`../../emul_W14/gc_v7/README.md`) scaled to 1000 physics sets, on a grid wide enough to contain the minimum.

## Set-up

- **Runs:** the first 1000 KTTAU 0/5 sets of `M15/M15_var.tar` (10,000 M15 var files), runs 10001-11474. W's training
  has only KTTAU 0 and 5.
  - Var files (`../../emul_W14/gc_v7/m15_1000/var`) are made like the production ones: ALPHAC set to 0 and deboercoef
    = 1 appended.
  - The 339 sets that exist in `M15/dsep4/var` are identical to those.
- **Isochrones:** `gen_gc_iso.py --cluster m15w1000` (W v1.4, age head v7, z-factor 1.121, conductive opacity 0),
  10-16 Gyr in 0.1, written to `../../emul_W14/gc_v7/iso_m15w1000`. Completeness is checked by `check_iso.py`, with one
  retry.
- **Grid** (`setup.json` = `../m15_final_W14v7/setup.json` with `iso`, `ages`, `dm_grid` and `ebv_grid` changed). The
  338-run fit ran into its grid corner (15.0 Gyr, mu 15.30, E about 0.03), so the grid is widened:
  - ages 10.0-16.0 in 0.1;
  - mu 15.15-15.60 in 0.01;
  - E(606-814) 0.00-0.12 in 0.01, refined in steps of 0.001 (`refine/setup_override.json`).
- **Pipeline:** ours: joint artificial-star errors, ridge cut, KS refinement, bootstrap null of 10,000 fresh
  references, strict/shifted/scaled posteriors. Statistics come from local copies of `../m15f_statistics.py` and
  `../m15_best3_and_null.py`, with the 1000-run var directory and bins out to 16 Gyr and mu 15.15.
- **Reported:** the whole grid, and Ying's box (`_yingbox`: mu 15.3-15.6, E 0.08-0.15).
- **Comparison:** `compare_dsep4.txt` lists DSEP4 Monte Carlo on (500 runs, and the 338 KTTAU 0/5 runs), the 338-run
  W fit, and this fit.

## Driver (`run.sh`, log `run.log`, PID `driver.pid`)

Steps: generation -> check -> age limits (`age_limits_W.py ... 16.0 10.0`) -> grid -> refinement -> merge -> bootstrap
-> statistics. Lessons from the earlier W fits are built in:
- `stall_wait`: if nothing is left to start and the status has not changed for 90 minutes, the stuck workers are
  cancelled. One stuck unit held the 47 Tuc W grid for 24 h.
- `drop_unrefined`: before the merge, runs with any failed or unrefined unit are removed from `runs.txt` and listed in
  `runs_dropped.txt` (all runs stay in `runs_all.txt`). In the earlier W fits a handful of runs failed: RGB-tip points
  outside the BC table, or an empty ridge trace. Tested on the 338-run fit, it flags exactly its failed run 10029.

**Expected time:** about 1 h of generation, then roughly a day of grid on 240 physics + 32 free CPUs (about 6,000 CPU-h),
then refinement and bootstrap.
