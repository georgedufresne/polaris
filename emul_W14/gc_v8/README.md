# emul_W14/gc_v8: W ext + age head v8 isochrones for all GC fits (started 2026-12-19)

User: "let's then redo all the clusters please ... with W ext + v8". Metallicity: "Ying's Z for his sets".

**Why.** The M30 age-head test (`scmd_tb/ying8_W14v7/lit_fits/compare/agehead_v8/README.md`) moved W's M30 age from
15.5 to 12.6 Gyr on the same 50 physics sets. That matches the real DSEP4 tracks (12.5) and Ying (12.3).

## Generator: `gen_gc_iso_v8.py`

It is the production generator `../gc_v7/gen_gc_iso.py`, loaded as a module and run with three changes.

- **The package.** CONF1DENCE-W 5fc61d1 (`../CONF1DENCE-W_5fc61d1`): flow W ext + `age_head_v8.pt`.
- **Two changes to `invert()`.** Both act only on rows that crash or corrupt the sCMD code.
  - *Jump guard.* Below the first selected EEP, a root more than 25 mass-grid steps (0.05 Msun) below the running cap
    is treated as absent. In the agehead_v8 test, the largest step between neighbouring rows was 5.9 steps in 5436
    good blocks. In the 24 broken blocks it was 127-180 steps: a ~0.35 Msun root at an RGB EEP that removed the whole
    main sequence. The production v7 files have such blocks too (25 in 60 sets).
  - *Bottom plateau.* Of the leading rows that share the lowest mass, only the last is kept (as `fix_bottom.py`).
- **Clusters and ages.** Output goes to `iso_<key>`. `m55aw1000` holds the alpha-corrected M55 sets. M15 ages run
  8-17 Gyr; the production 10-16 grid hit its top.
- **Z.** `--z-factor 1.0` for Ying's physics sets (M15, M30, M55A, NGC 4147, 5053, 5466, 6362). `1.121` for 47 Tuc,
  which uses our DSEP4 sets and our gs98getz.

**Validation** (`val/`, job lh_v8val). 20 M30 sets were generated at z-factor 1.121: the 15 sets with broken e8 blocks
plus 5 good sets. `val/check_val_v8.py` passes only if:
- every non-broken block is byte-identical to the test's `iso_e8/*/isochrones_bottomfix.txt`;
- every broken block now passes the block checks.

## Pipeline

The driver is `scmd_tb/ying8_W14v7/lit_fits/driver/run_v8all.sh`. Progress lines are in `driver.log` and start
with "v8 all".

1. **Validation.** Nothing else starts if it fails.
2. **Generation.** `gen_v8.batch` runs 5 runs per task. All 8 clusters are submitted at the start in priority order:
   M30, M15, M55A, NGC 4147, 5053, 5466, 6362, 47 Tuc. Job names are `lh_v8g_<key>`.
3. **Per cluster, in parallel:**
   - `check_v8.py` writes `runs_ok_<key>.txt` (complete and valid runs), `incomplete_` / `invalid_` lists and
     `age_limits_<key>.json` (the `age_limits_W.py` rule).
   - Incomplete runs get one regeneration round.
   - The refit is `<CL>_W8` in lit_fits/fits (`make_lit_setups.py`): MIST colours, the literature grid, and the
     production setup with one change, the isochrones. Bootstrap 10000; lit_statistics, posterior_lit, collect_results.
4. **Comparison.** `compare_w8.py` writes `compare_w8.txt/.png` from lit_fits/results.csv: W v7 vs W ext + v8 vs DSEP4
   vs Ying's isochrones vs Ying 2025, per cluster.

**Size.** About 128 MB per set, so about 1 TB for 7692 sets.

## Validation result (2026-12-19 13:56): PASS

`val/check_val_v8.txt`:
- 809 good blocks are byte-identical.
- 987 good blocks have identical EEPs and masses, with flow outputs within 5.8e-5. The largest differences are
  he_core_mass 5.8e-5, log L 4.1e-5 dex and log Teff 4.8e-6 dex.
- All 24 broken blocks are repaired: they now start at EEP 228-237 with the full row count.

**First run of the check.** The first run (13:52) demanded byte identity everywhere and failed. The split was by node
type:
- all 9 sets generated on t-nodes were byte-identical;
- the 11 sets on s- and q-nodes differed at every age, at the 1e-5 level, in the flow outputs only.

The flow's float arithmetic depends on the CPU type, while the age head's masses do not. The check now requires
identical EEP, age and mass columns (the inversion, where the guard acts) and flow outputs within 1e-4.

**Driver.** The driver was restarted at 13:55. Generation arrays for all 8 clusters were submitted at 13:56.
