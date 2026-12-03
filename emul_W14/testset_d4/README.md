# testset_d4: a DSEP4 isochrone test set for the W emulator (2026-12-02)

**Purpose.** The user asked for 100 isochrone sets spanning 1-14 Gyr, made with DSEP4 with the physics on, ranging in
metallicity and physics on a Sobol sequence, as a test set for the emulator. The isochrone code was to be refreshed.

## Physics sets (`sobol_params.py` -> `var/var.<set>`, `params.csv`, `logs/sobol_params.out`)

- **Sampling:** 100 sets, numbered 30000-30099, from a scrambled Sobol sequence in 23 dimensions (seed 20261202).
  - The dimensions are the 21 Monte Carlo inputs plus [alpha/Fe] and KTTAU.
  - Sets are the first 100 points of a 256-point sequence with Z <= 0.06; 6 points were skipped.
- **Distributions** are those of W's training grid (`DSEE_labels.h5` of the dsepX Monte Carlo grid). Details are in
  the script's docstring:
  - uniform over the training ranges for mixing length, the two diffusion factors, the two overshoots, low-T opacity,
    conductive opacity (-1..1), y_prim and dY/dZ;
  - [Fe/H] uniform from -2.5 to +0.45;
  - normal, truncated at 2σ, for the nuclear rates, high-T opacity, triple-alpha, C12+He4 and plasma neutrinos;
  - [alpha/Fe] in {-0.2, 0, 0.2, 0.4, 0.6, 0.8} (17-18 sets each, 13 at 0.8); KTTAU in {0, 5} (51/49).
- **Helium:** Y = y_prim + dY/dZ x Z, with Z from the DSEP4 runner's gs98getz.
- **Coverage:**
  - every continuous input fills all 10 deciles (6-13 sets per decile);
  - the centred L2 discrepancy is 1.30, against 1.63 for random points;
  - Z runs from 0.0001 to 0.054 and Y from 0.244 to 0.368.
- **Comparing with W:** W's grid computed Z with Martin's gs98getz (1.121 x ours). Feed W
  [Fe/H]_W = getz^-1(getz([Fe/H]) / 1.121), as `../gc_v7` does.

## DSEP4 set-up

- **Namelists** `nml/`: `M15/dsep4/env/nml_mc` (LMonteCarlo=.TRUE. for every [alpha/Fe]), plus LBlouin20, LHS16 and
  LdeBoer17 = .TRUE. in `phys1.low`, `phys1medm` and `physhighm`.
  - These three are dsepX's defaults (`parmin.f` DATA statement), the code of W's training grid.
  - DSEP4 defaults them to false, so our M15/47 Tuc DSEP4 grids ran without them.
- **Binary** `dsep4_blouin/`: DSEP4 HEAD (`~/dsep4`, src unmodified; the production binary has the same md5 as
  `~/dsep4/bin/dsep`) with two changes: `src/mread.f90` (below) and `src/main.f90` (the Monte Carlo stop at
  log(L_3alpha/L) = -1.9, see Isochrones). The originals are kept as `dsep4_blouin/*.orig`, and `~/dsep4` itself is
  untouched.
  - `mread` stopped on any negative cocoef, a check meant for the Hubbard multiplier.
  - Under LBlouin20, cocoef is a perturbation in [-1, 1] (`mainopac.f90`), as in dsepX, which has no check. The check
    now applies only without LBlouin20, and under LBlouin20 |cocoef| <= 1 is required.
  - Built with `build.sbatch` (cmake, as `~/dsep4/CLAUDE.md`); it loads its own `libfree_eos.so.1`.
- **Runner** `run_one.sh`: a copy of `tuc_dsep4_batch/run_tuc_dsep4_one_scratch.sh`. Its changes: the var file, the
  binary, the namelists, endage 21 Gyr (as `runmc_DSEE.sh`; 47 Tuc used 18) and the directories.
  - `PROG`, `NML`, `VARDIR` and `STOREBASE` override for validation.
- **Validation** (`validate/validate.sbatch`, `logs/validate_11279552_*.out`):
  - The production and patched binaries on the same inputs (47 Tuc var 10002, 1.0 Msun, production namelists) give
    byte-identical track and isochrone files (md5 9bdc0a02 / f5e13e2d, 8,203 lines; `validate/prod`,
    `validate/patched`).
  - Those two runs did not copy their files at the end, because I edited `run_one.sh` (endage) while they were still
    reading it. The files were recovered from their work directories. All grid workers started after the edit.
  - Set 30000 at 1.0 Msun (cocoef -0.62, LBlouin20 on) runs cleanly in 12 min. It logs "triple-alpha luminosity
    reached 1% of total" and ends at the helium flash (He core 0.481 Msun, log L 3.40, L_He/L = 0.01).

## Tracks (`make_units.py`, `worker.sh`, `worker.sbatch`, `driver.sh`)

- **Masses:** 80 per set, 0.20-3.00 Msun (`masses.txt`): 0.20-0.48 in 0.04, 0.50-0.98 in 0.02, 1.000-1.600 in
  0.025, 1.65-2.40 in 0.05, 2.5-3.0 in 0.1. The grid is dense where the turn-off masses of 1-14 Gyr lie. 8,000
  tracks, about 1,430 CPU-h expected.
- **Order:** the longest first (timings from the 47 Tuc logs).
- **Workers:** they claim units with mkdir and use the 47 Tuc grid's retry rules (a helium-flash crash after the tip is
  kept; any other failure is rerun from the mass-dependent seed and the longer track kept). Outcomes go to
  `tracks/<set>/status/<mass>.txt`.

**Start.**
- The first worker round (2026-12-02 14:21) ran nothing: `claims/` did not exist, so every `mkdir claims/<unit>` lock
  failed and each worker skipped all units within a minute.
- After the directory was created, the driver's resubmission (14:36, 240 physics + 32 free) started the grid.

## Isochrones: the refreshed builder (`build_iso.py`)

**What it uses.** pyeep 1.4 from isochrone-toolbox `origin/main` 8dfe850, exported read-only into
`isochrone-toolbox_8dfe850/`. That is W v1.4's EEP definition: ZAMS 202, the X_c ladder, TAMS 454, RGBBase 626,
log(L_He/L) = -4 at 1017 and -2 at 1055.

Building it on the 47 Tuc run 10002 tracks (`proto/`) exposed four problems with the old recipe:

1. **DSEP4 history columns.** DSEP4 writes the linear hydrogen- and helium-burning luminosities (`hlum`, `helum` in
   Lsun; `src/wrtout.f90`) under the names `log_LH` and `log_LHe`.
   - pyeep 1.4 places its helium rungs from these, so every EEP track stopped at the TAMS.
   - The builder converts them to log10 (values <= 0 become -99).
   - This is a labelling bug in DSEP4's output, not in its physics.
2. **Holes in mass.** Tracks that end early (0.56 Msun at EEP 246 between 0.52 and 0.60) broke Dotter's method, which
   needs the tracks at each EEP to be contiguous in mass. This is why the old builders needed `patch_lower_ms.py`.
   - A track ending below both its neighbours is dropped.
3. **Incomplete-track rule.** pyeep, like MIST's `make_iso`, drops any track above `very_low_mass_limit` (0.5) that
   does not reach the last EEP. That removed the 0.6-0.8 Msun tracks, which end on the main sequence only because of
   the age limit.
   - `very_low_mass_limit` (iso only) is set per set to the heaviest track that ran to the age limit.
4. **The RGB tip.** pyeep 1.4 puts EEP 1055 at log(L_He/L) = -2. DSEP's Monte Carlo branch stops a giant at exactly
   that point ("triple-alpha luminosity reached 1% of total").
   - **Change (2026-12-02, at the user's request):** the test-set binary stops at log(L_3alpha/L) = -1.9 (1.26 %)
     instead (`dsep4_blouin/src/main.f90`; the log line keeps the original text), so every giant passes -2 and pyeep
     finds the tip by itself.
   - Test (`validate/validate_tip19.sbatch`, `validate/tip19/`):
     - set 30000 at 1.0 Msun is bit-identical to the 1 % track for all its 8,413 models, then runs 4 more across -2
       to -1.885;
     - set 30047 ([Fe/H] -2.48) at 0.8 Msun crosses -2 two models before the end;
     - the tip luminosity is unchanged (log L 3.4020 vs 3.4019).
   - The grid restarted 2026-12-02 15:33 with this binary.
   - The relabelling below stays only as a fallback; it acts only on a track whose last model is below -2.
   - The first grid round with the 1 % stop (273 tracks by 15:00) is set aside in `try_1pct/`: tracks, claims, logs,
     the driver log and the leftover work directories of the cancelled runs.
   - The last saved model lands a hair above or below -2 by chance: -1.995 to -2.020 in the prototype, where pyeep found
     the tip in only 4 of 17 giants.
   - The final model is the brightest point of every such track, so the builder sets its log_LHe to log_L - 2 when the
     track stopped within 0.05 dex below -2 with a He core >= 0.40 Msun. That places EEP 1055 on it and changes
     nothing else.
   - Isochrones now run to the tip.
   - A first version cut the isochrones at EEP 1017 instead. That cut was also wrong below 1017: without the 1055
     primary, pyeep spaces the giant-branch EEPs differently. On the 0.85 Msun track EEP 908 sat at log L 1.65 instead
     of 2.93, and the last 17 EEPs jumped 0.6 dex. With the tip set, the giant branch is evenly sampled, as in W's
     training tracks.
   - The prototype tip build checks out: 131 ages, 708-841 points, all to EEP 1055. Its 14 Gyr isochrone at EEP 908
     (log L 2.934) matches the bracketing 0.85/0.90 Msun tracks.

**Interpolation.** "cubic" (default), as in Dotter (2016) and MIST: Steffen monotonic cubic, smoothing, PAV. pyeep
1.4's shipped linear settings are available with `--interp linear`. The two gave the same point counts on the
prototype.

**Prototype result** (47 Tuc tracks, 37 masses, 18 Gyr endage):
- all 131 ages run from about 0.36 Msun to EEP 1017, with 670-803 points, monotonic in mass;
- no EEP gaps up to 6.2 Gyr;
- a few small lower main-sequence gaps above 7 Gyr, from that grid's 0.04 Msun spacing and 18 Gyr endage. The test set
  uses 0.02 and 21 Gyr.

**Lower limit.** Stars below about 0.36 Msun do not pass X_c/X_c(ZAMS) = 0.95 within the age limit, so they have no EEP
after the ZAMS and the isochrones start near 0.36 Msun. W's own training has no real tracks below about 0.35 Msun.

**Output:** `iso/<set>/isochrones.txt` (MIST format, ZAMS region to the RGB tip), `checks.json` and `build.log`. `build_iso.sbatch` runs an array
of 100 builds, at most 60 at a time with 4 CPUs each.

## Summary

`summarize.py` writes `summary.txt` and `summary.csv`: track outcomes and isochrone checks per set.

## Track grid result and the start-up failures (2026-12-03)

**Grid.**
- 8,000 units finished by 2026-12-03 10:47.
- 15 units hung: sets 30003, 30049 and 30094 at 1.525-1.70 Msun, ages 1.4-2.5 Gyr, near the end of the main
  sequence; their logs stopped at 18:2x-18:5x on 12-02.
  - These three sets are metal-rich (Z 0.033-0.054), helium-rich (Y 0.31-0.37), have mixing length 1.3-1.4 and
    KTTAU 0.
  - They were cancelled on 12-03, and their status files say `standard_rc=hung`.
- 1,268 tracks produced nothing: an instant SIGSEGV at the same address with both seeds.
  - The failures follow metallicity (Spearman -0.94 with Z per set) and rise with mass: 1-2 sets at 1.0-1.1 Msun,
    25 at 1.6, 40 at 2.0, 72 at 3.0.
  - They do not depend on the other inputs (|rho| <= 0.14).

**First isochrone build** (driver 11:01, with those tracks missing): 66 sets with a failing age, 92 with EEP gaps. It
is to be rebuilt after the retry.

**Diagnosis** (debug build `dsep4_blouin/build_debug.sbatch`: `-g -fcheck=bounds`; `validate/debug_crash.sbatch`,
set 30047 [Fe/H] -2.48 at 1.0 Msun):
1. `starin.f90:180` read `hcomp(:, jcore)` with `jcore = 0`: the pre-MS polytrope from `newpoly` had no core
   boundary.
   - dsepX has the same code (F77, no bounds checks) and survives by accident.
   - Fix in the copy: `jcore`/`jenv` are clamped to >= 1. A normal run stays bit-identical (`validate/clamp`:
     set 30000 at 1.0 Msun, md5 45e18bfc, same as the grid track).
2. After that, `eqrelv.f90:110` gets a NaN temperature index in the first iterations: the starting model itself is
   bad.
   - The runner's starting point (log L 0.13141 alpha_MLT + 1.375, log Teff 0.04724 alpha_MLT + 3.525, the
     same for every mass and Z; "Change March-2-2025") is far to the cool side of the metal-poor Hayashi track.
   - W's training runner (`runmc_DSEE.sh`) starts 0.145 dex brighter and 0.069 dex hotter. `START=dsee` is now in
     `run_one.sh`. It got the 1.0 Msun case past start-up, but that run crashed after 40 s; 2.6 Msun still crashed
     at once.
   - A start-point scan (`validate/scan_start.sbatch`, `START=custom TEFF0/LUM0`) is testing log Teff 3.62-3.74 x
     log L 1.6-2.8 at 1.0 and 2.6 Msun.

**Other runner changes, all inactive unless set:** `DSEP_TIMEOUT` (wall limit per run, for retries) and the
`START=dsee` / `START=custom` options. `worker.sh` takes `UNITS` (a unit list; `units_retry.txt` holds the 1,283
failed units).

**Start-point scan result** (set 30047, [Fe/H] -2.48; 20-min runs):
- 2.6 Msun: every start with log Teff >= 3.66 and log L >= 2.0 (except 3.74/2.8) runs to the tip (0.277 Gyr).
  log Teff 3.62 works only with log L 2.8, and 3.70 works at every log L.
- 1.0 Msun: only log Teff 3.70 and 3.74 with log L 1.6 reach the tip (5.5 Gyr). Most other starts end cleanly
  (exit 0) at about 3.8 Gyr, near core hydrogen exhaustion.

**Second failure mode: clean early stops.**
- From the first isochrone build's track ends: 1,191 tracks that the grid counted as successful end before the tip
  although a lighter track of the same set reaches it.
  - By last EEP: 692 at 454 (TAMS), 210 at 370, 115 at 339, 98 at 626, 40 at 1017.
  - 90 sets; mostly 0.75-1.25 and 1.75-2.75 Msun.
- Many DSEP4 error paths (convergence failures in eqrelv, kemcom and envint, atmosphere tables out of range, shell
  array overflow) write to the short output (unit 20, `fort.20`) and `STOP` with exit status 0, which the runner reads
  as success.
- `run_one.sh` now keeps the last 80 lines of `fort.20` as `short_m<mass>.txt` next to each track.
- `validate/early_rerun.sbatch` reruns 7 such tracks (`validate/early_sample.txt`) to read their stop reasons.

**Early-stop reruns** (`validate/early/`, short outputs kept): the 7 reruns are bit-identical to the grid tracks (DSEP4
is deterministic).
- 30077 at 0.98 and 30028 at 1.35 Msun: near core hydrogen exhaustion the corrections diverge, then "LOG T OF 125.8
  (9.87) OUT OF OPAL 95 TABLE RANGE" and STOP.
- 30050 at 0.90 Msun: "EQRELV NON-CONV" with NaN, then STOP.
- 30069 at 1.65 Msun: "CORRECTIONS EXCEEDED TOLERANCES" near the RGB tip (He core 0.456 Msun, log L 3.35).
- 30071 at 1.85 Msun: core log T 8.97 beyond the OPAL table just before helium ignition (log L_He/L -2.59).
- 30034 at 2.05 and 30087 at 2.5 Msun are complete: non-degenerate helium ignition (log L_He/L -1.83, He core 0.32-0.33,
  log L 2.33). pyeep 1.4, like W's training tags, ends stars without a degenerate red giant branch at the TAMS.

**All 1,191 early-ending tracks, classified from their last model:**

| class | tracks | masses |
|---|---|---|
| complete (log(L_He/L) >= -2 at the end, i.e. EEP 454 by pyeep's rule, as in W's tags) | 681 | 2.0-3.0 Msun |
| real numerical early stops | 510 | 348 near 1.0, 102 near 1.5, 51 near 2.0, 9 near 0.5 Msun |

**Failures in total:** 1,268 start-up crashes + 510 early stops + 15 hung = 1,793 of 8,000 (22 %).

## Package (2026-12-03): `package/testset_d4_isochrones_1-5-9-12-14Gyr.zip`

**Contents:** the isochrones at 1, 5, 9, 12 and 14 Gyr that pass every check, with their sets' var files
(`package_testset.py`; the package README source is `package_README.md`).

**Selection** (`package_selection.csv`; per-set failures in `bad_masses.json`). An isochrone is included if all hold:
- smooth, monotonic in mass, and running to the tip;
- every track in its mass range complete;
- within 0.005 dex in log Teff and 0.02 dex in log L of its own tracks on the main sequence.

**Result:** 115 isochrones from 29 sets: 8 / 29 / 27 / 26 / 25 at 1 / 5 / 9 / 12 / 14 Gyr. Seven sets have all five
ages.
- Of the 270 "smooth to the tip" isochrones, 153 were interpolated across failed tracks and are left out.
- The worst of those was 0.11 dex off in log L near the turn-off (set 30050, 9 Gyr, where the 0.78-0.82 Msun tracks
  stopped early).

**Monte Carlo check:** all 1,920 tracks of the 29 sets carry their var-file values in their DSEP iso headers. The 209
exceptions are tracks of 30018, 30084 and 30091, whose ALPHAC is below DSEP4's 0.005 floor and was set to 0.

**Overshoot floors:** dsepX switches core overshoot off below ALPHAC = 0.01, DSEP4 below 0.005. Packaged sets 30012 and
30040 sit between the two floors.

**Archive:** copied to `/dartfs-hpc/rc/lab/C/ChaboyerB/george/isochrones/` (`archive_log.tsv`, george/README.md).
