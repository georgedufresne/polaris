# Grid_v2: DSEP4 Monte Carlo track grid (2026-12-28)

**Request.** The user: "in /dartfs-hpc/scratch/f007058/Grid_v2 is a new grid, let's run it with mc mode dsep4 ... use all
the 480 cpus and the free ones i can use and anything else u think i can use ... make sure too it makes sense ... just
pause everything else i have running atm ... mcdsep mode with dsep4".

## Design (`design_2p19.h5`, supplied; not written here)

- 524,288 rows (2^19 scrambled Sobol points, seed 20261227), one DSEP4 track each. Columns: the 21 Monte Carlo inputs,
  [Fe/H] (-4 to +0.5, piecewise uniform), [alpha/Fe] (-0.2 to +0.8), Y, mass, mc_num = 2^23 + row, Z, X, Z/X.
- **Composition:** Brian's Z/X convention: Z/X = the upstream DSEP4 `gs98getz` (solar 0.02294) at the row's own Y,
  X = (1-Y)/(1+Z/X), Z = X Z/X, no 1.121 factor (see memory note gs98getz-two-builds-w-feh).
- **Helium:** 60% Y = y_prim + dY/dZ Z; 40% enhanced by up to +0.15; capped at 0.42.
- **Mass:** 15% log-uniform on the lower main sequence; otherwise the mass whose TAMS age is a target age (0.7-20 Gyr).
  Masses run 0.20-2.25 Msun.

**Prep checks** (`code/prep.py`, all passed):
- X + Y + Z = 1 exactly; Z/X matches `gs98getz` to its print resolution.
- mc_num = 2^23 + row.
- `LMonteCarlo=.TRUE.` in all six [alpha/Fe] Monte Carlo namelists, and LBlouin20 / LHS16 / LdeBoer17 on in all three
  physics namelists.
- No negative input that DSEP4's `mread` rejects. cocoef in [-1, 1] is allowed under LBlouin20.

**Flagged edge cases:**
- 1,681 rows have Z > 0.1, beyond the OPAL tables; smoke row 5, at Z 0.104, failed at start-up.
- 26,214 rows have ALPHAE < 0.01 and 13,107 have ALPHAC < 0.005. DSEP4's `mread` switches that overshoot off.

## DSEP4 set-up

- **Binary:** `env/bin/dsep` = upstream DSEP4 4f7d881 (Brian's latest; no new commits as of 2026-12-28) plus
  `mc_grid_fixes.diff`, md5 17aacbab, built and tested 2026-12-06 (`../dsep4_upstream/README.md`). The patch:
  - negative cocoef is allowed under LBlouin20;
  - the Monte Carlo stop is at log(L_3alpha/L) = -1.9;
  - jcore and jenv are clamped.
- **Namelists:** `env/nml` = `emul_W14/testset_d4/nml`. Monte Carlo mode is on for every [alpha/Fe], and the dsepX
  physics switches are on.
- **Inputs:** everything the runs read (tables, helpers, conductive-opacity tables) is copied into `env/`, so a scratch
  purge cannot remove them mid-run.
- **Runner:** `code/run_one.sh ROW`. `mkvar.py` writes the 22-line var file. RSCLZ and RSCLX are the design's Z and X.
  SUMASS is the exact design mass. Endage is 21 Gyr.
- **Monte Carlo check:** every attempt must print `Zfinal=`. DSEP4's `mread` prints it only in Monte Carlo mode.
- **Retry ladder:** `code/worker.sh`, LADDER: `std careful_c370 careful_dsee careful_std careful_c374`.
  - Why: DSEP4 exits 0 on many numerical failures (for example, "LOG T OUT OF OPAL 95 TABLE RANGE" near core-H
    exhaustion). Each attempt is therefore classified from its log and last model:
    - `tip`: the triple-alpha 1% Monte Carlo stop at the RGB tip or at helium ignition;
    - `endage`: the age reached 20.95 Gyr;
    - `early`;
    - `none`: no track.
  - `env/nml_careful` halves ATIME(2,3,8-11), uses FCORR0 0.5 and ATIME(13) 1.01.
  - `c370` starts the pre-MS at log Teff 3.70, log L 1.6. `dsee` is the start of W's training runner.
- **Output:**
  - `tracks/<block>/m<mc>.gz` and `iso_m<mc>.gz`, with block = row // 1024;
  - `status/<block>/<row>.txt`, one line per row;
  - `logs/rows/<block>/<row>.<attempt>.log.gz`: namelists, var file, DSEP stdout and the fort.20 tail.

## Tests (2026-12-28)

- **Smoke test, 8 rows** (`logs/smoke_rows.txt`; first results in `tests/smoke_v1/`):
  - 2.2 Msun ran to helium ignition in 139 s.
  - Z 0.104 failed at start-up.
  - 0.79 Msun ([Fe/H] -2.07) and 1.10 Msun ([Fe/H] -3.86) stopped early with exit 0 near core-H exhaustion ("LOG T
    OUT OF OPAL 95", "EQRELV NON-CONV"). The W test set showed the same mode (510 of 8,000 tracks).
  - Rows 311 and 34 broke because I edited `run_one.sh` while they ran (bash reads scripts as it goes). Every job now
    runs from its own copy of `code/` (`worker.sbatch`).
- **Retry test** (`tests/retry1/results.txt`): row 18 reached the RGB tip only with the careful namelist (`c370` and
  `dsee` starts agree: tip age 4.2503 / 4.2523 Gyr, log L 3.026 / 3.024). Other starts alone did not help. The
  mass-dependent start crashes at once below 1.3 Msun.
- **Pilot** (`code/driver.sh pilot`, rows 0-511): each row runs the ladder, plus the careful probe (`PROBE=careful_c370`,
  tracks in `tests/probe/`), to decide whether every track should use the careful namelist. Results below.

## Core-overshoot ramp (2026-12-28 01:37; the run restarted with it)

**Problem.** The pilot found the ladder could not complete 17% of 0.6-1.3 Msun tracks. The failures follow core
overshoot ALPHAC (Spearman 0.51; nothing else above 0.22):

| ALPHAC | failed |
|---|---|
| < 0.05 | 0% |
| 0.05-0.10 | 8.5% |
| 0.10-0.15 | 39% |
| 0.15-0.20 | 88% |

DSEP4 applies the full ALPHAC to the tiny convective cores of low-mass stars, because upstream left the mass ramp
(`cco_param`, `main.f90:214`) commented out. The tracks then diverge near core-H exhaustion. The log shows "MIXED
REGIONS WITH OVERSHOOT [1-95]" in a 0.76 Msun star. Every earlier grid had core overshoot off: W's dsepX training
(zeroed in the code), our M15/47 Tuc DSEP4 grids (ALPHAC = 0) and Ying's.

**Fix (no DSEP4 source change).** `code/mkvar.py` writes ALPHAC = design ALPHAC x ramp to the var file:
- **Mcrit:** the critical mass for convective-core overshoot of Demarque, Woo, Kim & Yi (2005), from DSEP4's own
  `src/cco_param.f90` table (0.90-2.10 Msun over the design).
  - It is interpolated in log(Z/X) and in [alpha/Fe] (columns 0.0 / 0.3 / 0.6).
  - The table's Z/X 5.2e-3 is corrected to 5.2e-4; its row label is X 0.7688, Z 0.0004.
- **Ramp:** clip((M - Mcrit + 0.05) / 0.25, 0, 1), a linear version of cco_param's 0.05 / 0.10 / 0.15 / 0.20 staircase.

**Effect on the design:**
- 86% of rows run without core overshoot;
- 6.8% keep the full design value;
- the rest get part of it.

Both values are in the run log (`ALPHAC design ... used ...`) and in the status line (`alphac_design`,
`alphac_used`). The var file and the DSEP header hold the value used.

**Set aside.** 397 rows run before the ramp, plus 98 orphaned pilot tracks, are in `tests/overshoot_full_v0/`. These
are every pilot row and the full-run rows whose ALPHAC changes. They are being run again. 15 unaffected rows were kept.

**Output formats** (the user wants all three): `tracks/<block>/`
- `m<mc>.gz`: MESA-format history, unit 35;
- `iso_m<mc>.gz`: DSEP iso, unit 37;
- `trk_m<mc>.gz`: classic DSEP track, unit 19.

The age limit stays at 21 Gyr (user, 2026-12-28).

## Compute

Planner: `lit_fits/driver/throttle_plan.py`. While `lit_fits/driver/PAUSE_FOR_GRID2` exists:
- every other campaign array is held at 0;
- the Grid_v2 arrays may grow to physics 480 and free 32.

Deleting the flag resumes the others.

Paused on 2026-12-28 00:40 with `pause_fit.sh`: NGC5466_W8 (230 workers), M15_W8 (29) and NGC6362_W8 (12). All open
units were released and none was cut. The one 1-CPU M55A_W8 refinement on `free` (14.5 h into 20 h) was left to
finish.

**gpu_preempt.** The partition is open to all accounts, but physics has an account-wide cap of 480 CPUs (sacctmgr
GrpTRES cpu=480, all partitions), and free has 32 per user. Workers there would count against the same 480, so the
ceiling is 512 CPUs (`GPUN` default 0).
