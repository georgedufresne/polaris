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

Correction (01:54): gpu_preempt jobs under physics do count against the 480, but they start at once while `standard`
waits on Priority, so the driver keeps 480 gpu_preempt tasks queued (`GPUN=480`). Running now: about 335 on standard,
141 on gpu_preempt and 31 on free, all at about 4 rows per CPU-hour.

## Run checks

### 2026-12-28 03:30 (2 h after the restart)

**Rate.** 2,032 rows in the last hour (fp 1,356, fg 569, ff 134). About 0.2 CPU-h per row. At this rate the 520k rows
left take about **10.5 days**, not the 5–6 days first estimated.

**Monte Carlo.** The var file was read on the kept attempt of every row except 83 and 193 (see the clean_work bug
below).

**Completion by mass** (rows since the ramp):

| Mass (Msun) | Complete |
|---|---|
| 0.2–0.6 | 100% |
| 0.6–0.8 | 98.7% |
| 0.8–1.0 | 93.7% |
| 1.0–1.2 | 93.9% |
| 1.2–1.6 | 92.0% |
| 1.6–2.3 | 96.3% |

**Rows that end early (about 4.5%).** None stop at the turn-off. All stop on the upper RGB: log L 2.2–3.4, He core
0.29–0.48 Msun, many close to the tip. The track up to that point is saved. Failure modes among the 156 early rows:

| DSEP message | Rows | Where |
|---|---|---|
| EQRELV NON-CONV (NaN) | 86 | envelope at log T 6.0, log P 10.2–10.3; log Teff 3.34–3.40 (2200–2500 K) |
| LOG T OUT OF OPAL 95 TABLE RANGE (log T 8.78–8.80) | 38 | mostly metal-poor giants |
| 3. ATM P INTERP FAILED | 15 | Teff about 2760 K, log g 0.8–0.9 (below the surface-table edge) |
| CORRECTIONS EXCEEDED TOLERANCES | 8 | |
| other | 9 | |

They come from the corners of the design. Compared with all rows, the failing rows have:
- a lower mixing length (median 1.13 against 1.66);
- higher Y (0.34 against 0.27);
- higher [Fe/H] (median −0.20 against −1.40);
- the grey/Eddington boundary condition more often (SBC 0 rows: 5.4% fail; SBC 5 rows: 3.0%).

These giants are extremely cool, which is what drives the table edges.

The retry ladder rescues some RGB failures (43 so far) but not most. Rows that still end early cost about 34 CPU-min
each, 12% of the CPU. No DSEP4 source has been changed for this.

**Bug fixed: clean_work.py deleted live attempts.** Its 60-minute-idle rule removed the finished attempts of rows
whose retry ladder ran longer than an hour. Rows 83 and 193 lost their kept track and log, so their status showed
lines=0 and mc_read=0. These sweeps ran under the old rule: 03:02 (527 entries) and 03:40 (91).

Fix: a row's entries are kept while it has no status file and its claim's owner job is still in the queue. The new
`code/check_tracks.py [--requeue]` verifies that every finished row has its three files, lines > 0 and mc_read = 1.
With `--requeue` it moves a bad status file to `status_bad/` and releases the claim, so the sweep pass redoes the row.
Rows 83 and 193 were requeued this way.

**Driver change: resubmit before the slots go idle.** Each array has as many tasks as slots, and the driver used to
resubmit only after the whole array had left the queue. Once every task of an array had started, a slot freed by a
finished worker stayed empty until the array's slowest task ended.

Now the driver submits the next array as soon as the current one has no pending task, at most once per name per
20 min. The planner splits the budget across arrays of the same name.

**Two worker issues left as they are:**
- The first gpu_preempt workers (started 01:42) still have the MINLEFT=1.5 bug. Their time check prints "unary
  operator expected" on every loop pass. They keep working and are killed at their 8 h limit (about 09:42). The hourly
  `--release` frees their claims.
- The status line repeated the `alphac_*` fields once per attempt. This is fixed for new workers. Parsing takes the
  last copy, so the old lines read correctly.

### 2026-12-28 04:40–07:30 (hourly)

**Rate.** It eased from 2,030 to 1,790 rows per hour as the slowest rows (3–4 h retry ladders) began to finish. At
about 1,800 rows/h the remaining 513k rows take about **12 days** (to about 9 January).

Workers are not idle. Gaps between rows are 2.4% of wall time, and each worker is busy about 97% of the time. The gaps
are longer on the gpu_preempt nodes (about 40 s against about 10 s elsewhere).

**Tracks.** At 07:30, 11,029 rows had a status and every finished row passed `check_tracks.py`. Monte Carlo was read
on every kept attempt in the last hours. Output is 19 GB so far, about 1.8 MB per row, so about 1 TB in all.

**Pre-fix casualties.** Rows 609, 1637 and 157 were requeued; their files were deleted by the old-rule sweeps at 03:02
and 03:40. For row 157, the std attempt ended at 02:39, 61 min before the 03:40 sweep. No new bad rows appeared after
05:40.

**Early ends.** The rate settled at about 6%: 591 of 10,929 rows since the restart. All of them stop on the upper RGB,
none before it. In the last hours they took about 18% of the CPU.

What the two late ladder variants buy, after std has stopped early past the ZAMS:

| | Rows |
|---|---|
| Rescued by careful_c370 | 47 |
| Rescued by careful_dsee | 18 |
| Rescued by careful_std | 7 |
| Rescued by careful_c374 | 6 |
| Still early | 260 |

Their attempts on rows that still end early cost 4.7% of the CPU. The ladder is unchanged pending the user's decision.

**Driver rule working.** At 06:10 it submitted the next free array (lgrid2_ff 11548236, held) once the old one had no
pending task left.
