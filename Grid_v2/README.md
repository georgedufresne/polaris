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

## Emulator check: W ext + age head v8 (2026-12-28, `tests/emu_compare/`)

The user asked to compare tracks with the W8 emulator's ages, using rows close to the defaults in triple-alpha and core
overshoot. Script: `compare_w8.py`. Outputs: `compare_w8.txt`, `compare_w8_tracks.png`, `compare_w8_summary.png`,
`compare_w8_heenh.png`, `compare_w8_stop.png`.

**Row choice** (from the 15,944 tip tracks finished before 13:11, `--before`, so a re-run picks the same rows):
- triple-alpha within 0.03 of 1;
- core overshoot off (`alphac_used` = 0), since W's grid has none;
- high-T opacity within 0.01 of 1 (dead in W's grid);
- mass 0.7–1.4 Msun;
- standard helium (`delta_Y` = 0).

Then, in each of four [Fe/H] bins, the 10 rows closest to W's default physics: 40 tracks.

**Feeding W.** [Fe/H]_W = getz_old⁻¹(Z / 1.121) at the row's [α/Fe], and Y = the row's Y. This gives the same X, Y and
Z as the track.

**Ages** are compared at the pyeep 1.4 primary EEPs, found directly in each history: Xc/Xc_ZAMS = 0.5 and 0.01, TAMS,
log(L_He/L) = −4 and −2 (the tip).

| Point | W8 − DSEP4 median | 5–95% | Max \|d\| |
|---|---|---|---|
| Xc 0.5 (EEP 296) | +0.95% | +0.05 to +2.09 | 2.31 |
| Xc 0.01 (370) | +0.60% | −0.76 to +1.72 | 1.92 |
| TAMS (454) | +0.49% | −0.90 to +1.49 | 1.56 |
| log(L_He/L) = −4 (1017) | +0.51% | −0.59 to +1.41 | 1.63 |
| tip, −2 (1055) | +0.52% | −0.61 to +1.48 | 1.64 |

The HR diagrams overlay to within the line width. The one visible offset is a slightly hotter W lower RGB on
metal-rich row 1059.

W runs about 0.5% older, which is 0.06 Gyr at 12 Gyr. That fits the training-grid code (dsepX) differing from DSEP4.
Part of the +0.9% at Xc 0.5 comes from my ZAMS definition (first model with L_H/L ≥ 0.99).

**Helium-enhanced rows are outside W's training grid.** W's grid has only Y = y_prim + dY/dZ·Z, while Grid_v2 has
`delta_Y` > 0 on 40% of rows. On four such rows W's HR track is still close, but its age head fails:

| Row | delta_Y | W8 vs DSEP4 |
|---|---|---|
| 2127 | 0.047 | tip +3.5% |
| 6645 | 0.085 | TAMS 0.12 Gyr against 3.39 |
| 7579 | 0.086 | ages of 0 |
| 18755 | 0.050 | Y 0.42 at [Fe/H] +0.43, where dY/dZ·Z is large: within 0.6% |

This is a limit of the emulator, not a problem with the tracks. These rows are new territory for any emulator trained
on Grid_v2.

**Where the tracks stop** (every 10th tip track, n = 1,595). Our binary stops at log(L_3α/L) = −1.9 (1.26%):
`mc_grid_fixes.diff`, main.f90. Upstream stops at 1% (−2.0). The change lets every giant pass pyeep's tip EEP 1055 at
−2.
- Final log(L_He/L): median −1.892 (5–95%: −1.917 to −1.831).
- The last model comes a median of 1.6 kyr after the −2 crossing (95%: 3.2 kyr). The luminosity gained in that time is
  a median 0.03 mdex (maximum 0.84 mdex), so the tracks end at the RGB-tip luminosity.
- Final He core: median 0.476 Msun (5–95%: 0.423 to 0.505).

**EOS by mass (not a bug).** The classic track header reads "EOS = SAH+DH" for most tracks. The DSEP Monte Carlo
runner (`env/run/subsrunmc.sh` getphysnml) picks the physics namelist by mass:

| Mass (Msun) | Namelist | EOS |
|---|---|---|
| < 0.691 | phys1.low | FreeEOS |
| 0.691–1.5 | phys1medm | Saha + Debye-Hückel |
| ≥ 1.5 | physhighm | Saha + Debye-Hückel |

This is the same scheme as W's training runner and our earlier DSEP grids. It is the 0.69/0.70 Msun seam found in the
M30 work.

## FreeEOS rows: 3 h timeout × 5 retries → one 7 h attempt (2026-12-28 13:40)

**Problem.** The finish rate fell from about 2,030 to 1,550 rows/h over the day. Individual runs did not slow down (the
median standard run stayed at about 500 s). Instead, about 111 workers (22% of the CPUs) had been on the same row for
4–12 h. All were 0.57–0.69 Msun.

**Cause.**
- DSEP uses FreeEOS below 0.691 Msun (`subsrunmc.sh` getphysnml), at about 1.5 s per model against 0.07–0.08 s for
  Saha+DH, about 20× slower.
- Low-mass rows that stay on the MS need few models and finish in about 20 min.
- The 7,310 FreeEOS rows that leave the MS within 21 Gyr (`env/freeeos_rows.txt`: M < 0.691, not lower_ms,
  Z ≤ 0.08; 1.4% of the design) need 5k–12k models, i.e. 2–6 h.
- Each attempt hit the 3 h timeout and the ladder moved to the next variant, which was slower still (halved steps).
  So a row burned up to 15 h and still ended truncated.

**Fix** (worker.sh, status.py; no physics or DSEP change):
- A FreeEOS row gets one attempt with a 7 h timeout (`FE_TIMEOUT_H`, about 17k models). A worker claims one only with
  at least 7.5 h left: an 8 h gpu_preempt worker as its first row, a 24 h worker in its first 16.5 h.
- Any attempt that times out ends the ladder (status `attempts=...:timeout`). No new attempt starts unless a full
  timeout still fits before the job's deadline.
- All 7,020 FreeEOS rows without a status were pre-claimed as `reserved_freeeos`, so old-code workers skip them:
  - new workers take one over with an atomic `mkdir claims/<blk>/<row>/take`;
  - reserved rows behind the frontier go first;
  - `status.py --release` and a requeued worker put FreeEOS claims back to reserved instead of freeing them.
- The 163 old-code tasks that held FreeEOS rows were cancelled (list: `logs/fe_busy_old.txt`) and their rows reserved.
  The first new workers took them within minutes.
- When claiming a row, a worker first deletes leftovers of a cancelled earlier run (work/att_, run_, r<row>_).

**Cost.** About 7,310 rows × about 3–5 h = 25–35k CPU-h, roughly 2–3 extra days at 512 CPUs.

**Ways to cut it (the user's decision, not done):**
- use the Saha+DH namelist (phys1medm) for these rows, which changes physics against W's training grid and the DSEP
  convention;
- use a faster FreeEOS option (IEOS).

## Run check 2026-12-28 21:00: cut retry ladders, hyperthreaded gpu nodes

**Progress.** 32,238 of 524,288 rows had a status at 20:25 (6.15%). The rate was 1,510–1,800 rows/h per hour since
13:30 (1,720 in the last hour). End reasons: tip 77%, 21 Gyr 15%, early 6%, none 0.2%, Z > 0.08 skipped 0.8%.

**65 rows with no track and 96 early rows without retries (fixed, requeued).**
- About 8% of rows crash with SIGSEGV within 5 s of starting the std attempt, before the first model. These are mostly
  metal-poor rows above 1.2 Msun (23–35% of them) and below 0.6 Msun (12%). This is the metal-poor pre-MS start-up crash
  that the jcore/jenv clamp in `mc_grid_fixes.diff` only partly fixed. The careful_c370 seed (log Teff 3.70, log L 1.6)
  rescues almost all of them, at a cost of about 5 s per row. 2,540 kept tracks are careful_c370 for this reason.
- The 13:46 worker change also stopped the ladder when less than a full timeout plus 10 min was left before the job's
  deadline, and then wrote the status. An 8 h gpu_preempt worker spends its last 1 h 40 min of claiming in that state.
  Between 18:30 and 20:10, 65 std crashes on old gpu workers (l40sx4, turing01, centurion07) got no retry and ended
  `end=none`, which also shows as `mc_read=0`. Another 96 rows ended `early` with 1–4 attempts.
- **Fix** (worker.sh 21:05; old copy `scratchpad/worker.sh.bak_2110`): a retry that does not fit a full timeout runs
  with the time left minus 10 min. If there is less than 5 min left, or that shortened attempt times out, the row is
  handed back without a status: the claim is removed, and a FreeEOS row goes back to `reserved_freeeos`. The new logic
  passed a mock test (plenty of time, shortened retry, shortened retry timing out, no time, FreeEOS hand-back).
- **Requeued:** all 161 rows whose ladder was cut short without a timeout. Their status files moved to
  `status_bad/<blk>/<row>.cut.txt`; the list is `logs/requeued_cut_ladder_2026-12-28.txt`. Rows behind the frontier are
  redone when the workers wrap round to row 0. Gpu workers started before 21:05 keep the old rule until they end
  (within 8 h): run the same scan again after that.

**Hyperthreaded gpu nodes (fixed).** On a02, gv01, p02–p04 and turing01 (2 threads per core), Slurm gives a 1-CPU
task a whole core, which counts as 2 CPUs against the 480-CPU physics cap. At 21:00, 46 of 94 gpu tasks were on those
nodes, leaving about 46 CPUs (10% of the cap) idle, because DSEP is single-threaded. The pending tasks of array
11547829 now exclude those nodes (`scontrol update ExcNodeList`), and driver.sh passes `--exclude=$GPU_EXCLUDE` for
new gpu arrays. The driver was restarted at 21:07 (pid 2566006; old copy `scratchpad/driver.sh.bak_2115`).

**Old "syntax error" lines** in the health report come from the 01:42 gpu workers (MINLEFT=1.5 bash bug, fixed 03:38).
They are not current.

**Note:** status.py labelled its projection "days" but printed hours (fixed 21:15). 120,405 CPU-h at 512 CPUs is 235 h, about
10 days.

## Check 2026-12-29 01:15: example tracks, FreeEOS share, more cut ladders

**100 example tracks** (`tests/example_tracks/plot_100_tracks.py` -> `example_tracks_100.png`, table
`example_tracks_100.txt`). It draws a random sample (seed 20261229) of rows finished before 2026-12-29 00:00, from the
ZAMS (L_H/L >= 0.99) to the last model, in three panels: HR diagram coloured by mass (six bins), HR diagram coloured by
[Fe/H], and log L against age. Markers show how each track ended. Rows whose ladder was cut short are skipped. The
sample has 81 tip, 13 at 21 Gyr and 6 early; M 0.25–1.73; [Fe/H] −3.99 to +0.50; 42 helium-enhanced.

**Rate drop is the FreeEOS rows.** About 994 rows/h in the hour to 01:00, against 1,720 before. At 01:15, 182 of 472
live workers (39%) were on FreeEOS rows: every new worker with 7.5 h left takes one first. 350 of the 7,310 have a status:
median 2.4 h each, no timeouts so far. Hand-backs: 0. The FreeEOS cost (about 21k CPU-h still to go) is being paid up
front over roughly 5 days; the total, and the finish around 2027-01-08 to 01-10, are unchanged.

**More cut ladders.** Gpu workers started before the 21:05 fix kept the old rule. 66 more rows (early/none, fewer than 5
attempts, no timeout), written between 21:06 and 01:15, were requeued and appended to
`logs/requeued_cut_ladder_2026-12-28.txt`. The last 81 old workers end by about 05:00: run the same scan once more after
that.

## Check 2026-12-29 13:30: rate back up, 144 more cut ladders, redo list, s24 rm failures

**Progress.** 54,886 rows with a status (10.5%) at 13:50; 1,560 rows/h in the last hour, 1,520/h over 6 h, 1,440/h over
12 h. Highest row 55,468. Queue: 480 standard (physics) + 32 free running; gpu tasks pending (the cap is filled by
standard). FreeEOS rows: 678 of 7,310 done, about 28/h (median 2.8 h, 15 timeouts at 7 h; ends 484 tip, 160 endage,
34 early), so they run out in about 10 days, before the rest. Projected finish about 2027-01-10 to 01-11 (later than
the 01-08 to 01-10 estimated at 01:15). Disk: about 1.86 GB of tracks per block of 1,024 rows, about 0.95 TB for the full
grid; scratch had 18 TB free.

**Integrity.** `check_tracks.py`: 54,607 finished rows, 0 bad. It now reads blocks in 32 threads with one listdir per
block (58 s; the serial version passed 15 min). No orphaned claims (501 held by live jobs, 6,520 reserved FreeEOS).

**144 more cut ladders** (early/none, fewer than 5 attempts, no timeout, not FreeEOS), all from workers started before
the 21:05 fix, the last written 11:36. 71 of them are `std:none` (start-up SIGSEGV, then no retry). Requeued and
appended to `logs/requeued_cut_ladder_2026-12-28.txt` (statuses in `status_bad/<blk>/<row>.cut.txt`). Of the 227 rows
requeued earlier, 208 are redone. Eleven old-code workers are still running (started 20:12–21:05 on 12-28; they end by
about 21:05 12-29): **run the scan once more after that.**

**Redo list.** The requeued rows sit far below the frontier (rows 1,281–39,966; frontier 55k), so workers would reach
them only in the final sweep. `env/redo_rows.txt` lists the 161 requeued rows not yet redone; worker.sh's `rowseq` now
reads it first, so every 2^k design prefix fills in now. Rows with a status are skipped, so the list can stay.

**Kerberos (auks) failures at job start (fixed 14:47).** At job start the Slurm auks plugin fetches the user's Kerberos
ticket from the auks server. It sometimes fails ("Auks API request failed : auks api : reply processing failed"): 362
of 2,265 worker logs, on at least 10 nodes (l40sx4 117, s24 76, adanova01 51, s28 25, turing01 23, s02 22, ...),
clustered in the hours when many tasks started together (107 in the 01:00 hour of 12-28). The server's own credential is
fine (renewed 11:59 12-29, renewable to 2027-01-27), so the failures look like the server dropping requests under load.
A job without a ticket cannot read home. Nothing in the workers needs home (HOME is set to scratch), except `rm`: the
workers inherit the PATH of the shell that started driver.sh, whose first entry is an rm stand-in in home. Where home is
unreadable, bash skips it and uses /usr/bin/rm; on nodes where home could still be stat'ed (51 logs), exec failed with
"Permission denied" (worker.sh lines 89, 97, 151). Effect: work files left behind (clean_work.py removes them); no claim
release was hit and no claims are orphaned; tracks are normal (s24: 3,376 rows, 78% tip, 15% endage, 6% early).
A job cannot fetch the ticket itself (`auks -g` needs a ticket to authenticate: "reply seems corrupted" without one).
Fix: worker.sh now checks at start that home is readable (`ls` plus a 1-byte read of ~/.bashrc); if not, it requeues
itself (`scontrol requeue`, after a random 0-60 s wait) so auks tries again at the next start, up to KRB_REQUEUE_MAX = 4
restarts (SLURM_RESTART_COUNT; MaxBatchRequeue is 5), then runs without a ticket as before. Mock-tested (readable,
no ticket, 4 restarts, outside Slurm). Takes effect for every task that starts after 14:47 (worker.sh is copied at task
start; the 480 queued standard tasks keep their old worker.sbatch, which needs no change). Workers already running
without a ticket keep going.

## 2026-12-30: input outage (scratch purge), 376k rows written off; fixed 17:49, redo pass

**What happened.** The physics namelists (env/nml, env/nml_careful) still named the opacity tables under
`/dartfs-hpc/scratch/f007058/M15/dsep4/env/DSEPmisc/` (copied there 2026-11-18), although Grid_v2/env/DSEPmisc had its
own copy (2026-12-28) and run_one.sh used it for everything else. The 45-day scratch purge emptied the M15 tree from
2026-12-29 16:03 on (gradually; the last folders emptied about 12:56 12-30). Every run that needed a deleted file STOPped
at once ("READ_OPAL_DUMP: dumpfile not found ... OPAL_GS98.bin") or aborted later, and each worker went through its
5-attempt ladder in about a minute and wrote the row off: 376,255 rows with end=none kept=none mc_read=0 (rows
37,319–448,122, 4,639 FreeEOS) in 26 h, instead of about 1,550 good rows per hour. No finished track was lost.

**Fix (17:49 12-30).** The 40 namelists now name `Grid_v2/env/DSEPmisc` (backup of the old ones:
scratchpad nml_bak_1750). All 63 named files exist there. Two finished rows (21438, 22818) rerun with the new namelists
give byte-identical tracks in all three formats, so the copy matches the purged files. Since 17:52 rows end as before
(first check: 119 tip, 7 endage, 9 none from runs started before the fix).

**Rows finished during the outage.** 10,535 rows ended tip/endage/early between 12-29 16:00 and 12-30 17:55. Their kept
attempts' DSEP logs have no "not found"/"cannot open" message, and their message mix matches 600 rows from the day
before, so the complete tracks (tip, endage) stand. The 830 that ended early were requeued
(`logs/requeued_outage_early_2026-12-30.txt`, statuses in `status_bad/<blk>/<row>.outage_early.txt`): their retries had
failed for the missing files (FreeEOS rows ended early 19.9% of the time in the outage, 5.0% before), so a retry might have
completed them.

**Redo pass (worker.sh 18:19).** `env/redo_range.txt` = "37319 448122 OUT_LO OUT_HI" (status written 12-29 16:00 –
12-30 17:55). Workers started after 18:19 redo those rows first, in design order from row 37,319 with their own frontier
(`progress2/`), so every 2^k prefix fills in before the rows above 448,122: the first worker to reach such a row moves its
status to `status_bad/<blk>/<row>.outage.txt` (a rename: only one worker can), frees the old claim (FreeEOS rows go back
to reserved) and runs it. Mock-tested (in/out of the window, finished rows, FreeEOS, two workers racing). Workers started
earlier keep filling rows above 448,122. Missed claims are released hourly by status.py --release.

**Safeguards (worker.sh 18:16).** `inputs_ok` checks every file the namelists name, the binary, design, columns, the
DSEPmisc folders and the python. A worker checks before its first row and whenever a row leaves no track on any attempt;
if anything is missing it hands the row back and waits, rechecking every 15 min (`logs/input_missing.log`), instead of
writing rows off. Three rows in a row with no track while the inputs are present: the worker hands the third back and stops
(`logs/worker_halts.log`). Mock-tested.

**Progress after the outage.** About 71,400 rows complete or skipped (13.6%) at 18:30; about 452,900 to go at about 1,550/h,
so the finish moves to about 2027-01-12. The health report's "rows with status" counted the written-off rows; use its
end counts (tip/endage/early) until the redo pass has moved them.

**Purge dates.** Grid_v2 was created 2026-12-28 (purge about 02-11). The python (envs/fidanka-env) was restored 12-17
(about 01-31). dsep4_upstream (source and builds, 12-06) goes about 01-20; the grid runs its own copy of the binary
(env/bin), and the patch is env/bin/mc_grid_fixes.diff.

**Minor, older.** 15 of 37,814 rows before the outage had an attempt that ran > 10 min yet left no track, and their attempt
logs were sometimes gone ("grep: work/run_<row>.<v>.txt: No such file"). Probably clean_work.py removing a live
attempt's files; not yet traced.

## Check 2026-12-31 00:00: redo pass running, two small fixes

**Redo pass.** 359 workers on it; frontier at row 60,215 (from 37,319). Rows 37,319–60,215 have no written-off status left:
17,615 tip, 3,462 endage, 1,295 early, 171 skipped_z (most were finished before the outage; 1,475 rewritten since the fix).
1,710 outage statuses moved to status_bad/ so far. `logs/input_missing.log` and `logs/worker_halts.log` do not exist (no
input wait, no halt). All 480 physics CPUs (169 standard + 311 gpu_preempt) and 32 free CPUs busy.

**status.py / health.py crashed (fixed).** The redo pass renames status files while the hourly scans read them; the 23:49
status and 23:50 health runs died on FileNotFoundError, so no claim release that hour. Both now skip a file that vanishes.

**Kerberos check too weak (fixed).** 158 of 769 worker logs touched since 12-30 18:00 have an auks failure. None requeued:
in most the home check passed and nothing failed. But 3 workers on centurion06 (started 12-30 12:33, "krb5 cred : unable to
read credential cache") could list home and read .bashrc yet not run the rm in ~/.claude (mode 700): rm Permission denied,
leaving work files and claims (tracks unaffected). The check now also runs that rm (`rm -f work/.krbcheck_<job>`, called by
bash directly; `timeout rm` would fall through to /usr/bin/rm). Mock-tested: rm exec fails → requeue; normal; 4 restarts;
outside Slurm.

## Check 2027-01-01 19:00: 26% done, Kerberos loss mid-job on three gpu nodes

**Progress (health 18:53).** 137,397 rows complete or skipped (26.2%): 105,527 tip, 20,896 endage, 7,469 early, 3,505
skipped_z. Every kept attempt read its Monte Carlo var file. 1,564 rows in the last hour, about 1,350/h averaged since 12-30
18:10; about 386,900 to go, so the finish is about 2027-01-12/13. Redo pass: frontier row 119,744, 60,574 outage statuses
redone so far, 317,348 still to redo. No input waits or halts. All 480 physics + 32 free CPUs busy.

**Kerberos.** In the last 600 worker logs auks failed only on gpu nodes (centurion06/07/08/09, l40sx4). On centurion06,
centurion08 and l40sx4, 129 workers (about 45% of theirs) lost home access late in the job, after the start check had passed
(the auks line is mid-log in 58 of them: renewal failed): the rm in ~/.claude then fails with Permission denied, leaving work
files and claims (tracks and statuses fine). worker.sh now checks before claiming rows (at most once a minute) that rm still
runs, and stops if not, so the CPUs go to a fresh job with a new ticket. Mock-tested.

## 2027-01-02: retry ladder cut to three attempts

User: "drop attempts 4 and 5, but keep 1, 2 & 3". LADDER = std, careful_c370, careful_dsee. In a sample of 24,363 finished
rows (24 random blocks below row 119k) 85.5% finished on the first attempt, 7.5% needed 2, 1% needed 3-4 and 6% ran all five
(96% of those still ended early). Retries took 30% of all CPU; attempts 4 and 5 (careful_std, careful_c374) took 8% and gave
the complete track for 87 rows (0.36%). Rows from now on therefore have at most three attempts; statuses written before keep
their five. Workers run from a per-job copy of code/, so jobs already running keep the old ladder until they end (<= 24 h).

Physics check the same day: the var file is read after the namelists (DSEP4 parmin.f90 214-252), so its values replace the
defaults; the iso header, written only with Monte Carlo on, holds the values in memory and matched the design for row
120647; each multiplier is applied in the source (alex2, opal95, engeb/rates, neut, condopac/mainopac, setup_grsett, oversh).
