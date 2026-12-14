# lit_fits: literature-prior refits, statistics, M30/M55/M15-W diagnosis and the LaTeX summary (started 2026-12-11)

Follows `../audit/` (what is wrong) and `../lit_boxes/` (literature distance/reddening boxes and literature ages). The user
asked for three things:
- run the fits with the new, literature-based search;
- make sure the statistics are right;
- find out why M30, M55 and M15 (W) fail.

They also asked for a LaTeX/PDF summary, built so that everything keeps running if they disconnect.

**Driver** `driver/run_campaign.sh` (logout-proof; started with
`setsid nohup krenew -K 30 -- bash run_campaign.sh > driver.out 2>&1 < /dev/null &` in `driver/`). Progress is in
`driver/driver.log`, CPU throttling in `driver/throttle.log`, and `DRIVER_DONE` appears at the end.

It runs two strands:
- **Agents** (headless Opus, at most 2 at once over all drivers):
  - `STAT` writes `STATS.md`, `posterior_lit.py`, `collect_results.py`, `mock_check.py` and the injection-recovery mocks in `mock/`;
  - `STATCHECK` gives an independent review (`STATCHECK.md`);
  - `STATFIX` applies the review (`STATFIX.md`, `STATS_FINAL.json`);
  - `WHY` diagnoses M30/M55/M15-W (`WHY.md`, `why/`);
  - `WRITE1` writes `writeup/summary_v1.pdf`;
  - after the refits, `WRITE2` writes `writeup/summary.pdf`.
- **Slurm refits**, one change each versus production: the (mu, E) grid becomes the production grid together with the
  ±4σ literature rectangle (`make_lit_setups.py`). Setups are in `fits/<FIT>/`, results in `fits/<FIT>_refined/`.
  - Order: NGC4147_W, then the mocks, then NGC4147_yingiso, M30_yingiso, M55_yingiso, NGC5053_W, NGC5466_W, M55A_W, M30_W, M55_W.
  - M55A_W uses W isochrones of the production M55 sets with [alpha/Fe] + 0.2, i.e. Table 4's N(0.40, 0.10) prior
    (`make_m55a_var.py`; the generator is `driver/gen_m55a.batch`). The isochrones go to
    `/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m55aw1000`.
  - The Ying-iso fits use his Zenodo isochrones converted by `../tests/convert_ying_iso.py` into `../iso_ying/<CL>`.
  - NGC 6362, 47 Tuc and M15 are not refitted: their prior posteriors on the existing grids are not truncated.
  - Nothing for NGC 6791.
- **CPU caps.** 240 physics and 32 free CPUs, counted over all of the user's jobs. Arrays are submitted held, and a
  daemon releases them and raises `ArrayTaskThrottle` only to the CPUs that are free. It never does so while another
  job of the user on that account still has tasks pending. Grid and refinement workers are resubmitted until nothing
  is left (the workers stop after 23 h).
- Other files: `lit_statistics.py` is `../ying8_statistics.py` plus the environment variable `LIT_VAR` (alternative
  var files); `CONTEXT.md` is the agents' brief.

**Stop:** `touch driver/STOP`, kill the PIDs in `driver/driver.pid` and its children, then `scancel -u f007058 -n <l* job names>`.

**2026-12-14 additions.** (a) Real DSEP4 Monte Carlo builds (`../d4mc/`) and their refits (`fits/<CL>_D4`). (b) The second
mock set (`mock2/`, MOCK2 agent). (c) Ying-iso refits of NGC 5053/5466. (d) The hypothesis tests (`hypo/`):
- the HYPO1 agent runs the login-node tests T2/T3/T7 and writes Slurm job specs for T1/T5/T6/T8 in `hypo/jobs/`;
- the driver runs those specs with `hypo_jobs` (`driver/hypo_helper.py`) at every queue checkpoint;
- test 4 is DSEP4 tracks of 5 M30 sets with Ying's build differences (`d4var`);
- the HYPO2 agent analyses everything into `hypo/HYPOTHESES.md`.

**CPU daemon.** The driver's built-in `throttle_daemon` deadlocks when two campaign arrays on one account are pending.
It was stopped on 2026-12-14 and replaced by the standalone `driver/throttle_daemon.sh` + `driver/throttle_plan.py`,
which hand out a submission-order budget under the caps. Before restarting `run_campaign.sh`, remove its
`throttle_daemon &` start, or the two daemons will fight.
