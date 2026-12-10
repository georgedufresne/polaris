# NGC 6791 sCMD fits of the REAL Gaia data: OG, DSEP3 physics on ("New") and W v1.4 ("W14feh") (2026-12-10)

## Why

The audit of 2026-12-10 found that every NGC 6791 pipeline after the paper reads the DSEP mock CMD as its observed
stars. Those pipelines are `scmd_noco_pipeline`, `scmd_emul_pipeline`, `scmd_W14_pipeline`, `scmd_W14feh_pipeline` and
the 2026-05-08 "OG" run in `/dartfs-hpc/rc/lab/C/ChaboyerB/2d_ks/`.

The mock is `~/NGC6791_referee_isochrones_sCMDs/chaboyer_DM13.280_EBV0.200_age8.3Gyr_001.csv`: input 8.3 Gyr, DM 13.28,
E(B-V) 0.20, from the paper's mock-recovery test. They inherited it from the 8 May referee-test scripts
(`~/*_test.py`, `~/2d_ks_comparison_grid_chaboyer_kde.py`). So `../scmd_6way_comparison.txt` compares mock-recovery
results.

The paper's own fit is real data:
- `~/combined_2d_ks_results_20251230_000335.csv`: 9951 sets, `n_observed` 1182, which is the real sample in
  16.25 < G < 18;
- the mock has 1180 stars.

The user asked (2026-12-10) for real-data fits with DSEP3 physics on and with W.

## What changes

**Only the observed CMD.** The scripts in `noco/`, `W14feh/` and `OG/` are copies of `../scmd_W14feh_pipeline`'s
three stage scripts plus its merge and prefilter, changed only in paths:
- the observed file becomes `inputs/cleaned_ngc6791_no_blue_stragglers.csv` (the real Gaia sample, md5 24593f9f..., the
  paper's file);
- the inputs are read from md5-checked copies in `inputs/` (see `inputs/MD5SUMS`): completeness, red/blue scatter, the
  bolometric-correction table `fehm300.UBVRIplus` (the table every NGC 6791 leg used; see the W14feh README), and the
  paper's bootstrap null;
- the isochrones: `../Isochrones_noco`, `../Isochrones_W14feh`, or scratch copies of the OG sets in `OG/isochrones/`
  (from `/dartfs-hpc/rc/lab/C/ChaboyerB/Isochrones_Only_July_10`);
- the outputs: `<leg>/{sCMD,OUTPUT_KDE,2d_ks,plots,analysis}`.

`scmd_noco_pipeline` and `scmd_W14feh_pipeline` differ only in paths (checked with diff), so one code base serves both
legs. In the sCMD stage the observed file only sets the per-magnitude star quotas (`quota_sample_stars`). In the KDE and
2D-KS stages it is the reference CMD.

The KS cut stays at **0.0468**: 3 sigma of the paper's bootstrap null (`~/Bootstrap/bootstrap_2d_ks_results.csv`, mean
0.0268, sd 0.0067). That is the real-data null, and the mock comparisons used it as well.

**Legs and run lists:**
- `noco`: 663 KTTAU 0/5 sets (`noco_runs.txt` = `../scmd_W14feh_pipeline/runs_noco_k05.txt`);
- `W14feh`: 668 sets (`W14feh_runs.txt`);
- `OG`: the 661 sets common to both legs and the paper run (`OG_runs.txt`), OG isochrones refitted with this same
  code. New - OG and W14feh - OG are then same-code comparisons. OG minus the paper's 2025-12-30 run on the same sets
  checks whether the post-paper code refactor (`~/*_test.py`: caching, debug output) changes anything.
  - Why the full 661: a one-age smoke test (set 20001, 8.4 Gyr) could not settle it. The KDE stage keeps about 4 cells per
    age; the one cell shared with the paper matched within noise (KS -0.003), but the best cell at that age was KS 0.044
    now vs 0.062 in the paper.

**Logs.** The scripts print about 1 MB per age, so each task writes its Python output to `logs/py_<leg>_<run>.log`,
gzipped at the end. The Slurm `.out` keeps the start/done lines and a traceback count.

## Run

- smoke test: `sbatch --account=free --array=0-2 --export=ALL,RUNLIST=smoke_runs.txt,AGES=8.4 run_leg.batch`
- full run: `setsid nohup krenew -K 30 -- bash run.sh > run.out 2>&1 < /dev/null &`, then follow `run.log`.

The driver steps:
1. one physics array (noco + W14feh + OG sets 231-661, throttle 240 minus my other physics jobs) and one free array
   (OG sets 1-230, <= 32 CPUs);
2. completeness (81 ages per run), with one retry for incomplete runs;
3. merge and prefilter per leg;
4. `compare_real.py` -> `comparison_real.txt`.

## Known gaps

- **7 noco sets have no isochrones: 20004, 20006-20011.** `Isochrones_noco/<run>/isos/isochrones_example.txt` are
  symlinks into `audit_ngc6791/pyeep_work/isos/noco<run>/`. The scratch purge of 2026-12-01 deleted these 7 files,
  along with their DSEP3 tracks and EEPs (`extracted/`, `mesa/`, `eeps/`). Rebuilding them would mean rerunning
  DSEP3, so the New leg has 656 sets and those 7 tasks fail quickly with 81 tracebacks each. The New-vs-OG pairs
  lose them, about 1% of the sets.
- **Isochrone timestamps refreshed.** On 2026-12-10 16:24 the other 656 noco isochrone files (dated Oct 9) were
  `touch`ed so the purge does not take them during the run. Their contents are unchanged. The original mtimes
  are in `logs/noco_iso_mtimes_before_touch.txt`. The W14feh files date from 2026-11-22 and were left alone; their
  original mtimes are in `logs/W14feh_iso_mtimes_before_touch.txt`.

## Result

(filled in when the driver finishes)
