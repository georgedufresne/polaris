#!/usr/bin/env python3
"""Prompts of the lit_fits campaign agents (prompts/*.txt): STAT (statistics: model, estimator, posterior_lit.py,
collect_results.py, validation, injection-recovery mock setups), STATCHECK (independent review), STATFIX (fixes ->
STATS_FINAL), WHY (M30/M55/M15-W diagnosis), WRITE1 (LaTeX summary v1 + PDF), WRITE2 (final LaTeX + PDF after the refits).
    make_prompts.py"""
import os

D = os.path.dirname(os.path.abspath(__file__))
L = os.path.dirname(D)
E = os.path.dirname(L)
AUD, LB = f"{E}/audit", f"{E}/lit_boxes"
os.makedirs(f"{D}/prompts", exist_ok=True)

HEAD = f"""Read {L}/CONTEXT.md first and follow its rules exactly (write only inside {L}; no Slurm; login-node steps under
~5 minutes; Martin Ying is "he"). If you were started before and interrupted, your report and work files are on disk:
re-read them and continue instead of starting over. Write your report to @REPORT@: create it at the start and append
each result as soon as you have it (exact numbers, file paths with line numbers). Distinguish what you verified from what
you infer. When completely done: @DONE@ Your final reply is just the path of your report."""

STAT = f"""You own the statistics of the literature-box refits. The user insists: "make sure the statistics are figured out
and correct". The posterior we report must be well defined, implemented correctly, validated, and honestly described.
Background to read: the production rule ({E}/ying8_statistics.py; frozen posterior.py:120-198 `weigh`); audit F07, F08,
F15, F16, F26, F65-F67 ({AUD}/AUDIT_REPORT.md sect. 1.1 rank 7 and 4.1-4.2; {AUD}/verify/F07_*, F08_*, F15_*, F16_*);
the prior method of {LB}/S1_scripts/preview.py and {LB}/BOXES.md sect. 1 and 6 (after {LB}/FIXES.md); {LB}/CRITIC.md W9.

1. STATS.md: write down the statistical model exactly. What a cell, a (run, age) and a run are; the prior on the Monte
   Carlo physics (runs are draws from it), on age (uniform grid) and the literature prior on (implied mu0, E68); the 2D KS
   and its percentile; the bootstrap null (what it is a null of); the 3-sd cut, the null-KDE weights, the best cell per
   (run, age) (profiling over mu, E rather than marginalising); one CRN draw per cell; stage-2 keep-12 + KS refinement as
   the minimiser. Say what each approximation does, with the audit's measured numbers, and whether the result is a
   Bayesian posterior, an ABC-like acceptance set, or a goodness-of-fit-filtered distribution.
2. Choose the estimator we report for the refits (the primary number and its uncertainty), with reasons, and implement it
   as {L}/posterior_lit.py: CLI `posterior_lit.py REFINED_DIR FIT [--var VAR_TEMPLATE]` (FIT names as in
   {L}/make_lit_setups.py FITS, plus the production fits named in CONTEXT; the cluster's prior from {LB}/BOXES.json).
   It must produce, in REFINED_DIR/posterior_lit/: (a) the production strict posterior reproduced exactly; (b) the
   flat literature box (+-3 sigma parallelogram) and (c) the Gaussian literature prior (S1's method: implied mu0 and E68,
   E68 >= 0, best cell per (run, age) by the product); (d) the Lengen ladder as a common systematic (prior centred on
   m_all, m_noL and the adopted value; from {LB}/S1_scripts/make_boxes.out / boxes_core.json); (e) robustness: k = 2, 3, 4
   cuts, equal weights vs null-KDE weights, shifted null; (f) the Monte Carlo uncertainty of the posterior mean and sd from
   a bootstrap over runs (resample runs with replacement), and n_eff; (g) diagnostics: weight in the top 1 Gyr and on each
   grid edge, the posterior's implied mu0 / E68 against the prior, the per-age KS profile (best and median over runs)
   with the cut, a posterior plot. summary.json + summary.csv + PNGs. Also {L}/collect_results.py -> {L}/results.csv,
   results.md and results_table.png (style of {E}/age_table.py: same colours, fonts, banding): for every refit in
   {L}/fits/*_refined (when present) and for the non-refitted fits (production dirs of NGC 6362 W, 47 Tuc DSEP4/W,
   M15 DSEP4/W/Ying-iso): production (old box) vs flat literature box vs literature prior (primary) with sd, MC error,
   n_eff, edge/ceiling flags, Lengen range; Ying 2025 Table 7 alongside (NGC 5053: also his 2D-KS-file value 11.93, F03).
3. Validate: reproduce all 12 production posterior_summary.csv files exactly; reproduce the S1 previews (BOXES.md sect. 5);
   unit checks (row order and duplicate rows from the refinement merge do not change results; runs with no passing cell;
   E68 truncation; age limits applied; rows outside the grid/box); a toy model with known truth whose per-cell KS noise
   follows the audit's measured values (null sd, difference noise, CRN common offset, valley slope) to quantify the bias
   and the coverage of the reported mean +- sd, and of your estimator vs the production one.
4. Injection-recovery mocks (the definitive test of the statistics; the driver runs them on Slurm after NGC4147_W if
   READY exists): two mocks of NGC 4147 with W as the true model, mock A (a typical well-fitting run, 12.0 Gyr) and mock B
   (another run, 13.5 Gyr), both at the literature-prior centre (mu606, E68 from BOXES.json). Draw the mock observed
   catalogue with the pipeline's own generator (ASTContext.model ... make(rs, dm, ebv, with_radius=True)) and a seed
   different from crn_seed, with the real fit-star count, and make the observed-side processing like-for-like with the
   real fit (read pipeline.py ASTContext._model_inputs: obs / fit_stars / obs_raw / ridge cut / zp_correct / radial;
   decide and document how the mock enters so that model and mock are treated identically). Fit setup = the NGC4147_W
   refit setup (run `{L}/make_lit_setups.py`'s logic; same new grid and statistics) with obs pointed at the mock and runs =
   150 runs including the truth run. Before READY, verify on the login node: the truth cell's KS against the mock is
   consistent with a small bootstrap null at the truth cell (e.g. 200 realisations), and one unit of the worker runs and
   writes its CSVs (to a scratch copy, not the mock dir). Write {L}/mock/<name>/ setup.json, runs.txt (one run per line),
   age_limits.json, truth.json, README.md, then READY. Put the pass/fail criteria in STATS.md before the mocks run.
@EXTRA@"""

STATCHECK = f"""You are an independent, skeptical statistician reviewing {L}/STATS.md, {L}/posterior_lit.py,
{L}/collect_results.py and the mock set-ups in {L}/mock/ (written by another agent). Re-derive the model; read the code
line by line; rerun the validations yourself; try to break it (prior normalisation per (run, age) vs global, the E68 >= 0
truncation, best-cell choice by the product vs by KS, age limits, the age ceiling, duplicate rows, runs without passing
cells, rows outside the grid, the Lengen variants, the run bootstrap). Check that the mocks are like-for-like with the
real fit (observed-side processing, star count, grid, runs, seeds) and that the pass/fail criteria are meaningful. Check
that the chosen estimator is justified against the alternatives and that its stated meaning is correct. Write
{L}/STATCHECK.md: numbered REQUIRED fixes (each concrete: file, line, what to change, why, expected effect), then optional
suggestions."""

STATFIX = f"""Apply every REQUIRED fix in {L}/STATCHECK.md (and optional ones that are cheap and clearly right) to
{L}/posterior_lit.py, {L}/collect_results.py, {L}/STATS.md and the mock set-ups (if you change a mock, remove its READY,
re-verify, and write READY again). Rerun the validations (production reproduced exactly; S1 previews; unit checks) and
record what changed and the new validation numbers in {L}/STATFIX.md."""

WHY = f"""Diagnose why our W fits of M30, M55 and M15 fail (ages at the 17/16 Gyr ceiling and the box corners; no W cell
younger than 15 Gyr passes in M30; M15 W needs E68 ~0.03 vs literature 0.10), and whether this is a W (emulator) failure
or a property of DSEP-type isochrones for these clusters (Ying's own fiducial-line fits give M30 14.1 and M55 15.3 Gyr,
F27). Start from {AUD}/AUDIT_REPORT.md (sect. 2.1-2.2, rank 1, next step 10), {AUD}/CRITIC.md items 1-2, F01, F11, F12,
F27, F28 and the earlier NGC 4147 diagnosis ({E}/README.md sections "Why NGC 4147 differs" and "NGC 4147: Martin Ying's
isochrones vs W"). Login node only. Do as many as you can, most decisive first, and report each as you finish it:
1. W's training domain: find what W v1.4 / age head v7 was trained on (emul_W14/CONF1DENCE-W_fcfac3c_v7: README_W.md,
   scripts/dsee_train/, data/format; emul_W14/README.md; the training set description) - ranges of [Fe/H], AlphaFe
   (needed now: the corrected M55 sets put 166 runs at [alpha/Fe] = 0.6), Y, mixing length, other inputs, and the age /
   EEP coverage (age head validated only to 13-14 Gyr per the audit). Are the M30/M55/M15 var sets inside it?
2. Same var set, same age: W vs DSEP for these clusters. M15: W (emul_W14/gc_v7/iso_m15w1000) vs our DSEP4 Monte Carlo
   isochrones (scmd_tb/m15_final_mc setup 'iso'; same physics sets where run numbers match - check) at 12, 14, 16 Gyr.
   M30 and M55: W (iso_m30w1000, iso_m55w1000) vs Ying's Zenodo isochrones (scmd_tb/ying8_W14v7/zenodo/<CL>/<CL>_MC_iso.h5;
   use cocoef >= 1 sets only, audit F02) at 12, 14, 16 Gyr. Turnoff colour and F606W, SGB, RGB colour at fixed F606W,
   turnoff-SGB gap; and how each changes with age (does W's morphology change with age like DSEP's?).
3. Where in the CMD the misfit is: for M30 and M55, compare the data with the best >= 15 Gyr W cell and the best ~12 Gyr W
   cell (regenerate catalogues with the frozen code as the audit did; residual Hess maps; MS, turnoff, SGB, lower RGB
   separately) and with Ying's isochrones at his Table 7 cells if you can generate them in our pipeline (iso_format dsep).
4. Rescore a few of Ying's best cells for M30 and M55 with his own isochrones in our pipeline on the login node (a
   preview of the M30_yingiso / M55_yingiso refits the driver will run).
Conclude: W failure, DSEP-type morphology, data/inputs, or undetermined - with the evidence, and what the M30/M55
Ying-iso refits and the M55A refit will settle. Report {L}/WHY.md (figures in {L}/why/)."""

WRITE = f"""Write the LaTeX summary of this whole investigation for the user (George) and his group (Brian Chaboyer):
a self-contained, readable report, compiled to PDF. Sources: {AUD}/AUDIT_REPORT.md (+ CRITIC.md), {LB}/REPORT.md,
{LB}/BOXES.md, {LB}/lit_ages.md and PNGs, {L}/STATS.md (+ STATCHECK.md, STATFIX.md), {L}/WHY.md, the refit state
({L}/driver/driver.log, {L}/results.md/.csv and results_table.png if present, mock results in {L}/mock/*_refined if present),
{E}/age_table.png. @PHASE@
Structure: title, date, abstract-like summary (key numbers); 1. data, pipeline and conventions (short); 2. audit: what is
sound, what is wrong (ranked table), why ages differ from Ying; 3. literature distances and reddening: rule, table of
adopted values and boxes (vs Ying's Table 4), the Lengen systematic; 4. literature ages (table/figures, Ying 2025's Table 7
rows marked); 5. statistics: the model, the estimator, validation, mock injection-recovery; 6. M30, M55, M15 (W): what we
know and do not know; 7. refits with the literature prior: status/results table; 8. open issues and next steps; references
(BibTeX or thebibliography with full references incl. arXiv ids). Tables in booktabs/longtable (no siunitx); figures with
\\includegraphics from their existing paths (copy them into the writeup folder first). Every number must come from the
sources above; mark preliminary ones. Work in {L}/writeup/; compile with `pdflatex -interaction=nonstopmode` twice (bibtex
if used); fix every LaTeX error and any undefined reference; check the PDF with `pdftotext` and look at 2-3 pages
rendered to PNG (`pdftoppm -r 60 -f N -l N -png`) for layout problems."""

MOCK2 = f"""You build the second set of injection-recovery mocks (the user asked for it on 2026-12-14 after the first two
mocks, {L}/mock/A and B, both came back BIASED: the literature-prior primary read +0.68 and +0.44 Gyr old with W as the
true model, while the likelihood-like kernel prior_dgauss read +0.15 / +0.10; see {L}/driver/driver.log lines with
"mock A"/"mock B", {L}/mock/*_refined/mock_check.json, mock/variant_decision.json, STATS.md sect. 4). Reuse the machinery
of {L}/mock/make_mocks.py, mock/check_mock.py and mock/code_mock (the frozen code + the mock_obs switch; read the
make_mocks.py docstring and mock/A/README.md for how a mock enters like-for-like); copy and generalise them into
{L}/mock2/ (never edit mock/ or the production code). Login node only; each step under ~5 minutes.
Build these 7 mocks, each in {L}/mock2/<name>/ with setup.json, runs.txt (one run per line), age_limits.json,
truth.json, mock_obs.csv, refine/setup_override.json, code -> ../../mock/code_mock (or a copy), README.md, and
{L}/mock2/<name>_refined/code linked the same way; 150 fit runs per mock (the truth run's set number included; the
other runs a fixed random sample); the real fit-star count; seeds distinct from crn_seed, the bootstrap streams and the
first mocks (31000001/2):
- WC, WD (known answer, NGC 4147, W truth at the literature-prior centre mu606/E68 of lit_boxes/BOXES.json): a typical
  well-fitting W run (as make_mocks.py chose) at 11.0 Gyr (WC) and 14.5 Gyr (WD); fit = the NGC4147_W refit setup.
- WE, WF (known answer, NGC 4147, W truth at 12.5 Gyr, E68 at the prior centre): implied mu0 = prior centre - 1 sd (WE,
  shorter distance) and + 1 sd (WF), on the nearest refine-grid nodes; fit = the NGC4147_W refit setup. These test the
  prior's pull when the truth is not at the prior centre.
- YN (cross-model, NGC 4147): truth = Ying's own isochrone (scmd_tb/ying8_W14v7/iso_ying/NGC4147/<run>/ying_cmd.<run>,
  iso_format dsep, his ages 8-16 in 0.2; a cocoef >= 1 set that fits well in the NGC4147_yingiso refit) at 12.4 Gyr,
  at the prior centre; FIT with W (NGC4147_W refit setup; runs include the same set number). It measures what W reads
  for a cluster that looks like Ying's model.
- YM (cross-model, M30): truth = Ying's isochrone for a well-fitting cocoef >= 1 set of the M30_yingiso refit
  ({L}/fits/M30_yingiso_refined) at 12.4 Gyr, at M30's prior centre; FIT with W using the M30_W refit setup (build it
  with make_lit_setups.py's logic into the mock dir: production M30 W setup with the new grid; fits/M30_W does not
  exist yet).
- WM (reverse cross-model, M30): truth = a well-fitting W set of the production M30 W fit at 16.4 Gyr, at M30's prior
  centre; FIT with Ying's isochrones (the M30_yingiso refit setup, his isochrones in iso_ying/M30).
The mock catalogue is always drawn with the TRUTH model's own setup (iso, iso_format, ages) through the same generator
and real-data model inputs; the fit uses the FIT model's setup with mock_obs. Verify before READY, per mock: the context
of the fit setup has obs = the mock and the same ridge / zp map / radial stars / n_target as the real fit; the truth
cell's KS under the truth model against the mock is consistent with a small null at the truth cell (100-200
realisations); for the cross-model mocks also print the best fit-model KS at 3-4 ages near the truth (a preview).
truth.json must carry: name, kind ("known-answer" | "cross-model"), cluster (NGC4147 | M30), truth_model, fit_model,
truth_run, truth_age, mu, E, implied_mu0, prior_fit (the posterior_lit.py FIT whose literature prior applies:
NGC4147_W, M30_W or M30_yingiso), fit_var (var template for posterior_lit --var), seed, runs.
Write {L}/mock2_check.py MOCK_REFINED_DIR: reads truth.json and MOCK_REFINED_DIR/posterior_lit/summary.json, prints the
primary and every variant's age error vs the truth (with paired MC), the posterior's implied mu0 and E vs the truth;
for known-answer mocks applies the STATS.md sect. 4.3 criteria (reuse mock_check.py); for cross-model mocks reports the
offset (fit-model age - truth age) as a model-family offset, not a pass/fail; writes MOCK_REFINED_DIR/mock2_check.json.
Add a short section "4.6 Second mock set" to {L}/STATS.md describing the design (append; keep the rest).
When all 7 are verified: write READY in each mock dir and {L}/mock2/ALL_READY.json ({{"ok": true, "mocks": [...]}}).
The driver runs the READY mocks on Slurm (fit_dir, posterior_lit with prior_fit and fit_var, mock2_check.py)."""

H = f"{L}/hypo"
DB = "/dartfs-hpc/scratch/f007058/ying8_d4mc"
HYPO1 = f"""You set up the hypothesis tests the user asked for on 2026-12-14 ("let's do all those tests as long as they're
tests"): they must change nothing in production (fits, setups, frozen code, audit, lit_boxes); everything lives in {H}/.
Context: why do our models (W and DSEP4) put the RGB ~0.025 mag redder relative to the turnoff than Ying's 2024
isochrones, and ~0.05-0.08 mag too red for the M30/M55 data at 12 Gyr, so that our fits age to 16-17 Gyr while his
isochrones in our pipeline fit at ~12.4 (lit_fits/WHY.md; lit_fits/results.md; M30_yingiso refit 12.36 +- 0.47)?
Already ruled out (do not redo): W training domain, search breadth (lit_fits/search_test), distance/reddening box,
binary fraction, mass function, metallicity convention and PHOENIX-vs-MIST BCs (wrong direction), KTTAU = 1 (our
Ying-iso refits used only KTTAU 0/5 sets). Test 4 (DSEP4 tracks with Ying's build differences: alexcoef 1.5, Martin's
getz Z, both; 5 M30 sets in scmd_tb/ying8_W14v7/d4mc/test4_runs_m30.txt; var dirs emul_W14/gc_v7/m30_1000_t4*/var;
outputs {DB}/M30_t4<variant>) is run by the driver; the analysis agent HYPO2 compares it later. Your tests:
T2 (login node). Do Ying's Monte Carlo inputs act as labelled? His build has a /montec/ common-block mismatch (memory
  ying-dsep-code-bugs; audit A6/A8; emul_W14/catherine_dsep3_audit). Over his Zenodo isochrones (scmd_tb/ying8_W14v7/
  zenodo/<CL>/<CL>_MC_iso.h5, var table per set; cocoef >= 1 sets) regress turnoff colour/F606W, SGB F606W, MS colour and
  RGB-TO colour at fixed M606 (feature code: lit_fits/why/same_physics.py) on every input at fixed age; do the same for W
  (and for real DSEP4 M15, M15/iso_dsep4mc with M15/dsep4/var) and compare the sensitivities. Which of his inputs do
  nothing, act with the wrong sign or size, or act like another input?
T3 (login node, small pieces). Isochrone construction: find Ying's tracks and his isochrone code on disk
  (/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/..., read-only). For 2-3 sets build isochrones from his tracks with our pyeep
  (scmd_tb/tuc_d4v2_build/pyeep, the logic of scmd_tb/ying8_W14v7/d4mc/build_d4_iso.sh) and/or run his isochrone code on
  our DSEP4 tracks (M15/tracks_dsep4mc); compare SGB and RGB-TO colour with his Zenodo isochrones. If his tracks are not
  on disk, say so and do the reverse direction only.
T7 (login node). What do the turnoff/subgiant demand? In the W M30 and M55 fits (production fits/<CL>_refined and the
  refits when present) and the Ying-iso refits, relate the passing cells' age to mixing length, [Fe/H], Y, [alpha/Fe],
  diffusion and the implied distance; why do W's best 12 Gyr sets pick low mixing length and metal-rich physics (WHY.md
  sect. 3)? Does a mixing length that makes the RGB match at 12 Gyr break the turnoff/SGB?
Rescoring tests (Slurm, run by the driver from your job specs; you never submit jobs):
T1 giant-branch exclusion: the same fits rescored with the 2D-KS window (and only that) restricted to below the giant
  branch (MS + turnoff + subgiant; define the cut from each setup's sgb_v, e.g. F606W > sgb_v - 0.4, and justify).
T5 bolometric corrections: W fits rescored with the MIST BC table at [M/H] (alpha-enhanced proxy, [M/H] = [Fe/H] + log10
  (0.638 f + 0.362), f = 10^[alpha/Fe]) instead of the [Fe/H] node (see scmd_tb/ying8_W14v7/inputs/bc/ and how they were
  made; build the needed tables).
T6 M55 membership: HUGS proper-motion membership (Nardiello et al. 2018, MAST HLSP "hugs", NGC 6809) cross-matched to our
  ACS photometry (inputs/M55/); rescore M55 (W and Ying-iso) with members-only observed stars, same ridge cut and
  settings otherwise; report how many SGB/RGB/MS fit stars are non-members.
T8 artificial-star errors: rescore with independent per-filter artificial-star errors (as Ying's MakeTestCMD) instead of
  our single-star correlated draw (memory m15-ast-errors-correlated), via a code copy with one option (like
  lit_fits/mock/code_mock), never editing the frozen code.
Fits for T1/T5/T8: M30 W and M55 W (production scmd_tb/ying8_W14v7/fits/<CL>_refined), NGC 4147 W
  (lit_fits/fits/NGC4147_W_refined), and for T1/T8 also the Ying-iso refits lit_fits/fits/{{M30,M55,NGC4147}}_yingiso_refined;
  NGC 5466 W (production) as the control. You may subsample runs (e.g. 300 per fit, the same runs in every test and in
  the production comparison) - say so. Method: replay cells exactly with the frozen code plus the one test change; for
  each (run, age) start from the production best cell and descend locally (8 neighbours on the fit's grid nodes, E step
  0.001, as scmd_tb/ks_refine/refine.py) under the modified setup, re-scoring the start cell; then a bootstrap null under
  the modified setup at the new best cell (2000-5000 realisations); posterior = the production strict rule and
  posterior_lit.py's literature prior on the rescored rows, against the production numbers on the same runs.
Slurm interface: for each stage write {H}/jobs/<name>/job.json = {{"sbatch": "<path>", "ntasks": N, "time": "HH:MM:SS",
  "mem": "2G", "export": {{"KEY": "value"}}, "after": ["<job names that must be DONE first>"], "check": "<shell command
  that exits 0 when the outputs are complete>"}}, then an empty {H}/jobs/<name>/READY. The driver submits an array of N
  one-CPU tasks split over the physics and free accounts with env TASK_OFFSET (task index = SLURM_ARRAY_TASK_ID +
  TASK_OFFSET), waits, runs "check", and writes DONE or FAILED in that folder. Tasks must skip finished outputs (so a
  resubmission completes a stage). Test every sbatch script on the login node on a one-cell slice before READY. Keep the
  total under ~3000 CPU-h. Write {H}/HYPO.md as you go (per test: hypothesis, design, what each outcome would mean,
  status, results of the login-node tests) and, when every login-node test is done and every job spec is READY,
  {H}/PREP_DONE.json ({{"ok": true, "jobs": [...]}})."""

HYPO2 = f"""Analyse the hypothesis tests set up in {H}/ (read {H}/HYPO.md first) now that their Slurm stages have run
({H}/jobs/*/DONE or FAILED), plus test 4: DSEP4 tracks/isochrones of 5 M30 sets with Ying's build differences
(alexcoef 1.5: {DB}/M30_t4alex15; Martin's getz Z: {DB}/M30_t4mz; both: {DB}/M30_t4alex15mz; baseline = the same sets in
{DB}/M30, the real DSEP4 Monte Carlo build), against Ying's Zenodo isochrones and W for the same sets (feature code
lit_fits/why/same_physics.py: turnoff, SGB, MS colour, RGB-TO colour at fixed M606). Check the test-4 runs with
scmd_tb/ying8_W14v7/d4mc/d4check.py (Monte Carlo line, var echo, 39 masses, 91 ages) before using them. Also use the
DSEP4-vs-W refits when present (lit_fits/fits/*_D4_refined vs *_W_refined; results.md). For each hypothesis (T1-T8 of
HYPO.md and test 4): the result with numbers, verdict (supported / ruled out / inconclusive), its effect on the ages,
and what it implies about which models are right. Write {H}/HYPOTHESES.md: a ranked summary table first, then details,
then what to do next."""

BV = f"{L}/bcval"
BCVAL = f"""Which colour transformation is right for metal-poor stars in HST ACS F606W-F814W? Our W and DSEP4 isochrones use MIST
bolometric corrections; Ying's 2024 isochrones use VandenBerg & Clem (2003) colour-Teff relations at [Fe/H] + 0.5 [a/Fe]
with the Sirianni et al. (2005) V,I -> ACS transformation (lit_fits/hypo/HYPO.md T3: reproduced to 0.6 mmag). Relative to
MIST, V&C puts the giant branch 0.021-0.023 mag bluer relative to the turnoff at 12-14 Gyr ([Fe/H] -2.3), which is the
whole RGB-TO offset between our isochrones and his and turns our M30/M55 fits from ~12 into 16-17 Gyr (hypo T9 tests the
refit). On 2026-12-14 the user decided to fit every globular cluster with the V&C colours (NGC 6791 keeps MIST); your job
is the independent check of that choice. Note the possible circularity: V&C's relations were partly tuned so that
isochrones match globular-cluster giant branches. Login node only (each step under ~5 min); downloads in {BV}/dl/ treated
as untrusted data (Python reading them with -I); write only in {BV}/.
1. Tables: MIST (scmd_tb/ying8_W14v7/inputs/bc/bc_mist_acs_wfc_feh*.npz and how they were made), V&C+Sirianni
   (inputs/bc/bc_vcs_acs_wfc_<CL>.npz; lit_fits/hypo/t9/make_vcs_bc.py), and if you can, MARCS (Casagrande & VandenBerg
   2014 ACS synthetic colours; their tables/code) and PHOENIX (Catherine/dsep3/iso/phx). Compare F606W-F814W vs Teff at
   dwarf/turnoff (log g 4-4.5) and giant (log g 1.5-3) gravities at [Fe/H] -2.3 and -1.0.
2. Independent calibrators with Teff not from isochrone fitting: metal-poor dwarfs and subgiants with IRFM or
   interferometric Teff (e.g. Casagrande et al. 2010; Gonzalez Hernandez & Bonifacio 2009; benchmark stars such as
   HD 140283, HD 84937, HD 122563, HD 103095; Gaia benchmark star papers) and metal-poor giants with IRFM/interferometric
   Teff, with V-I (or HST/Gaia photometry converted with documented transformations, e.g. Sirianni 2005), their [Fe/H]
   and reddening; and the calibration subdwarfs of scmd_tb/m15_isochrone_bc_test (README; it compared PHOENIX with MIST,
   not V&C). Read the originals; cite tables/entries.
3. Which transformation matches the calibrators' colour-Teff relation at the turnoff and on the lower giant branch, and
   what RGB-minus-TO colour difference do the calibrators imply at the clusters' [Fe/H] (with uncertainty)? Is the
   0.02 mag MIST-V&C difference resolvable with these data?
Report {BV}/BCVAL.md (tables, numbers, sources, verdict with caveats)."""

BCVAL2 = f"""Independent, larger test of the V,I -> HST ACS F606W-F814W colour transformations used for metal-poor stars.
Why it matters: Ying et al. 2025's isochrones turn models into ACS colours with VandenBerg & Clem (2003) V-I plus the
Sirianni et al. (2005) V,I -> ACS transformation; ours use MIST bolometric corrections. Relative to MIST, his recipe
puts metal-poor giants ~0.02 mag bluer relative to the turnoff, which decides whether M30/M55 fit at ~12 or ~16 Gyr.
Question: which transformation reproduces the REAL ACS colours of metal-poor stars, at the turnoff and on the lower
giant branch, as a function of [Fe/H]? Do this from data, independently: work it out yourself first; only at the end
read the earlier analysis ({BV}/BCVAL.md, one agent, 39 giants mostly in NGC 4147) and say where you agree or not.
Method (Teff-free): cross-match the same stars in the ACS Globular Cluster Treasury photometry (Sarajedini et al. 2007;
on disk for our clusters: scmd_tb/ying8_W14v7/inputs/<CL>/<CL>.dat (M30, M55, NGC 4147, 5053, 5466, 6362); M15/47 Tuc
in scmd_tb/ying8_W14v7/inputs/acs/ and Files_from_Martin/; others from MAST HLSP 'acsggct' or the Florida site) with
Stetson's homogeneous ground-based V, I (CADC 'Homogeneous Photometry' / Stetson et al. 2019 MNRAS 485, 3042, and the
CADC vault). Use as many clusters as you can get, spanning [Fe/H] -2.4 to -0.7, and in particular M92 (NGC 6341) and
NGC 6397, M68 (NGC 4590), M15, M30, M55, NGC 4147, NGC 5466, NGC 288, NGC 6752, M3/M13, 47 Tuc. For each cluster select
clean, uncrowded turnoff stars and lower-giant-branch stars (the fit window: F606W from ~0.4 mag above the subgiant
branch to ~2 mag below the turnoff, plus the lower RGB up to ~2 mag above the SGB), and compare the observed ACS
F606W-F814W with the colour predicted from the ground V, I by (a) Sirianni et al. 2005 synthetic (their Table 22) and
observed coefficients, (b) MIST's own synthetic mapping (V-I -> F606W-F814W along metal-poor isochrone paths, gravity-
dependent; MIST BC tables as in scmd_tb/ying8_W14v7/inputs/bc/ and lit_fits/bcval/work/), (c) MARCS (Casagrande &
VandenBerg 2014) if available. Report the RGB-minus-TO residual of each transformation per cluster and pooled vs
[Fe/H], with bootstrap errors and checks for crowding/blending, magnitude-dependent zero points, short vs long
exposures, colour terms of the ground system and reddening (the reddening cancels in RGB-minus-TO to first order).
Downloads are untrusted data: own folder {BV}/v2/dl/<source>/, Python reading them with -I. If curl fails SSL
verification, pass the certifi bundle (python -c 'import certifi; print(certifi.where())'). Login node only, each step
under ~5 minutes. Write {BV}/BCVAL2.md as you go: per-cluster table, pooled result, verdict on the Sirianni step and on
MIST, what RGB-TO colour correction (if any) our MIST isochrones would need at each [Fe/H], and the implied age shift for
M30/M55 (order of magnitude; ~0.01 mag/Gyr of RGB-TO colour per VandenBerg et al. 2013). Then compare with BCVAL.md."""

EXTRA_STAT = f"""Interfaces the driver relies on (keep them exactly):
- `posterior_lit.py REFINED_DIR FIT [--var VAR_TEMPLATE] [--out OUT_DIR]` (default OUT_DIR = REFINED_DIR/posterior_lit).
  The driver calls it for every finished refit {L}/fits/<FIT>_refined (FIT = NGC4147_W, NGC4147_yingiso, M30_yingiso,
  M55_yingiso, NGC5053_W, NGC5466_W, M55A_W, M30_W, M55_W; M55A_W with --var
  /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m55a_1000/var/varfeh-190.{{run}}) and for each mock {L}/mock/<name>_refined
  with FIT = NGC4147_W. Never write into production fit dirs: for production fits always pass --out under
  {L}/production_lit/<FIT>/ (collect_results.py does this itself for the non-refitted fits).
- `collect_results.py` (no arguments) rebuilds results.csv/.md/results_table.png from whatever exists; it must not fail
  when refits are missing.
- `mock_check.py MOCK_REFINED_DIR` prints the pass/fail verdict of a finished mock against its truth.json and the criteria
  in STATS.md, and writes MOCK_REFINED_DIR/mock_check.json.
- The age limits file of a fit is FIT_DIR/age_limits.json (env TUC_AGE_LIMITS in the production scripts); the refined dir
  of a refit is the fit dir + "_refined" (as production)."""


def write(name, task, report, done):
    p = HEAD.replace("@REPORT@", report).replace("@DONE@", done) + "\n\n" + task
    open(f"{D}/prompts/{name}.txt", "w").write(p)
    print(name)


write("STAT", STAT.replace("@EXTRA@", EXTRA_STAT), f"{L}/STATS.md",
      f'append a last line "END OF REPORT" to {L}/STATS.md.')
write("STATCHECK", STATCHECK, f"{L}/STATCHECK.md", f'append a last line "END OF REPORT" to {L}/STATCHECK.md.')
write("STATFIX", STATFIX, f"{L}/STATFIX.md",
      f'write {L}/STATS_FINAL.json ({{"ok": true, "posterior_lit": "...", "validated": "..."}}), then append a last line '
      f'"END OF REPORT" to {L}/STATFIX.md.')
write("MOCK2", MOCK2, f"{L}/mock2/MOCK2.md", f'append a last line "END OF REPORT" to {L}/mock2/MOCK2.md (after ALL_READY.json).')
write("HYPO1", HYPO1, f"{H}/HYPO.md", f'append a last line "END OF REPORT" to {H}/HYPO.md (after PREP_DONE.json).')
write("HYPO2", HYPO2, f"{H}/HYPOTHESES.md", f'append a last line "END OF REPORT" to {H}/HYPOTHESES.md.')
write("BCVAL", BCVAL, f"{BV}/BCVAL.md", f'append a last line "END OF REPORT" to {BV}/BCVAL.md.')
write("BCVAL2", BCVAL2, f"{BV}/BCVAL2.md", f'append a last line "END OF REPORT" to {BV}/BCVAL2.md.')
write("WHY", WHY, f"{L}/WHY.md", f'append a last line "END OF REPORT" to {L}/WHY.md.')
write("WRITE1", WRITE.replace("@PHASE@", "This is version 1 (the refits are queued or running): describe them as planned/"
      "in progress with their status, and say clearly which numbers are previews. Output writeup/summary_v1.tex and "
      "writeup/summary_v1.pdf."), f"{L}/writeup/WRITE1.md",
      f'write {L}/writeup/v1_done.json ({{"pdf": "<path>"}}), then append a last line "END OF REPORT" to {L}/writeup/WRITE1.md.')
write("WRITE2", WRITE.replace("@PHASE@", "This is the final version: the refits have finished; read every refit's "
      "posterior_lit summary and results.csv, the mock injection-recovery outcome and the M30/M55 Ying-iso and M55A results, "
      "and update the conclusions (start from writeup/summary_v1.tex). Output writeup/summary.tex and writeup/summary.pdf."),
      f"{L}/writeup/WRITE2.md",
      f'write {L}/writeup/final_done.json ({{"pdf": "<path>"}}), then append a last line "END OF REPORT" to {L}/writeup/WRITE2.md.')
