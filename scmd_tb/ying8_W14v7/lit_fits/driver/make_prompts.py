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
