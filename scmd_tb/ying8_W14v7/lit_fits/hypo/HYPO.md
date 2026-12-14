# HYPO: hypothesis tests for the RGB-colour / age gap (M30, M55; W and DSEP4 vs Ying's isochrones)

Started 2026-12-14 (agent HYPO-prep). Request: "let's do all those tests as long as they're tests". Nothing in
production is changed; all files live in `lit_fits/hypo/`. Login-node tests: T2, T3, T7. Slurm job specs (run by the
driver): T1, T5, T6, T8. Test 4 (DSEP4 with Ying's build differences) is run by the driver and compared by HYPO2.

Verified = computed/read by this agent with the file/line cited. Inferred = interpretation.

## 0. Common design of the rescoring tests (T1, T5, T6, T8) [plan; status below per test]

- **Replay check [V]:** `hypo/work/time_cell.py` with the frozen code and `fits/M30_refined/setup.json` gives KS 0.0163191
  at M30 run 20814, 16.5 Gyr, mu 14.61, E 0.011 (= WHY.md sect. 3 / production 0.016319), 0.73 s per cell on the login node.
- **Runs:** 300 runs per fit, drawn once per fit with `numpy.random.default_rng(20261214)` from the fit's `runs.txt`
  (the same runs in every test and in the production comparison). **Ages:** every 0.2 Gyr (W 8.0-17.0, 46 ages;
  Ying-iso 8.0-16.0, its own 0.2 grid), below each run's production age limit. Both are subsamples, stated with every number.
- **Per (run, age):** start = the production best (lowest-KS) cell of that (run, age) in the fit's refined table; re-score
  it under the modified setup, then descend over the 8 neighbours on the fit's grid nodes (mu step 0.01, E step 0.001, grid
  bounds of the fit's setup, as `scmd_tb/ks_refine/refine.py`), every cell drawn from RandomState(crn_seed) (production
  CRN), scored with the frozen stage 3. Code `hypo/code/hypo_rescore.py` (frozen code imported read-only; the test change
  is applied to the Setup or, for T5/T6, to the Context object in this script).
- **Null:** bootstrap at the test's new best cell, 3000 realisations, fresh reference + AST resample (= production
  `bootstrap.run_slice` settings), under the modified setup.
- **Posteriors:** `posterior_lit.py` (production strict rule = variant `prod` on a non-production dir, and the primary
  literature prior `prior`) on the rescored rows, against the same script on the production rows of the same runs and ages
  (`PROD`: all production rows; `PRODLOCAL`: production rows restricted to the 3x3 neighbourhood of the start cell, the
  same cell footprint the descent scores; both with the production null).
- Layout: `hypo/runs/<TEST>/<FIT>/` (setup.json, runs.txt, age_limits.json, start_cells.csv, units/, combined_2d_ks_results.csv,
  bootstrap/, posterior_lit/), `hypo/runs/PROD|PRODLOCAL/<FIT>/`; Slurm stages `hypo/jobs/<test>_{desc,boot,post}`.

## T1. Giant-branch exclusion (Slurm; specs `jobs/t1_desc`, `t1_boot`, `t1_post`)
- **Hypothesis:** the old W ages come from the lower RGB (WHY.md sect. 3: at 12 Gyr W's lower RGB is 0.046 (M30) /
  0.080 (M55) mag too red at a matched turnoff). If the giant branch is the sole driver, a 2D KS restricted to MS +
  turnoff + subgiant moves the W M30/M55 posteriors to Ying-like ages; Ying-iso fits should barely move.
- **Design:** one change, `ks_window` F606W range [sgb_v - 2, sgb_v + 2] -> [sgb_v - 0.4, sgb_v + 2] (colour range
  unchanged), applied to the observed and the model stars alike. **Cut justification [V]:** sgb_v is the fiducial point
  0.05 mag redder than the turnoff (`inputs/<CL>/prep.json`); on the observed fiducials (`inputs/<CL>/fiducial_lines.csv`)
  the colour changes by 0.021-0.024 mag per 0.1 mag at sgb_v (the flat subgiant branch), 0.016-0.017 at sgb_v - 0.4 (the
  knee), and 0.006-0.008 at sgb_v - 0.8..-1.0 (the steep RGB) in all four clusters (M30 colours at sgb_v +0.3..-1.0:
  0.449/0.459/0.476/0.497/0.521/0.543/0.563/0.580/0.595/0.607/0.626/0.639). sgb_v - 0.4 is also the bright edge of the
  "SGB" region of WHY.md's residual analysis, so T1 removes exactly WHY's "lower RGB" region and keeps its SGB region.
  Observed stars removed by the cut [V, slice test]: M30 8441 -> 8052 (389, 4.6 %).
- **Outcomes:** W M30/M55 posterior drops to ~12-13 Gyr -> the RGB colour alone drives the old ages; stays at 15-17 ->
  the subgiant/turnoff also prefers old W ages (WHY's SGB ridge offset -0.056/-0.060 at 12 Gyr); NGC 5466 (control)
  should not move much; Ying-iso fits staying put says the rescoring itself is neutral.
- **Slice test [V]** (`code/hypo_rescore.py slice T1 M30_W 21098 12.0`, login node): start cell (mu 14.85, E 0.021) KS
  0.02560 (production) -> 0.02822 under T1, a local minimum (9 cells, 0.9 s/cell); M30_Y run 20023 12.0: 0.06414 -> 0.06815.

## T5. Bolometric corrections at the alpha-enhanced [M/H] (Slurm; `jobs/t5_*`)
- **Hypothesis:** the production W fits use one scaled-solar MIST BC table at the cluster's [Fe/H] node; alpha-enhanced
  atmospheres (proxied by [M/H]) could change the RGB-TO colour.
- **Design:** per run, a MIST ACS/WFC table at [M/H] = [Fe/H] + log10(0.638 f + 0.362), f = 10^[alpha/Fe] (run's own var
  values), rounded to 0.01 dex and linearly interpolated between the bracketing MIST [Fe/H] nodes (`t5/make_bc_mh.py`,
  108 tables in `t5/bc/`, per-run list `t5/mh_runs.csv`; a node reproduces `inputs/bc/bc_mist_acs_wfc_fehm200.npz`
  exactly, max |diff| 0.0). The table is swapped per run in `hypo_rescore.py` (TestContext.model), nothing else changes.
  Median [M/H] of the sampled runs: M30 -2.02 (node table -2.25), M55 -1.77 (-2.00), NGC 4147 -1.54 (-1.75), NGC 5466
  -1.85 (-2.00) (`t5/make_bc_mh.log`).
- **Login-node size check [V]** (`t5/bc_effect.py` -> `t5/bc_effect.txt`, 12 runs per fit, W isochrones at 12 and 16 Gyr,
  [M/H] table minus production table): RGB(M606 2.5)-TO colour **-0.0005 to -0.0013 mag** (RGB bluer relative to the TO:
  the right sign, but 20-60x smaller than the 0.025-0.08 needed); TO colour -0.0005 to -0.0021 (absorbed by E); TO and SGB
  F606W -0.003 to -0.012 (absorbed by mu); TO-SGB gap +0.0002 to +0.0007. **[I]** Expected age shift <~ 0.15 Gyr
  (1.3 mmag / 0.0085 mag per Gyr); the Slurm rescoring measures it. Slice test [V]: M30 21098 12.0, start KS 0.02560 ->
  0.03974 (the TO moved by -5 mmag in F606W), descent 3 steps to (14.86, 0.024) KS 0.02597, 20 cells.
- **Outcomes:** a posterior shift of more than ~0.3 Gyr would contradict this size check (worth investigating); <0.3 Gyr
  rules BCs at [M/H] out as the cause.

## T6. M55 proper-motion membership (Slurm; `jobs/t6_*`)
- **Data [V]:** HUGS NGC 6809 meth1 catalogue (Nardiello et al. 2018; MAST HLSP hugs,
  `lit_fits/dl/hugs_ngc6809/hlsp_hugs_hst_wfc3-uvis-acs-wfc_ngc6809_multi_v1_catalog-meth1.txt`, 46,697 stars, membership
  probability col. 33 **in percent**, -1 = no PM; 13,877 with PM). Cross-match `t6/match_hugs.py` (log `t6/match_hugs.log`):
  RA/Dec offset (-82, -126) mas, then an affine fit of our ACS (x, y) to HUGS (X, Y) on 5,162 bright stars, rms 0.044 HUGS
  px; 36,148 of our 47,161 stars matched within 0.75 px and |dF606W| < 0.2 (median |dV| 0.023, median sep 0.04 px).
- **Fit stars [V]** (`t6/count_nonmembers.py` -> `t6/nonmembers.txt`; production ridge-cut, zp-corrected M55 fit stars,
  6,206 in the window): 6,133 matched, 4,449 with a PM; **non-members (< 50 %): 8** (lower RGB 3, SGB 2, turnoff 0,
  upper MS 2, lower MS 1); < 90 %: 61 (lower RGB 7, SGB 6, turnoff 20, upper MS 16, lower MS 12). The ridge cut already
  removes nearly all field stars (the HUGS membership is bimodal: 79 matched stars at 0-1 %, 12,231 at 95-99 %).
- **Design:** `MembersContext` in `hypo_rescore.py`: the production context, then the 8 measured non-members (< 50 %)
  are removed from the observed fit stars and n_target follows the observed count (6206 -> 6198, the production rule);
  stars without a PM are kept (dropping them would impose the WFC3 field's footprint, which the model does not have).
  Slice test [V]: M55 W run 20024 12.0 start KS 0.10527 -> 0.10501.
- **[I] Expected:** no measurable change (0.13 % of the stars, 5 of them on the giant/subgiant branches). Fits: M55_W, M55_Y.

## T8. Independent per-filter artificial-star errors (Slurm; `jobs/t8_*`)
- **Design:** the frozen code already has this option: `ast_errors = "independent"` (per-filter completeness and error
  draws in (radius, mag) bins, PhotoPropI.f90/MakeTestCMD; `m15_final_W14v7_1000/code/isochronetoolbox/scmd/ast.py:515-519`),
  the same option the M15/47 Tuc independent-error runs used (`scmd_tb/m15_final_indeperr/setup.json`). So no code copy is
  needed: the one change is the setup field `nearest` -> `independent` (nothing in the frozen code is edited).
- **Hypothesis:** Ying's error model (wider MS/RGB) changes the age preference. Prior evidence (memory
  m15-ast-errors-correlated): M15 with independent errors went older (14.6, 4.2 sigma) and fit worse; 47 Tuc fit worse.
- **Slice tests [V]:** M30 W 21098 12.0: start KS 0.02560 -> 0.03348, one step to (14.86, 0.021) 0.03179; M30_Y 20023
  12.0 0.06414 -> 0.06744 -> 0.06676; M55 W 20024 14.0 0.04965 -> 0.05029 -> 0.04925. Peak memory 0.43 GB.

