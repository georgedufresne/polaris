# STATCHECK: independent statistical review of lit_fits (STATS.md, posterior_lit.py, collect_results.py, mock/)

Reviewer started 2026-12-11. Report is appended as results come in. "VERIFIED" = I reran/read it myself;
"INFERRED" = reasoning not directly tested.

## Work log (appended as I go)
- 02:3x Read CONTEXT.md, STATS.md (678 lines), posterior_lit.py (516), collect_results.py (228), mock_check.py (92),
  mock/make_mocks.py (120), mock/code_mock.diff, the mock context path in mock/code_mock/.../pipeline.py:179-372.
  Refits have not run yet (fits/ holds only NGC4147_W setup; driver.log last line 02:22 STATCHECK start), so the mocks
  and refits cannot be checked on outputs; only set-ups, code, production-grid outputs, toy and unit tests.
  My scratch work goes to lit_fits/statcheck/.
- VERIFIED (diff): mock/A/setup.json = fits/NGC4147_W/setup.json except `obs` (-> mock_obs.csv) and `mock_obs: true`;
  refine/setup_override.json identical ({"ebv_grid": [0.0, 0.0705, 0.001]}); crn_seed 20261025 in both; cut "ridge",
  zp_correct true, keep 12, stage-1 grid dm [15.99, 16.785, 0.01] x E [0, 0.0725, 0.01].
- VERIFIED (code): the patch (pipeline.py:363-364 of code_mock) swaps `obs` only after n_target (pipeline.py:362),
  the ridge (rcut), zp map, AST windows and radial stars are built from the real raw photometry; Context.__init__
  (pipeline.py:199-209) then applies kde_window / ks_window to the mock as to the real stars. Mock truth (16.35, 0.022):
  16.35 is a stage-1 node, E 0.022 is only a refine node (stage-1 E nodes 0.02/0.03).
- VERIFIED (production_lit/*/summary.json, 12 fits): the histogram mean equals the direct weighted mean (age_mean vs
  age_mean_direct, |diff| < 1e-6 for every variant), so the bins do not drop the top age; rows outside the grid 0 in all
  12; runs outside runs.txt: M15_W 4, M30_W 8, M55_W 2, NGC4147_W 3, NGC5053_W 4.
- VERIFIED (boxes_core.json): mu606 = mu0 + 2.68 E68 and mu606_sd = hypot(mu0_sd, 2.68 E68_sd) for all 8 clusters, so
  posterior_lit.py:253-256 uses the correct mu606 marginal for the edge-truncation test.
- VERIFIED by an independent re-implementation (`statcheck/indep.py`, no import of posterior_lit; outputs
  `statcheck/indep_<FIT>.json`) on the production grids: primary (prior, k=3) NGC4147_W 14.516 +- 1.458 (7838 (run,age)),
  NGC5466_W 11.934 +- 0.957 (2137), NGC5053_W 14.137 +- 1.545 (4490) = STATS.md sect. 5 / production_lit exactly.
  k = 2 / 4: 14.215 / 14.601; 11.358 / 12.663; 12.656 / 14.090 (= STATS sect. 3.5). Duplicate (run, age, mu, E) rows in
  the real tables: 0 (all three).
- Prior normalisation (VERIFIED, indep.py): posterior_lit.py:169-173 uses ONE global, unnormalised prior; the total is
  normalised once (line 222-223). This is the right choice for the stated meaning (the prior must be able to move weight
  BETWEEN (run, age) pairs). If instead the prior were normalised over each (run, age)'s scored cells, the ages would be
  13.981-14.089 (4147), 11.43-11.65 (5466), 13.33-13.54 (5053), i.e. the prior's pull would largely vanish (no-prior
  whole-grid values 13.894 / 11.355 / 13.268). Max over scored cells (implemented) vs SUM over scored cells:
  14.516 vs 14.404, 11.934 vs 11.735, 14.137 vs 13.954 (-0.11..-0.20 Gyr): profile vs marginal over (mu, E) is a
  0.1-0.2 Gyr choice; the sum is not well defined here because scored-cell density is non-uniform (stage-2 cells on
  the 0.01 lattice, descent cells at E step 0.001), so max is defensible but the sensitivity should be stated.
- **Minimiser coverage of the prior (VERIFIED, indep.py) - the important one.** The "max over (mu,E) of f(KS) x prior"
  is taken only over SCORED cells (14/18/26-31 per (run, age), 5/50/95 %), and those follow the KS descent, not the prior:
  - the KS-best cell of a passing (run, age) lies 1.83 / 2.10 / 1.50 prior-sigma (median; 2D distance in (mu0, E68)) from
    the prior centre (4147 / 5466 / 5053); 84th pct 2.32 / 2.65 / 2.19;
  - in 55 % / 73 % / 79 % of ALL (run, age) pairs there is NO scored cell within 1 sigma of the prior centre (nearest
    scored cell median 1.08 / 1.38 / 1.40 sigma).
  So each (run, age)'s prior factor is evaluated where the KS descent happened to go, typically exp(-1.4^2/2) ~ 0.37 or
  less, not at the best compromise cell. prior_prodcell (<= 0.03 Gyr) only compares two choices among the SAME scored cells
  and cannot detect this. The refits widen the stage-1 grid but keep keep=12 + KS descent, so the same holds there
  (INFERRED). The mocks put the truth AT the prior centre, where KS descent and prior agree, so they cannot detect it
  either (see mock section).
- VERIFIED: reran the other agent's unit checks in my own directory (`statcheck/unit_checks_rerun.py`, a path-only copy
  of tests_stat/unit_checks.py -> `statcheck/unit_checks_rerun.json`, 95 s): identical numbers (baseline 14.479 +- 1.494,
  ALL_PASS true, re-implementation vs weigh 2.6e-09). Caveat: its "duplicate rows" test duplicates IDENTICAL rows,
  which cannot fail; a duplicate with a different KS (grid vs refine row of one cell) would be resolved by
  posterior_lit.select (highest score) differently from refine.py merge (keep first). Real tables have 0 duplicates
  (indep.py), so no effect today.
- VERIFIED (`statcheck/break2.py`): no NaN/non-finite KS in the NGC 4147 table; the tabulated kernel covers k = 4 for all
  12 nulls (null max z +5.0..+6.5; KDE(z=4)/KDE(z=0) 0.006-0.012); the nulls are fat-tailed: 0.87-1.12 % of null
  values beyond +3 sd (Gaussian 0.13 %), 0.12-0.24 % beyond +4 sd.
- VERIFIED: bootstrap over runs. Independent bootstrap (4000 reps) of the NGC4147_W primary 14.516: MC sd 0.0913
  (posterior_lit 0.09); universe restricted to the 553 weighted runs 0.0903; split-half estimate 0.0878. So the MC
  number is right **for what it measures**: the physics-sample (runs) noise with the data, the CRN seed and the null
  held fixed. It does not contain the CRN-seed noise (audit F07: one seed; removing seed noise moves ages 0..+0.9 Gyr
  older) nor the null-estimate noise (negligible).
- VERIFIED: **age-ceiling flag bug for 0.2-Gyr grids.** posterior_lit.py:259 `ceil = a >= lim - 0.1 - 1e-6` assumes a
  0.1-Gyr step. The Ying-iso grids have step 0.2 (ages 8.0-16.0) and limits 16.2 (NGC4147_yingiso: 983 runs at 16.2;
  M15_yingiso: 500 at 16.2), so the top kept age 16.0 is never counted: NGC4147_yingiso production prior has 0.0029 at
  16.0 and age_ceiling = 0.0. For M30_yingiso / M55_yingiso refits (clusters that pile up at the ceiling: M30_W prior has
  0.045 at 17.0 and 0.076 at 16.9) the ‡ flag would be silently 0. It also misses grid-ceiling truncation when the run's
  limit is above the grid top (47Tuc_DSEP4: 913 runs at limit 16.1, grid top 14.0; harmless today because the weight
  there is 0).
- VERIFIED (production_lit summaries): variant table for k sensitivity with n_eff and MC, e.g. NGC5053_W prior_k2 12.66
  +- 1.89 (MC 0.49, n_eff 14) / prior 14.14 +- 1.54 (0.10, 212) / k4 14.09; NGC5466_W 11.36 +- 0.51 (0.08, 15) /
  11.93 +- 0.96 (0.08, 55) / 12.66 +- 1.41 (0.10, 143); NGC4147_W 14.22 / 14.52 / 14.60 (n_eff 87/177/218); M30_W k2 n_eff 6;
  47Tuc_W k2 n_eff 3. The rule spread is up to ~1 posterior sd (5053: 1.48 Gyr = 0.96 sd; 5466: 1.30 Gyr = 1.36 sd).
- VERIFIED (`statcheck/ladder_sd.py`): BOXES.md:45 builds sd(mu0) WITH half the Lengen split in quadrature, and
  posterior_lit.py:440 re-uses that same sd for prior_noL / prior_all. So the ladder appears twice (inside every cluster's
  sd, treated as independent, and again as the common bracket). With the half-split removed from the bracket priors'
  sd (conditional-on-ladder priors) the brackets become NGC4147 14.19-14.98 (now 14.14-14.88), NGC5053 13.58-15.03
  (13.42-14.68), NGC5466 11.82-12.77 (11.66-12.26), and the adopted-centre primary would move +0.08 / +0.35 / +0.31 Gyr.
  The primary is therefore sensitive to the prior WIDTH as well (a 20-25 % narrower sd(mu0) moves 5053/5466 by
  +0.3 Gyr), because the KS minimum and the literature distance disagree by ~1.5-2 prior sd (indep.py) and the prior
  pulls older.
- VERIFIED (driver/run_campaign.sh:139-210, 258-266; mock/code_mock/scripts/*.sbatch; ks_refine/refine.py:35): the
  mock grid workers (cd $O/code = code_mock), refinement (OUT/code) and bootstrap (cd $O/code) all run the patched
  code; fit_dir copies age_limits.json and runs.txt into <mock>_refined, post_lit maps mock_* to NGC4147_W, and the
  bootstrap cell is the mock table's overall best row (same rule as production). Mock null checks (mock_tests/<X>/
  null_check.json): A 0.01612 +- 0.00571, truth z -0.45; B 0.01609 +- 0.00531, z +0.47 (200 realisations) - consistent.
- VERIFIED (`statcheck/frontier.py`, production grids): the product-max cell of a passing (run, age) has an UNSCORED
  in-grid lattice neighbour (mu +-0.01, E +-0.001) with a higher prior in 1533/7838 pairs = 19.6 % (15.7 % of the
  weight) for NGC 4147 W, 635/2137 = 29.7 % (25.7 %) for NGC 5466, 598/4490 = 13.3 % (9.6 %) for NGC 5053; that
  neighbour's prior is 1.39 / 1.30 / 1.28 x higher (median; 90th pct 1.65 / 1.54 / 1.44). These frontier pairs are YOUNGER
  than the rest (13.71 vs 14.67; 11.47 vs 12.10; 13.04 vs 14.25 Gyr). INFERRED: because the KS-only descent stops before
  the compromise cell, the young (run, age) pairs, whose KS minimum lies farther from the literature distance, are
  under-weighted, so the primary is biased OLD. One lattice step alone (weight x <= 1.3-1.4 on the frontier pairs, if
  KS barely changes) moves the mean by about -0.03 to -0.05 Gyr; more steps could move it further; the size is not
  measured.
- VERIFIED (`statcheck/age_gaps.py`): 118 / 119 / 131 runs of runs.txt (NGC 4147 / 5053 / 5466) lack 1-4 ages below
  their limit (161 / 146 / 179 (run, age) pairs, ~0.2 % of pairs), mostly old (4147: 13-14 Gyr 41, 15 52, 16 56, 17 12).
  For run 10008, unit 15.8-17.0 has no JS or KS rows at 17.0 (fits/NGC4147/units/10008/10008_15.8-17.0.js.csv), so these
  are model-side gaps (no catalogue made at that age), not lost worker output. Effect on the means is negligible
  (0.2 % of pairs), but posterior_lit does not check age coverage per run.
- VERIFIED: the bootstrap null cell is never a run outside runs.txt (production_lit null.cell = best_cell for the 5 fits
  with leaked runs).

## Assessment of the mocks as a test (VERIFIED where numbers are cited; the rest is reasoning)
- Like-for-like on the observed side, star count, grid, runs file format, seeds and code: YES (sections above). Seeds:
  mock 31,000,001 / 31,000,002 are disjoint from crn_seed 20261025 and the bootstrap streams 0..2,009,999.
- Not like-for-like in what matters for the open question (the cut sensitivity):
  (a) The truth (16.35, 0.022; implied mu0 16.291) sits at the prior centre (16.2918, 0.0223). In the real fits the
      KS-best cells sit 1.5-2.1 prior sd from the centre (indep.py) and the prior pulls the age by +0.6 (4147),
      +0.6 (5466), +0.9 Gyr (5053) relative to no prior (no_prior_whole_grid 13.89 / 11.36 / 13.27). The mocks therefore
      test neither the prior's pull when prior and KS disagree, nor the frontier truncation above.
  (b) The truth model is W itself, so the mock has no model misfit. The real k-sensitivity comes from the plateau of
      marginal cells (STATS 3.5: NGC 5053 93 % of the weight at z 2-3; best z +0.74), i.e. from W not fitting. STATS.md
      3.4 (line 463-464) "the mocks (real W landscape) are the test for that" is wrong: the mock keeps W's model-side
      degeneracies but not the misfit that makes the plateau. NGC 4147 is also the small-N cluster with the SMALLEST rule
      range (k 2-4: 14.22-14.60 = 0.39 Gyr vs 1.30 for 5466 and 1.48 for 5053).
  (c) The truth run is one of the 150 runs (1/150 of the physics sample, g = 0). Real data have no exact run.
  (d) Mocks A and B share 148 runs and the CRN seed: their errors are correlated, so "both mocks" is not two
      independent confirmations.
- Pass/fail criteria (mock_check.py:44-68) are too loose to detect the effects in question. With the production
  NGC 4147 W prior sd 1.46 (toy mock sd ~1.15-1.3), C1 allows |err| up to ~1.2-1.5 Gyr and C2 up to ~0.6-0.7 Gyr,
  while the expected mock error scatter is ~0.2 Gyr (toy conditional error sd 0.13-0.15 (+) MC 0.12 with 150 runs,
  STATS 3.4 lines 466-467). The biases at issue (toy flat-side +0.3..+0.6; k2 vs k3 0.3 Gyr for 4147) pass C2. C1 cannot
  fail in practice (toy mock rmse/sd 0.10-0.49). C3 is vacuous because the prior is centred on the truth. "BIASED" allows
  |err| up to 1 sd (~1.3 Gyr). The STATS 3.5 switching rule ("> 0.5 sd in both mocks") inherits the same insensitivity.
- Variant comparisons in the mocks are much less noisy than absolute errors (same runs, same CRN, same mock), but
  posterior_lit.py draws a NEW multinomial for every variant (describe(), line 242, one shared rng consumed in variant
  order), so no paired (variant - primary) MC error can be formed, and MC values depend on the variant list (refits have
  the extra 'oldbox' variant before 'prior').

## What I checked and found correct (no fix needed; VERIFIED unless marked)
- Model re-derivation: STATS.md sect. 1 describes the code correctly (posterior_lit.py:194-223 = null-KDE kernel x
  Gaussian prior, KS <= m0 + 3 s0, best cell per (run, age) by the product, global normalisation). ABC reading
  (kernel = null density, one simulation per cell, profiled (mu, E)) is right; "not a likelihood-based posterior" is right.
- Prior normalisation: one global unnormalised prior, correct for the stated meaning (per-(run, age) normalisation
  would cancel most of the prior's pull: indep.py).
- E68 >= 0 truncation: gprior (line 169-173) is zero below E = 0 and continuous at 0 (0.1229 / 0.1478 at E 0 / 0.001);
  every grid has E >= 0, so the truncation is a constant and cannot change argmax or weights. The E_bottom edge is
  never counted as truncating when the grid starts at 0 (line 255), correctly.
- Best cell by product vs by KS: 25 % / 33 % / 21 % of passing (run, age) pick a different cell (1979/7838, 715/2137,
  922/4490), but the age moves <= 0.03 Gyr (prior_prodcell; S1). Fine as a choice.
- Age limits: strict `age < lim - 1e-6` (line 366) = ying8_statistics.py:29; rows at the limit are ignored (unit check).
- Duplicates, row order, runs without passing cells, rows outside the grid, rows with E < 0: handled (unit checks
  rerun; 0 duplicates and 0 out-of-grid rows in the real tables).
- Lengen variants: computed as described (centre m_noL / m_all); see R7 for the sd.
- Run bootstrap: correct for physics-sample noise (independent 0.0913 vs 0.09; split-half 0.088).
- Production rule and S1 previews reproduced (sect. 3.1-3.2 of STATS.md; my independent code reproduces the primary for
  4147/5466/5053 to 3 decimals).
- Mock plumbing: like-for-like observed-side processing, star count (4203 = real n_target), grid, refine override,
  crn_seed, code path, bootstrap rule, seeds disjoint.

## REQUIRED fixes

R1. **Age-ceiling flag for 0.2-Gyr grids and grid tops** - posterior_lit.py:259.
    Change `ceil = a >= w.simulation_id.map(lim).values - 0.1 - 1e-6` to use the fit's own age step and the grid top:
    `step = float(np.round(np.min(np.diff(sorted(setup["ages"]))), 3))` (computed in main, passed to describe) and
    `top = np.minimum(w.simulation_id.map(lim).values - step, tmax); ceil = a >= top - 1e-6`.
    Why: Ying-iso grids have step 0.2 and limits 16.2, so the top kept age 16.0 is never counted (NGC4147_yingiso:
    0.0029 at 16.0, age_ceiling reported 0.0); M30_yingiso / M55_yingiso refits, which pile up at the ceiling, would get
    no ‡. Runs whose limit exceeds the grid top (47Tuc_DSEP4: 913 runs at 16.1, grid top 14.0) are also missed.
    Expected effect: no change for the W fits (step 0.1, limits 17.1 = top + 0.1); correct ‡ for the Ying-iso refits.
    Add a unit check with a 0.2-Gyr grid.

R2. **Paired bootstrap over runs** - posterior_lit.py:242 (describe) and 447-457 (main).
    Draw the multinomial counts ONCE per run universe in main (one array for runs_l, one for the prod universe) and pass
    them to every describe() call; keep each variant's bootstrap means and write, for every variant v, the MC sd of
    (mean_v - mean_prior) on the same resamples ("mc_sd_diff_vs_prior").
    Why: currently each variant consumes a new draw from one rng in variant order, so (i) variant differences (the rule
    range, the mock variant comparison) have no MC error, (ii) MC numbers depend on the variant list (refits have
    'oldbox' before 'prior'). Expected effect: MC sds change at the ~1e-3 Gyr level; paired differences become usable
    (they are much less noisy than absolute errors).

R3. **Mock pass/fail criteria that can detect the biases in question** - mock_check.py:44-68 and STATS.md sect. 4.3
    (lines 560-578) and the switching rule in sect. 3.5 (lines 491-495) / sect. 2 (lines 154-156).
    - C2: replace `|err| <= 0.5 sd` by `|err| <= 2 sqrt(MC^2 + 0.15^2)` (0.15 Gyr = the toy's conditional error sd for a
      truth at the prior centre, STATS 3.4 lines 466-467; ~0.38 Gyr at MC 0.12). BIASED up to twice that; FAIL beyond.
    - C1: informational only (the posterior sd over-covers by construction for a centred truth; toy mock rmse/sd 0.10-0.49).
    - C3: judge it on a no-prior variant (oldbox and prod: do the DATA recover mu0 within 0.075 and E within 0.0118?);
      the prior-variant C3 is vacuous because the prior is centred on the truth.
    - Variant decision: from R2's paired differences, call a variant better only if |err_v| < |err_prior| by more than
      2 paired MC sd in BOTH mocks, and say that A and B are correlated (148 shared runs, same CRN seed).
    - Line 26: rerun posterior_lit.py also when summary.json is older than posterior_lit.py (STATFIX will change it).
    Why: the current tolerances (C1 ~1.2-1.5 Gyr, C2 ~0.6-0.7 Gyr, BIASED up to ~1.3 Gyr) are 3-7 x the expected mock
    error scatter (~0.2 Gyr) and pass every bias under discussion (toy flat-side +0.3..+0.6; k2-k3 0.3 Gyr for 4147).
    Expected effect: a verdict that can actually fail; no new Slurm work.

R4. **Cheap mock extensions that test the prior's pull and the missing-truth-run case** (no new sCMDs; login node,
    after the mocks finish) - posterior_lit.py: add options `--centre-shift MU0_SD_UNITS,E_SD_UNITS` (shifts the prior
    centre used by the 'prior' variants) and `--drop-runs RUN[,RUN]`; mock_check.py: run and report
    (a) prior centre shifted by +1 and -1 sd in mu0 (and +-1 sd in E68), (b) the truth run removed.
    Why: the mock truth sits exactly at the prior centre (16.291 vs 16.2918; 0.022 vs 0.0223) and the truth run is in the
    sample, whereas the real KS-best cells sit 1.5-2.1 prior sd from the centre and the prior moves the real ages by
    +0.6..+0.9 Gyr (indep.py). Expected effect: a direct measurement of how much of the recovered age comes from the
    prior; the real-data bracket suggests ~1.0 Gyr per prior sd for 4147 and 5053 and ~0.5 for 5466
    ((14.88-14.14)/(0.054/0.075), (14.68-13.42)/(0.127/0.103), (12.26-11.66)/(0.125/0.096)).

R5. **Landscape like-for-like check, and stop claiming the mocks decide the cut** - mock_check.py (new informational
    block) and STATS.md 3.4 lines 461-464, 3.5 lines 490-495, 4.3 lines 579-584.
    Report for each mock next to the real NGC4147_W refit: best z, passing (run, age) counts at k = 2/3/4, the z-band
    weight shares and band ages (as tests_stat/cut_sensitivity.py), and the k2-k4 spread. Rewrite the text: a mock with W
    as the truth has no model misfit, so it cannot reproduce the marginal-cell plateau that causes the real cut
    sensitivity (5053: 93 % of the weight at z 2-3, best z +0.74); NGC 4147 also has the smallest rule range of the
    small-N fits (0.39 Gyr vs 1.30 / 1.48). The mocks test the estimator under a correct model; they do not decide k.
    Expected effect: no number changes; the decision about k is no longer delegated to a test that cannot make it.

R6. **Uncertainty statement and meaning of the primary** - STATS.md sect. 2 (lines 108-114, 116-121, 132-134, 150-156),
    posterior_lit.py:470-476 (primary text), collect_results.py:108 and 126-131 / 209-216 (table and notes).
    - Carry the rule range as an explicit uncertainty component in the headline: "age +- sd (posterior) +- MC (runs)
      +- rule (half-range of prior/k2/k4/eq/shift) [ladder ...]", and in results.md/png. Remove "the rule range is a
      property of the ABC kernel, not of the data" as a reason to keep it out: it is an estimator systematic of up to
      ~1 sd (5053 1.48 Gyr = 0.96 sd; 5466 1.30 Gyr = 1.36 sd; production-grid previews), the ABC tolerance dependence,
      and a reader must see it with the number.
    - Replace "In the toy ... its mean +- sd behaves like a calibrated 68 % interval over the prior ensemble" (line 133-134)
      by what the toy shows: coverage at a FIXED truth age (toy_model.py BASE t_true = 12.0, or 13.5; t* is not drawn from
      the age prior) averaged over physics and distance, in a model with a rigid one-dimensional valley, the prior
      evaluated at the KS-optimal distance, no misfit plateau, no CRN age tilt and no E dimension. On the real grids the
      cut alone moves the primary by up to 1.4 sd, so the sd is NOT a calibrated credible interval for the real fits.
    - State that "MC" is the physics-sample noise at a fixed CRN seed, null and data; the CRN-seed term (audit F07:
      removing it moves ages 0..+0.9 Gyr older) and the frontier truncation (R8) are not in the total.
    Expected effect: no change to the central values; honest totals (e.g. NGC 5053 14.14 +- 1.54 +- 0.10 +- 0.75 rule).

R7. **Lengen ladder counted twice** - posterior_lit.py:440 (prior_noL / prior_all) and STATS.md 1.7 (lines 102-104),
    sect. 2 (line 110-111).
    sd(mu0) already contains half the m_all - m_noL split in quadrature (lit_boxes/BOXES.md:45), and the bracket priors
    reuse that sd. Use `sd_c = sqrt(mu0_sd^2 - ((m_all - m_noL)/2)^2)` for prior_noL and prior_all (conditional-on-ladder
    priors); state that the adopted prior already marginalises the ladder, so the bracket is a sensitivity of the
    centre and is never added to the sd; for any multi-cluster combination, use sd_c per cluster and add the ladder ONCE
    as a fully correlated term. Expected effect (VERIFIED, statcheck/ladder_sd.py): brackets 14.19-14.98 (4147; now
    14.14-14.88), 13.58-15.03 (5053; now 13.42-14.68), 11.82-12.77 (5466; now 11.66-12.26).

R8. **Measure the minimiser's truncation of the prior** - posterior_lit.py (new diagnostic in describe/main; code as
    statcheck/frontier.py) and one rescoring test before freezing.
    (a) Write to summary.json, for the primary, the fraction of passing (run, age) and of the weight whose product-max
        cell has an unscored in-grid neighbour with a higher prior, and the mean age of those pairs vs the rest.
    (b) On one refit (NGC4147_W, when it finishes) continue the refine descent from each frontier pair's product-max
        cell with the objective f(KS) x prior instead of KS (same CRN, refine.py's neighbour machinery) until a local
        maximum, and recompute the primary. A few CPU-hours on Slurm (driver-owned; STATFIX schedules it).
    Why: production grids: 19.6 % / 29.7 % / 13.3 % of passing pairs (15.7 / 25.7 / 9.6 % of the weight) for 4147 / 5466
    / 5053 stop on the frontier, those pairs are 0.6-1.2 Gyr younger than the rest, so the primary is biased old by an
    unmeasured amount (>= ~0.03-0.05 Gyr from one lattice step, INFERRED). The mocks cannot see it (truth at the centre),
    and prior_prodcell cannot either (same scored cells). Expected effect: a measured correction; if > 0.1 Gyr, apply
    the product ascent to all refits.

R9. **Text corrections in STATS.md** -
    - sect. 5 line 627-628 (M15 DSEP4 "81 % of the weight in the top Gyr of its 15 Gyr grid"): its weight is at
      13.9-14.5 Gyr with 0 at 14.6-15.0 (production_lit/M15_DSEP4/hist_age.csv), so this is not an edge pile-up; reword.
    - sect. 1.5 / 2: say "coverage at fixed t*" wherever "Bayesian coverage"/"prior ensemble" is claimed for the toy
      (STATS 3.4 line 246 "ens: ... Bayesian coverage").
    - sect. 2 Reason 1 ("the Gaussian prior gives near-nominal coverage in every scenario"): add "of the toy".

## Optional suggestions
O1. A misspecified mock (the one test that can speak to k): generate the truth catalogue with one generator ingredient
    changed (e.g. binary fraction 0.02 -> 0.10, or the PDMF slope, or field contamination) and fit it with the unchanged
    model, so the best z is > 0 and a marginal plateau forms, with the truth age known.
O2. A second crn_seed on a subset (e.g. the 150 mock runs of the NGC4147_W refit) to put a number on the CRN-seed term.
O3. Report the profile-vs-marginal sensitivity (max vs sum over scored cells: -0.11 / -0.20 / -0.18 Gyr for 4147 /
    5466 / 5053) and the prior-width sensitivity (sd(mu0) x 0.8: up to +0.35 Gyr) as robustness rows.
O4. posterior_lit: warn when runs lack ages below their limit (currently ~0.2 % of pairs, model-side gaps).
O5. collect_results.py:116-118: show variants with no passing cell in the rule column ("k2: none" for 47Tuc_DSEP4 and
    M15_DSEP4) instead of silently narrowing the range; add the total (sd (+) MC) column that STATS sect. 2 promises.
O6. posterior_lit.py:253-258: compute the edge-truncation test at each variant's own prior centre (noL / all).
O7. A tolerance curve (k = 2, 2.5, 3, 3.5, 4) per fit with n_eff and MC: ABC theory favours the smallest tolerance
    that MC allows; k = 2 is not usable yet for NGC 5053 (n_eff 14, MC 0.49) or M30/47 Tuc W (n_eff 6 / 3), so more runs
    (or K x N rescoring) would be needed to take that limit.
O8. The toy could draw t* from the uniform age prior (true Bayesian coverage) and let (mu, E) trade off against KS at
    fixed (run, age), so the minimiser-truncation effect (R8) can be studied cheaply.

END OF REPORT
