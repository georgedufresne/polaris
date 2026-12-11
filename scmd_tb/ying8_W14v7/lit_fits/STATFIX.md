# STATFIX: applying STATCHECK.md fixes (started 2026-12-11)

Report written incrementally. "Verified" = run/checked here; "inferred" = reasoning not executed.

## 0. State at start (VERIFIED, 2026-12-11 ~02:55)
- No refit or mock has run yet: `fits/` holds only the NGC4147_W setup; `mock/A_refined`, `mock/B_refined` hold only the
  `code` link; driver.log last line "02:50:41 STATFIX: starting". The driver starts the mocks only once STATS_FINAL.json
  exists (driver/run_campaign.sh:348-349) and runs `posterior_lit.py` + `mock_check.py` on them (lines 203-210, 258-266).
  So every fix below can only be validated on the production grids (S1 previews), unit checks and stand-ins.
- Backups of the files before any change: `statfix/orig/` (posterior_lit.py, collect_results.py, mock_check.py,
  STATS.md, results.md, results.csv) and `statfix/prod_before/<FIT>/summary.json` (the 12 production_lit summaries).
- Mock set-ups (`mock/A`, `mock/B`): NOT changed (no REQUIRED fix touches them: R3-R5 change mock_check.py and
  posterior_lit.py only; O1, a misspecified mock, needs new sCMDs on Slurm and is not done). READY files left as they are.

## 1. posterior_lit.py changes (done 2026-12-11 ~03:20; backup of the old file: statfix/orig/posterior_lit.py)
- R1 (VERIFIED below, sect. 4): ceiling flag now `a >= min(limit - step, grid top)` with step = the fit's own age step
  (`age_step(setup)`; posterior_lit.py `describe`, comment "top kept age of each run").
- R2: `BootCounts` draws the multinomial counts ONCE per run universe from a fresh rng(BOOT_SEED); every variant on the
  same universe reuses them; describe returns the per-resample means; main writes `diff_vs_prior` and
  `mc_sd_diff_vs_prior` (paired) for every variant on the prior's universe (None for prod/prior_allruns when their
  universe differs). MC numbers no longer depend on the variant list.
- R4: options `--centre-shift A,B` (prior centre moved by A sd(mu0), B sd(E68); ladder ends and flat box move along;
  `shifted_prior`) and `--drop-runs RUN,...` (rows removed before anything else). Recorded in summary.json
  (`centre_shift_sd`, `dropped_runs`).
- R6: summary.json `primary` now carries `rule_min/rule_max/rule_half_range/rule_variants/rule_variants_without_cells`,
  `total_sd_with_rule`, `not_in_total` and the text "age ± sd (posterior) ± MC (runs) ± rule (half-range a..b) [ladder]".
- R7: `ladder_sd(pr)` = sqrt(sd_mu0^2 - ((m_all - m_noL)/2)^2); prior_noL / prior_all use it (`prior_at`), and their
  edge-truncation test uses their own centre/sd (O6). summary.json `ladder` block records both sds.
- R8a: `frontier()` (statcheck/frontier.py logic, lattice steps = setup dm/ebv steps) for prior, prior_noL, prior_all ->
  summary.json `frontier` (+ an INFERRED one-step upper bound `age_mean_one_step_bound`: frontier weights x their
  neighbour's prior gain at unchanged KS).
- O3: variants `prior_sum` (marginal over the scored cells) and `prior_sd08` (sd(mu0) x 0.8). O4: `age_gaps` block +
  warning. O7: `tolerance_curve` (k 2, 2.5, 3, 3.5, 4 with n_eff and MC on the shared resamples).
- First check, production NGC 4147 W (`statfix/test_4147/`, 26.5 s): production reproduces (max |diff| 4.4e-16);
  primary 14.52 ± 1.46 ± 0.09 (MC) ± 0.25 (rule 14.22..14.71) [ladder 14.19..14.98 with sd_c; was 14.14..14.88];
  frontier 1533/7838 pairs (0.196), weight 0.157, ages 13.71 vs 14.67 (= STATCHECK's statcheck/frontier.py exactly);
  one-step bound 14.465 (-0.05); prior_sum 14.40 (= STATCHECK 14.404); prior_sd08 14.77 (+0.25); tolerance curve
  14.22/14.40/14.52/14.57/14.60 (n_eff 87/139/177/203/218, MC 0.14/0.10/0.09/0.08/0.08); paired MC sd of
  (variant - prior): k2 0.064, k4 0.014, eq 0.047, shift 0.029, noL 0.015, all 0.023, prodcell 0.002 (vs ~0.09-0.14
  unpaired); 118 runs lack 161 of 89,453 pairs below their limit (= STATCHECK age_gaps.py).

## 2. Validation A: the 12 production fits after the changes (VERIFIED; logs `statfix/logs/prod_<FIT>.log`, outputs
`production_lit/<FIT>/summary.json`, comparison `statfix/compare_before_after.py` -> `statfix/compare_before_after.json`)
- **Production reproduced exactly in all 12**: max |diff| vs the production posterior_summary.csv 4.4e-16..1.8e-15,
  `reproduces` True (same as STATS.md 3.1).
- **S1 previews / primary unchanged**: every variant whose definition did not change has an identical age mean and sd
  (|diff| < 1e-12): prior, box, prod, k2, k4, eq, shift, dgauss, prodcell in all 12 fits (so STATS.md 3.2 still holds
  for them). Only these changed, as intended:
  - prior_noL / prior_all (R7, conditional sd). Brackets before -> after: NGC4147_W 14.14..14.88 -> 14.19..14.98;
    NGC5053_W 13.42..14.68 -> 13.57..15.02; NGC5466_W 11.66..12.26 -> 11.82..12.78 (STATCHECK predicted 14.19-14.98,
    13.58-15.03, 11.82-12.77: agree to <= 0.01); NGC4147_yingiso 12.76..13.07 -> 12.81..13.18; M15_yingiso
    12.41..12.58 -> prior_noL 12.50, prior_all 12.70 (bracket incl. adopted 12.50..12.70); NGC6362_W 12.14..12.55 ->
    12.12..12.56; M55_W 16.00..16.09 -> 16.01..16.11; M30_W 16.44..16.48 -> 16.43..16.48; M15_W, M15_DSEP4, 47 Tuc
    <= 0.006 Gyr. Flag changes from the per-variant truncation test (O6): M30_W prior_noL '*' -> '', NGC4147_W prior_all
    '*' -> '', NGC5466_W prior_noL '*' -> ''.
  - age_ceiling (R1): NGC4147_yingiso prior 0.0000 -> 0.0029 (0.2-Gyr grid: the top kept age 16.0 is now counted; prod
    0.0016, prior_eq 0.0077, prior_k4 0.0053), M15/47 Tuc DSEP4 (grid top 15.0/14.0 below the run limits) k4/shift/
    dgauss 0.0004-0.0026. No flag changes (all < 0.05). W fits with step 0.1: unchanged, as STATCHECK expected.
  - MC sds (R2, paired draws): changes <= 0.016 Gyr except NGC5466_W prior_all 0.116 -> 0.196, which is the R7 change
    (n_eff of that variant falls to 20 with the narrower sd), not the pairing. Primary MC unchanged at 2 decimals in
    every fit except 47Tuc_W 0.06 -> 0.05.
- New headline (primary ± sd ± MC ± rule half-range [ladder]); production grids, all VERIFIED outputs:
  | fit | primary | rule range (none = no cell) | ladder (sd_c) | frontier weight (age frontier vs rest; one-step bound) |
  |---|---|---|---|---|
  | M15_DSEP4 | 14.19 ± 0.18 ± 0.05 ± 0.09 | 14.00..14.19 (k2 none) | 14.18..14.19 | 0.140 (14.37 vs 14.16; 14.199) |
  | M15_W | 15.71 ± 0.25 ± 0.02 ± 0.11 ‡ | 15.61..15.84 | 15.70..15.72 | 0.033 (15.62 vs 15.72; 15.712) |
  | M15_yingiso | 12.50 ± 0.49 ± 0.03 ± 0.10 | 12.37..12.58 | 12.50..12.70 | 0.298 (12.43 vs 12.53; 12.484) |
  | M30_W (preview) | 16.46 ± 0.34 ± 0.04 ± 0.06 * | 16.34..16.46 | 16.43..16.48 | 0.029 (16.33 vs 16.47; 16.462) |
  | M55_W (preview) | 16.05 ± 0.70 ± 0.04 ± 0.02 * | 16.02..16.06 | 16.01..16.11 | 0.139 (15.77 vs 16.10; 16.032) |
  | NGC4147_W (preview) | 14.52 ± 1.46 ± 0.09 ± 0.25 * | 14.22..14.71 | 14.19..14.98 | 0.157 (13.71 vs 14.67; 14.465) |
  | NGC4147_yingiso (preview) | 12.90 ± 0.89 ± 0.05 ± 0.36 * | 12.62..13.33 | 12.81..13.18 | 0.372 (12.57 vs 13.09; 12.849) |
  | NGC5053_W (preview) | 14.14 ± 1.54 ± 0.10 ± 0.75 * | 12.66..14.16 | 13.57..15.02 | 0.096 (13.04 vs 14.25; 14.105) |
  | NGC5466_W (preview) | 11.93 ± 0.96 ± 0.08 ± 0.65 * | 11.36..12.66 | 11.82..12.78 | 0.257 (11.47 vs 12.10; 11.899) |
  | NGC6362_W | 12.35 ± 0.88 ± 0.02 ± 0.03 | 12.34..12.39 | 12.12..12.56 | 0.203 (12.40 vs 12.33; 12.351) |
  | 47Tuc_DSEP4 | 11.64 ± 0.70 ± 0.17 ± 0.14 | 11.64..11.93 (k2 none) | 11.62..11.67 | 0.096 (11.22 vs 11.69; 11.618) |
  | 47Tuc_W | 11.88 ± 0.55 ± 0.05 ± 0.28 | 11.59..12.15 | 11.87..11.90 | 0.161 (11.49 vs 11.96; 11.860) |
  (Note the "rule half-range" of DSEP4 M15/47 Tuc is over the variants that HAVE cells; k = 2 admits none.)

## 3. mock_check.py rewritten (R3, R4, R5; old file statfix/orig/mock_check.py). Mock set-ups NOT changed (READY kept).
- R3: C1 informational; C2 |err| <= 2 tol, tol = sqrt(MC^2 + 0.15^2), BIASED up to 4 tol, FAIL beyond; C3 judged on the
  no-prior variants prod (strict, whole grid) AND oldbox (the prior-variant C3 kept as information); per-variant
  `better_than_prior` = |err_prior| - |err_v| > 2 x paired MC sd (posterior_lit's mc_sd_diff_vs_prior);
  `combine()` writes `mock/variant_decision.json` once >= 2 mocks are checked: `candidates` = rule alternatives
  (k2, k4, eq, shift, dgauss, sum, prodcell; not the ladder ends or no-prior variants) better in EVERY mock, with the
  note that A and B share 148/150 runs and the CRN seed. posterior_lit is rerun when summary.json is older than
  posterior_lit.py (`fresh()`).
- R4: for each mock, posterior_lit.py runs into `<mock>_refined/posterior_lit_tests/<tag>` with the prior centre at
  +-1 sd(mu0) and +-1 sd(E68) (`--centre-shift=A,B`) and with the truth run dropped (`--drop-runs`); mock_check.json
  `prior_pull_and_missing_run` has the ages, errors and dage_per_sd_mu0 / dage_per_sd_E.
- R5: mock_check.json `landscape` = best z, passing (run, age) counts at k = 2/3/4, z-band weights/ages, k2-k4 spread for
  the mock and for the real NGC 4147 W fit (lit_fits refit when finished, else the production grid). Informational.
- Test (VERIFIED) on stand-ins `statfix/stubA_refined`, `statfix/stubB_refined` (the production NGC 4147 W rows of the
  mocks' 150 runs, 147 present; truth.json of A / B; i.e. REAL data with a fake truth, so FAIL is the right answer):
  - A: VERDICT FAIL (C2 |err| 2.59 > 2 tol 0.63; C3-data FAIL: prod dmu0 +0.088 > 0.075, dE -0.0143); B: FAIL (|err| 1.09 >
    0.63). Full run 1 min 43 s incl. 6 posterior_lit runs, rerun with cached summaries 34 s.
  - Prior's pull on this 150-run table: centre +1 / -1 sd(mu0) -> 13.54 / 15.47 Gyr, i.e. **-0.96 Gyr per prior sd in
    mu0** (STATCHECK's real-data estimate ~1.0 for 4147); E68 +-1 sd -> 14.10 / 14.88 (-0.39 per sd); truth run dropped
    -> 14.59 (unchanged: it carries little weight in the real data).
  - Landscape: stand-in best z +0.08, passing pairs k2/3/4 356/1069/1969 of 13,349, k2-k4 spread 0.40; real production
    grid best z -0.51, 2762/7838/13540 of 89,292, spread 0.39; k = 3 band weights 0.06/0.44/0.50 vs 0.07/0.42/0.51.
  - Paired decision works: k2 is 0.33 Gyr closer to the fake truth than the primary in A but its paired MC sd is
    0.223 (n_eff small), so it is not called better (needs > 0.45); `combine()` tested in `statfix/combtest/` (no
    candidates; first version listed prod/box/prior_noL as "better", fixed to restrict candidates to rule alternatives).
  - Bug found and fixed in the test: `--centre-shift -1,0` was parsed as an option; now passed as `--centre-shift=-1,0`.

## 4. Validation B: unit checks (VERIFIED)
- Original checks rerun (path-only copy `statfix/unit_checks_rerun.py` -> `statfix/unit_checks_rerun.json`, log
  `statfix/logs/unit_checks_rerun.log`, 86 s): baseline 14.479 ± 1.494 (= STATS.md 3.3), ALL_PASS true, re-implementation
  vs posterior.weigh 2.6e-09.
  - **Bug found by the first rerun and fixed**: my new `prior_sum` variant counted duplicated rows twice (duplicate-row
    check: 0.0557 Gyr) and summed in row order (shuffled rows: MC sds equal only to 2e-16, so the exact-equality check
    failed). Fix (posterior_lit.py `variant`, mode "sum"): one term per cell (highest score), canonical sort before the
    group sum. After the fix: duplicate-row max diff 0.0, shuffled 0.0, MC sds exactly equal. The real tables have 0
    duplicate cells (STATCHECK indep.py), so production prior_sum numbers are unaffected.
- New checks (`statfix/unit_checks_statfix.py` -> `statfix/unit_checks_statfix.json`, 83 s), ALL_PASS true:
  - R1, 0.2-Gyr grid (200 runs of the NGC 4147 Ying-iso table, all with limit 16.2): ceiling weight 0.003774 = the
    independent recomputation (weight at age >= min(limit - 0.2, 16.0)); the old rule gives 0.0.
  - R2: counts reproducible and cached per universe; paired MC sd of (k4 - prior) 0.043581 and the prior's MC 0.216861
    = an independent recomputation from the weighted tables to < 1e-9 (150-run subset).
  - R4: `--centre-shift=0,0` changes nothing (max diff 0.0); +1 sd moves the centre by exactly sd(mu0) = 0.07485;
    ages at +1 / -1 sd 13.38 / 15.60 (150-run subset; base 14.45); dropping 5 zero-weight runs: prior unchanged.
  - R7: sd_c = 0.069704 = sqrt(0.074852^2 - 0.027280^2), used by prior_noL with centre m_noL 16.31908.
  - R8a: on a fully scored synthetic 31 x 31 lattice (3 runs x 3 ages) the frontier count is 0 of 9; after removing the
    25 higher-prior neighbours of the chosen cells it is 9 of 9.
  - O3: all variants (incl. prior_sum) unchanged by 30 % duplicated rows.

## 5. R8b: product ascent, MEASURED on a sample, login node (no Slurm; `statfix/ascent/ascent.py`)
STATCHECK asked for a Slurm rescoring of all frontier pairs. Slurm is not mine to use, and the ascent turned out to cost
only 0.5-7 s per pair, so I measured it on a probability-proportional-to-weight sample (with replacement) of the
primary's frontier pairs plus a control sample of the other pairs, on the PRODUCTION grids (the refits have not run).
Method: from each sampled pair's product-max cell, hill-climb on the fit's lattice (mu 0.01, E 0.001, inside the grid)
with the primary's own objective f(KS) x prior (0 above the 3-sd cut); table cells keep their KS, new cells are scored
exactly as refine.py does (CRN replay `make(RandomState(crn_seed), mu, E)` -> `ctx.stage3`, frozen code). Gain g =
objective at the local maximum / at the start. Corrected primary = Hansen-Hurwitz estimate (weights x g, ages fixed),
bootstrap over the sampled pairs. Chunks <= 4 min; resumable (`results.jsonl`).
- NGC4147_W (production grid; `statfix/ascent/NGC4147_W_n200/summary.json`, 200 frontier draws + 40 controls, 729 new
  cells, 530 s): 19.5 % of frontier draws move (<= 3 steps), mean g 1.052 (median 1.0, max 1.92); controls never move.
  **Corrected primary 14.510 ± 0.018 vs 14.516: shift -0.006 ± 0.018 Gyr.** (A first 40-draw sample,
  `statfix/ascent/NGC4147_W/summary.json`: -0.048 ± 0.038, consistent.) 4 cells unscorable (non-finite model
  magnitudes; `ValueError` in ast.py, the production refinement would fail on them too) -> treated as KS = inf.
- NGC5466_W (largest frontier share, 25.7 % of the weight; `statfix/ascent/NGC5466_W_n120/summary.json`, 120 + 30 draws,
  566 new cells): 36.7 % of frontier draws move (<= 2 steps), mean g 1.127 (max 3.47); controls never move.
  **Corrected 11.904 ± 0.015 vs 11.934: shift -0.030 ± 0.015 Gyr.**
- Verdict (VERIFIED for these two production grids): the minimiser's truncation of the prior biases the primary OLD,
  as STATCHECK inferred, but by only 0.006-0.03 Gyr (2-sigma bound <= 0.06), well below the 0.1-Gyr threshold
  STATCHECK set for applying the product ascent to all fits. The INFERRED one-step bound in posterior_lit
  (14.465 / 11.899, i.e. -0.05 / -0.035) is a fair upper estimate. Not applied to the refits. INFERRED: the refits use
  the same keep-12 + KS descent on a wider grid, so the effect should be of the same size; `ascent.py REFINED_DIR CLUSTER
  FIT --tag _x` can check any refit on the login node in ~10 min (chunks of `--seconds 220`).

## 6. collect_results.py (R6, O5) and the regenerated results (VERIFIED)
- Changes: headline column "literature prior ± sd ± MC ± rule" and "total" = sd ⊕ MC ⊕ rule; rule-range column says
  "(k2: none)" when a variant admits no cell (47Tuc_DSEP4, M15_DSEP4) instead of silently narrowing; robustness table
  adds prior_sum, prior_sd08, dgauss and the frontier column (weight, frontier vs rest age, one-step bound); header and
  PNG notes say what MC is, that the sd is not a calibrated interval, what is NOT in the total (CRN seed, frontier), and
  that the ladder uses the conditional sd and is never added to a cluster's sd.
- After the prior_sum fix all 12 production summaries were regenerated once more (`statfix/logs/prod_*.log`, all
  `reproduces True`); `statfix/compare_before_after.py` output identical to sect. 2. `collect_results.py` (7.6 s, no
  reruns needed) -> results.csv/.md/results_table.png, 12 of 15 fits with a primary (3 pending refits). PNG checked by eye.

## 7. STATS.md text changes (R3, R5, R6, R7, R9; backup statfix/orig/STATS.md)
- STATS.md:6 revision note. 1.6 table row (line 99): the frontier effect and its measured size (sect. 5 here).
- 1.7 (from line 108): ladder already marginalised by the adopted sd; brackets use sd_c (line 112); never added to a
  cluster's sd; multi-cluster rule (sd_c + ladder once, fully correlated); prior-width sensitivity (prior_sd08 +0.25 /
  +0.32 / +0.26 for 4147 / 5053 / 5466).
- 2: headline is now mean ± sd ± MC ± rule, total = sd ⊕ MC ⊕ rule; Reason 1 says "in the toy, coverage at a FIXED truth
  age"; Reason 4 says what MC contains and that variant differences are now paired; the "calibrated 68 % interval over
  the prior ensemble" sentence replaced by what the toy shows and "the sd is NOT a calibrated credible interval for the
  real fits" (line 157); the rule-range paragraph (line 178) makes ± rule an explicit component, removes "property of the
  ABC kernel, not of the data", says the mocks cannot decide k, adds the tolerance curve and the n_eff limits of k = 2,
  and lists the new robustness rows (prior_sum -0.11 / -0.20 / -0.18; prior_sd08).
- 3.4: "ens" = coverage at fixed t* (line 282), not Bayesian coverage; "the mocks are the test for that" replaced.
- 3.5: decision bullets rewritten (line 532): k = 3 kept, ± rule reported, the mocks do NOT decide k (no misfit plateau),
  NGC 4147 has the smallest rule range (0.39 vs 1.30 / 1.48), a misspecified mock (O1) would be needed.
- 4.3 (line 605): revised criteria as implemented, variant comparison with paired MC, the R4 extensions and the
  landscape block; "what the mocks can and cannot show" updated. 4.4: STATFIX status line.
- 5: table regenerated from results.csv (primary ± sd ± MC ± rule, total, ladder with sd_c); M15 DSEP4 reworded (line
  695-696: weight at 13.9-14.5 Gyr, 0 at 14.6-15.0, not an edge pile-up; VERIFIED from production_lit/M15_DSEP4/
  hist_age.csv); NGC 6362 ladder 12.12-12.56.
- 6: new interfaces; open items 1, 2, 6 updated. Grep check: no remaining "prior ensemble", "calibrated 68",
  "toy-calibrated", "Let the mocks", "not of the data".

## 8. What was NOT done, and why
- R8b as specified (Slurm rescoring of ALL frontier pairs): not done; I may not submit Slurm jobs. Replaced by the
  sampled login-node measurement (sect. 5), whose result (<= 0.03 Gyr) is below STATCHECK's 0.1-Gyr action threshold, so
  no full rescoring is needed. INFERRED (not measured) for the refits' wider grids.
- O1 (misspecified mock), O2 (second CRN seed), O8 (toy with t* from the age prior): need new sCMDs / a toy redesign;
  not cheap; listed as open items in STATS.md sect. 6. The CRN-seed term therefore remains unquantified and outside
  every total (stated in results.md, the PNG notes and summary.json "not_in_total").
- Mock set-ups unchanged (no fix required it): READY files untouched, so no re-verification was needed.
- No git commit / polaris push: CONTEXT.md says the driver backs up code (it runs polaris/push_code.sh).

## 9. Files changed / created (all inside lit_fits/)
- Changed: posterior_lit.py, collect_results.py, mock_check.py, STATS.md, results.csv/.md/results_table.png,
  production_lit/<12 FITs>/* (regenerated).
- Created: STATFIX.md, STATS_FINAL.json, statfix/ (orig/ backups, prod_before/, compare_before_after.py/.json,
  unit_checks_rerun.py/.json, unit_checks_statfix.py/.json, unit_dir/, unit_dir2/, stubA_refined/, stubB_refined/,
  combtest/, test_4147/, ascent/ascent.py + NGC4147_W, NGC4147_W_n200, NGC5466_W_n120 results, logs/).

## 10. Summary
Every REQUIRED fix R1-R9 is applied; the optional ones done are O3-O7. Validation, all VERIFIED:
- All 12 production posteriors are still reproduced exactly (max |diff| <= 1.8e-15).
- The S1 previews and primary centres are unchanged. Only the intended quantities changed: ladder brackets (R7),
  ceiling weights on 0.2-Gyr and short grids (R1), and MC sds at <= 0.016.
- Original unit checks: ALL_PASS. New checks: ALL_PASS, after fixing a duplicate-row bug in the new prior_sum variant.
- The new mock_check.py correctly returns FAIL on real-data stand-ins.
- The measured minimiser truncation is -0.006 ± 0.018 Gyr (NGC 4147 W) and -0.030 ± 0.015 Gyr (NGC 5466 W).
- Headline numbers now carry ± rule. For example, NGC 5053 14.14 ± 1.54 ± 0.10 ± 0.75 and NGC 5466 11.93 ± 0.96 ±
  0.08 ± 0.65 (production-grid previews; refits pending).

END OF REPORT
