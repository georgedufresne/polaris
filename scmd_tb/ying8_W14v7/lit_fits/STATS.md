# STATS.md: statistics of the literature-box refits (statistics agent report)

Started 2026-12-11. Agent: statistics owner (posterior_lit.py, collect_results.py, mock_check.py, mocks).
Appended as results come in. "VERIFIED" = computed/checked by me in this session; "INFERRED" = reasoning, not checked.

**Revised 2026-12-11 by STATFIX** after the independent review `STATCHECK.md` (fixes R1-R9 and O3-O7; record and new
validation numbers in `STATFIX.md`). Changed: the uncertainty statement (sect. 2: ± rule as an explicit component; the
toy is not a calibration of the real fits), the ladder bracket (sect. 1.7: conditional sd, no double counting), the
mock criteria and what the mocks can decide (sect. 3.4, 3.5, 4.3), the M15 DSEP4 reading (sect. 5), and the measured
minimiser truncation (sect. 1.6). Central values of the primary are unchanged.

## 1. The statistical model, exactly as implemented (VERIFIED by reading the frozen code unless marked)

Code: frozen `scmd_tb/m15_final_W14v7_1000/code/isochronetoolbox/scmd/` (pipeline.py, ast.py, stats.py, bootstrap.py,
posterior.py), `scmd_tb/ks_refine/refine.py`, statistics `scmd_tb/ying8_W14v7/ying8_statistics.py` (= `lit_fits/lit_statistics.py`
+ env LIT_VAR). The `m15_grid_d4/code` copy of posterior.py that the statistics scripts import is byte-identical (diff, VERIFIED).

### 1.1 Objects
- **Data D**: the observed fit stars in the KS window (F606W-F814W, F606W): NGC 4147 N = 4203, NGC 5053 2014, NGC 5466
  3215, NGC 6362 6300, M55 6206, M30 8441, M15 32085, 47 Tuc 47418 (n_observed in each bootstrap_2d_ks_results.csv).
  For the ying8 fits D = raw ACS photometry -> colour zero-point map removed (zp_correct) -> ridge traced through the data
  -> stars within ridge_width (pipeline.py:302-330).
- **Run r**: one Monte Carlo set of stellar-physics inputs theta_r (var file `varfeh<tag>.<run>`: [Fe/H], Y, [alpha/Fe],
  mixing length, ... drawn from Ying 2025 Table 4). The runs are i.i.d. draws from the physics prior pi(theta); every run
  has the same a-priori weight, so a sum over runs is a Monte Carlo estimate of an integral over pi(theta).
- **Age t**: uniform grid (W 8.0-17.0 in 0.1; Ying iso 8-16 in 0.2): a flat prior on the grid, cut at the run's age
  limit (rows with t >= limit(r) are dropped; age_limits.json, ying8_statistics.py:34).
- **(mu, E)**: mu = apparent F606W modulus, E = E(F606W-F814W) = E68 (reddening "evi": colour shift, DM on F606W).
  Stage-1 grid dm_grid x ebv_grid (0.01 x 0.01; 47 Tuc/M15 DSEP4 E step 0.005), refined in E steps of 0.001.
- **Cell c = (r, t, mu, E)** and its **(run, age)** pair (r, t). A **fit** = all runs x ages x (mu, E) cells.
- **sCMD S_c**: an N-star synthetic catalogue (pipeline.py:371-386; ast.py:444-577): PDMF masses, binaries, AST
  completeness and errors by radius (radii from the raw photometry), its own ridge traced and cut with the data's
  settings. **CRN**: every cell of every run and age is drawn from RandomState(crn_seed = 20261025) (pipeline.py:256-260),
  so cells differ only by their parameters.
- **2D KS** KS(c) = 95th percentile, over the observed points, of |ECDF_D - ECDF_S| (single quadrant, bluer and brighter;
  ECDF_S interpolated, 0 outside its hull) (stats.py:145-157). Two-sample, equal N. ("Percentile": the q = 95 of the
  pointwise differences, not a p-value.)

### 1.2 The minimiser (which cells get a KS)
- Stage 1: every (mu, E) node of the stage-1 grid is drawn for each (r, t). Stage 2: fixed-bandwidth KDE JS distance to D;
  the `keep` = 12 best by JS go to stage 3 (KS) (pipeline.py:398-431).
- KS refinement (refine.py:7-12, 99-111): per (r, t), 8-neighbour descent on KS over the (mu, E) grid with E step 0.001,
  started from the previous age's optimum or the lowest-KS stage-2 cell, stopping at a local minimum; every evaluated cell
  is kept; merge = grid rows + refine rows, duplicates (same r, t, mu, E) dropped keeping the first.
- So the table holds, per (r, t), 12 stage-2 cells plus the descent path, and **min over the table ~ the profile
  min_{mu,E} KS(r, t, mu, E)**, found by a local search on one noisy (CRN) surface. Stage 2 alone misses the KS minimum
  (refine.py:4-6: run 10392 at 13.6 Gyr, kept cells KS 0.050-0.084, true minimum 0.0150); the descent is local, so a
  distant second minimum can be missed (INFERRED; not measured).

### 1.3 The bootstrap null (what it is a null of)
bootstrap.py:65-101 with fresh_reference = True and resample_ast = True (every fit's bootstrap_summary.json, VERIFIED):
at ONE cell c* (the overall lowest-KS row of the table), 10,000 realisations i: reference = a fresh N-star sCMD of c*
(RandomState(2,000,000 + i), full AST set) standing in for the data; realisation = an sCMD of c* (RandomState(i)) with
its error model built from an AST resample (RandomState(1,000,000 + i)); score = KS(reference, realisation).
**It is the sampling distribution of KS when the data are a draw from the model at a fixed, known cell** (H0: the model
at c* is exactly right), with no optimisation over (mu, E), runs or ages. Measured (ddof 0): NGC 4147 mean m0 = 0.01538,
sd s0 = 0.00535; NGC 4147 Ying-iso 0.01545/0.00534; NGC 5053 0.02183/0.00771; NGC 5466 0.01724/0.00612; NGC 6362
0.01248/0.00435; M55 0.01258/0.00447; M30 0.01124/0.00384; M15 DSEP4 0.00761/0.00258; M15 W 0.00770/0.00261; M15 Ying-iso
0.00766/0.00260; 47 Tuc DSEP4 0.00538/0.00174; 47 Tuc W 0.00540/0.00176 (bootstrap_summary.json). s0 x sqrt(N) =
0.35 (ying8), 0.38 (47 Tuc), 0.47 (M15) and it does not depend on the isochrones (F67).
Two halves: the data-side and model-side sampling noise are each ~s0/sqrt(2) (equal N); the measured per-cell model noise
(KS of one cell over seeds) is ~0.0035 = 0.65 s0 for NGC 4147 (tests/ks_noise; audit CONTEXT), consistent with s0/sqrt(2).

### 1.4 The production posterior rule ("strict"; posterior.py:129-163)
1. keep rows with KS <= m0 + 3 s0 (the **3-sd cut**; m0, s0 of the null, ddof 0);
2. give each kept row f(KS) = Gaussian KDE (Scott bandwidth) of the 10,000 null values at its KS (**null-KDE weight**);
3. per (r, t), keep the kept row with the lowest KS (**best cell per (run, age)**: (mu, E) is profiled, not marginalised);
4. w(r, t) = f / sum f; age, [Fe/H], mu, E, Y, [alpha/Fe], mixing length = weighted histograms on fixed bins;
   mean/median/mode/p16/p84/sd from the histogram (posterior.py:76-95; the reported "age +- sd" = histogram mean +- sd).

So p_prod(t) proportional to sum_r 1[KS_min(r,t) <= m0 + 3 s0] f(KS_min(r,t)).

### 1.5 What this object is
- The sum over runs is a correct Monte Carlo integral over the physics prior, and the uniform age grid is a flat age prior.
- **The weight is not a likelihood.** f is the density of the KS statistic under H0 at one cell; evaluating it at every
  cell's observed KS = an **ABC kernel** K(rho) on the distance rho = KS(D, one simulation of the cell), with bandwidth
  equal to the null width and a hard acceptance cut at +3 s0. (ABC posterior ~ prior x K(rho(D, S_theta)).) Its bandwidth is
  set by the absolute noise of ONE cell, most of which (the data half) is common to all cells, so it is wider than the
  noise of KS differences between cells that decides which cells the data prefer (F08: NGC 4147 difference noise
  0.0005-0.0016 vs s0 0.0053, i.e. 3-10x; M55 1.0-2.6x; NGC 5466 1.4-2.9x). A proper ABC kernel decreases with rho; f
  peaks at the null mode (z ~ -0.6) and is non-monotone below it, but capping it changes every age by <= 0.001 (F16).
- (mu, E) is **profiled** (minimised over the scored cells), not marginalised; with CRN the profile is the minimum of
  one noisy surface, so it carries a winner's curse.
- **Classification: an ABC-like, goodness-of-fit-filtered distribution over acceptable (run, age) cells** (kernel = null
  density truncated at +3 sd; one CRN simulation per cell; nuisance profiled). It is NOT a Bayesian posterior: there is
  no likelihood, the kernel width is not the comparison noise, and the result depends on an uncalibrated width (F16: equal
  weights move ages -0.14..+0.40 Gyr; Gaussian sd/sqrt2 moves NGC 4147 W 13.89 -> 12.82). Its sd measures the spread of
  acceptable (physics, age) cells = MC-physics volume x KS noise (F16), not a calibrated credible interval. When the best
  fit lies close to the cut (M15/47 Tuc z +1.44..+2.53) only a handful of runs carry it (F15: n_eff 2.9-19.8).

### 1.6 Each approximation and what it does (audit numbers; verified by the audit verifiers, not re-measured here)
| approximation | measured effect (audit) |
|---|---|
| one CRN draw per cell | per-cell model noise ~0.0035 (0.65 s0, NGC 4147); a common per-seed offset 0.3-0.8 s0 moves the whole surface (F07 impact (1)); CRN replay exact (F66). The CRN seed slightly favours young ages: slope of the seed bias -0.09 to -0.28 s0/Gyr (4147 W, 5053, M55); removing the seed noise moves ages 0 to +0.9 Gyr OLDER (F07 impact (b)) |
| profile by minimising a noisy surface (winner's curse) vs a null that is not minimised | overall best cell re-scored with 30 other seeds: +1.13 s0 (4147 W), +1.06 (4147 yi), +1.59 (6362), +0.54 (5053), +0.21 (5466), +0.08 (M55) (F07 fact); near-cut (run, age) cells -0.5..+0.7 s0, sign cluster-dependent; re-optimising (mu, E) with another seed lowers KS 0.5-0.9 s0, so the 3-sd cut acts like k ~ 2.3-3.5 (F07 impact) |
| null width vs comparison noise | above (F08); sharpening on the one-seed grids just picks CRN winners (n_eff 2-25, F08 impact (3)); needs K x N sCMDs |
| 3-sd cut + null-KDE weights | ages vs k = 2.0/2.5/3.0/3.5: 4147 W 13.63/13.81/13.89/13.94, 5053 11.91/12.93/13.27/13.35, 5466 10.91/11.14/11.36/11.63, 6362 12.48/12.46/12.47/12.49, M55 15.68/15.54/15.47/15.44, M30 16.48/16.40/16.36/16.31 (F07 impact kcurve.csv); equal weights -0.14..+0.40 (F16) |
| few effective runs (large N) | M15 DSEP4 12/500 runs, n_eff 11.0; M15 W 5/988, 2.9; 47 Tuc DSEP4 17/996, 10.4; 47 Tuc W 36/687, 19.8; M15 W 15.83 +- 0.14 (k 3) -> 15.09 +- 1.36 (k 5), shifted null 14.77 +- 1.52 (F15) |
| stage-2 keep-12 + local KS descent as the minimiser | stage 2 alone misses the KS minimum (refine.py:4-6); the descent only scores cells near the KS minimum, so with a prior the best product cell is chosen among those (BOXES.md sect. 6(b)); S1: production cell x prior = product-max cell within 0.03 Gyr (BOXES.md sect. 5). STATCHECK: 13-30 % of the passing (run, age) (10-26 % of the weight) stop with an unscored, higher-prior neighbour, and those pairs are younger, so the primary is biased OLD. STATFIX MEASURED it by continuing the search with f(KS) x prior (CRN replay) on PPS samples: NGC 4147 W -0.006 ± 0.018 Gyr, NGC 5466 W -0.030 ± 0.015 (production grids; STATFIX.md sect. 5). Below the 0.1-Gyr threshold: not corrected; summary.json "frontier" reports it per fit |
| flat boxes, grid edges, age ceiling | the old flat (Ying T4) boxes and the 17 Gyr ceiling set M55/M30/M15-W ages (F01, F06); 1 Gyr of ceiling = 0.4-0.85 Gyr of mean (F01) |

### 1.7 The literature prior (BOXES.md sect. 1; S1_scripts/preview.py:126-137)
pi(mu, E) = N(mu - 2.68 E; mu0, sd_mu0) x N(E; E68_c, sd_E68), E >= 0, with (mu0, sd_mu0, E68_c, sd_E68) per cluster from
BOXES.json/boxes_core.json (mu0 = (m_all + m_noL)/2). It is multiplied into the null-KDE weight of every passing row and the
best cell per (run, age) is the argmax of f(KS) x pi(mu, E). In the ABC reading this is the same kernel with the prior
pi(theta) x U(t) x pi(mu, E): the distance information enters as a prior density instead of a flat box. The truncation
at E = 0 only changes the prior's normalisation (a constant), because every grid has E >= 0. The flat literature box is
the +-3 sd parallelogram (implied mu0 within mu0 +- 3 sd, E68 within E68_c +- 3 sd, E >= 0) with flat weight. The
**Lengen ladder** systematic: the same prior centred on m_noL and on m_all (and the adopted mean) - a choice between
two distance ladders that moves all clusters together (lit_boxes/CRITIC.md W9). The adopted sd_mu0 already contains half
the m_all - m_noL split in quadrature (lit_boxes/BOXES.md:45), i.e. **the adopted prior already marginalises the
ladder**. The bracket priors therefore use the conditional sd sd_c = sqrt(sd_mu0^2 - ((m_all - m_noL)/2)^2)
(STATCHECK R7; until STATFIX they reused sd_mu0 and counted the ladder twice; brackets moved e.g. NGC 4147 W
14.14-14.88 -> 14.19-14.98, NGC 5053 13.42-14.68 -> 13.57-15.02, NGC 5466 11.66-12.26 -> 11.82-12.78). The bracket is a
sensitivity of the centre and is never added to a cluster's sd; in any multi-cluster combination use sd_c per cluster
and add the ladder ONCE as a fully correlated term. The primary is also sensitive to the prior WIDTH (variant
prior_sd08, sd_mu0 x 0.8: +0.25 Gyr for NGC 4147 W, +0.32 for NGC 5053, +0.26 for NGC 5466), because the KS minimum and the
literature distance disagree by ~1.5-2 prior sd and the prior pulls older.

## 2. The estimator we report for the refits (decision)

**Primary number: the literature-prior posterior ("prior" variant of `posterior_lit.py`): age = weighted mean +- sd of**
p(t) ~ sum_r max_{scored (mu,E) of (r,t), KS <= m0 + 3 s0} f(KS) x N(mu - 2.68 E; mu0, sd_mu0) x N(E; E68_c, sd_E68) (E >= 0),
**quoted as mean +- sd (posterior) +- MC (bootstrap over runs) +- rule (half of the rule range: the primary under the
cut k = 2 / 3 / 4, equal weights and the shifted null), total = sd (+) MC (+) rule, with the Lengen-ladder bracket
(prior centred on m_noL .. m_all, conditional sd sd_c) as a separate, common systematic, n_eff, and the flags * (>= 2 % weight on a grid edge
beyond which the prior still has > 1 % of its mass; E = 0 is a physical bound, never a truncation) and ‡ (>= 5 % weight
at the runs' age ceilings).** The median and 16-84 % interval are reported alongside. Implementation:
`lit_fits/posterior_lit.py` (variant "prior"; summary.json "primary").

Reasons (numbers from sect. 3):
1. Distance and reddening information enters as a prior density, not as a flat box. Along the age-distance valley
   (slope -10..-19 Gyr/mag) a flat box lets the KS weight drift to wherever the box edge or an asymmetric valley sends it.
   In the toy (sect. 3.4) the flat boxes are mis-calibrated: coverage of mean +- sd 0.63-0.98 and a bias of up to
   +1.33 Gyr (flat literature box, flat old side). In the toy (coverage at a FIXED truth age, averaged over physics and distance; sect. 3.4), the Gaussian prior gives
   near-nominal coverage in every toy scenario:
   0.674-0.742 for +-1 sd (nominal 0.683) and 0.948-0.968 for +-2 sd (nominal 0.954), with rmse/sd 0.88-1.00.
2. Everything else is the production rule (null-KDE kernel, 3-sd cut, profiled (mu, E), the MC sum over runs). That keeps
   continuity with every earlier fit and with S1's previews (reproduced, sect. 3.2). The alternatives do not help:
   - k = 2 or 4, equal weights and the shifted null move the toy results by <= 0.1 Gyr.
   - A sharper, likelihood-like kernel cannot be calibrated on one-seed grids (audit F08: per-cell model noise ~0.65 s0).
     In the toy it under-covers (0.62-0.66 with an asymmetric valley) and runs on n_eff ~25.
3. Mean +- sd, not the median, for comparability with production and with Ying's Table 7. The toy coverage of [p16, p84]
   is the same as that of mean +- sd (0.67-0.75).
4. The Monte Carlo error from resampling runs is validated. In the toy it predicts the true run-to-run scatter of the
   mean: 0.049 predicted vs 0.047 measured over 200 independent run sets of 1000. On the real NGC 4147 W grid an
   independent bootstrap gives 0.091 (STATCHECK) = posterior_lit's 0.09. It is the physics-sample noise at a FIXED CRN
   seed, null and data: it does not contain the CRN-seed term (audit F07: removing the seed noise moves ages 0..+0.9 Gyr
   older) or the minimiser truncation (sect. 1.6). Since STATFIX the resamples are drawn once per run universe and
   shared by all variants, so variant differences have a paired MC sd (summary.json "mc_sd_diff_vs_prior").

What the number is, honestly: an ABC-type distribution with the null-density kernel and profiled (mu, E), now with a
proper literature prior on (mu0, E68). It is not a likelihood-based posterior (sect. 1.5). The toy shows coverage at a
FIXED truth age (toy_model.py BASE t_true = 12.0, or 13.5; t* is not drawn from the age prior), averaged over physics and
distance, in a model with a rigid one-dimensional valley, the prior evaluated at the KS-optimal distance, no misfit
plateau, no CRN age tilt and no E dimension. On the real grids the cut alone moves the primary by up to 1.4 sd (sect.
3.5), so **the sd is NOT a calibrated credible interval for the real fits**: it is the spread of acceptable (physics,
age) cells, and the rule half-range is quoted next to it as an estimator systematic.

Known limitation (toy, sect. 3.4): a bias toward the flat side of an asymmetric KS valley. It is +0.31..+0.34 Gyr when
the old side is 4x flatter and +0.38..+0.46 Gyr when it is 8x flatter (0.3-0.4 sd). Every variant shares it: it is
smaller with equal weights (+0.23..+0.36) and larger with the shifted null (+0.37..+0.58), the old box (+0.39..+0.60)
and the flat literature box (+0.92..+1.33). The injection-recovery mocks (sect. 4) measure the estimator's bias under a CORRECT
model (W itself as the truth) on NGC 4147's W landscape; they contain no model misfit (sect. 4.3). The toy does not model: the E dimension, stage-2 misses, W's age-dependent misfit, the CRN seed's young
tilt (F07: removing it moves ages 0..+0.9 older), or correlation along age within a run.

Robustness reported with every fit (`posterior_lit.py` variants):
- prior_k2 / prior_k4, prior_eq, prior_shift;
- prior_dgauss (likelihood-like kernel, audit F16's sd/sqrt2 rule);
- prior_prodcell (the production cell x prior; S1 found <= 0.03 Gyr);
- oldbox (refits: strict rule in the old Ying box on the new grid), box (flat +-3 sd literature box), prod (strict
  rule, whole grid).

**Rule range (added after sect. 3.5).** On the real grids the primary depends on the cut much more than in the toy:
NGC 5053 12.66 / 14.14 / 14.09 and NGC 5466 11.36 / 11.93 / 12.66 for k = 2 / 3 / 4. The cause is marginal cells at
z 2-4, which are numerous, older on W's flat old side, and admitted by the fat-tailed null kernel. Every number is
therefore reported with its rule range (min..max of prior, k2, k4, eq, shift; "none" where a variant admits no cell) and
**its half-range as an explicit uncertainty component (± rule) of the headline**, e.g. NGC 5053 14.14 ± 1.54 ± 0.10 ±
0.75. It is an estimator systematic (the ABC tolerance dependence) of up to ~1 posterior sd on the production grids
(NGC 5053 1.50 Gyr = 0.97 sd; NGC 5466 1.30 Gyr = 1.36 sd), so a reader must see it with the number. The ladder is not
added (it is already inside sd_mu0, sect. 1.7). The mocks cannot decide k: with W as the truth there is no model misfit
and so no marginal-cell plateau (sect. 3.5, 4.3). ABC theory favours the smallest tolerance that the Monte Carlo allows
(summary.json "tolerance_curve", k = 2, 2.5, 3, 3.5, 4 with n_eff and MC); k = 2 is not usable yet for NGC 5053 (n_eff 14,
MC 0.49), M30 W (n_eff 6) or 47 Tuc W (n_eff 3): more runs or a K x N rescoring would be needed. Changing the primary's
rule is a decision for the user; mock/variant_decision.json lists rule alternatives that beat the primary by > 2 paired
MC sd in every mock (the two mocks are correlated).

Robustness rows added by STATFIX (summary.json, results.md): prior_sum ((mu, E) summed over the scored cells instead of
maximised: -0.11 / -0.20 / -0.18 Gyr for NGC 4147 / 5466 / 5053; a 0.1-0.2 Gyr profile-vs-marginal choice, the sum being
ill-defined on the non-uniform scored set), prior_sd08 (sd_mu0 x 0.8: +0.25 / +0.26 / +0.32), the frontier block
(sect. 1.6) and per-run age gaps (~0.2 % of pairs have no row below their limit: model-side gaps, warned).

## 3. Validation (all VERIFIED in this session)

### 3.1 The 12 production posteriors are reproduced exactly
`posterior_lit.py <production dir> <FIT> --out lit_fits/production_lit/<FIT>` (driver script `logs_stat/run_prod.sh`,
log `logs_stat/run_prod.log`) recomputes the production rule with `posterior.weigh` on the file's rows (age limits, the
production box of M15/47 Tuc, the scripts' bins and var files) and compares every number of the production
posterior_summary.csv (mean, median, mode, p16, p84, std, rows, runs for age, feh, dm, ebv, Y, afe, cmix):

| FIT | production file | max abs diff | reproduces | re-implemented strict rule (canonical tie-break) vs weigh, age |
|---|---|---|---|---|
| 47Tuc_DSEP4 | scmd_tb/tuc_final_mc_refined/posterior_strict_D17/posterior_summary.csv | 1.8e-15 | True | 6.2e-11 |
| 47Tuc_W | scmd_tb/tuc_final_W14v7_refined/posterior_strict_D17/posterior_summary.csv | 1.8e-15 | True | 2.6e-10 |
| M15_DSEP4 | scmd_tb/m15_final_mc_refined/posterior_strict_yingbox/posterior_summary.csv | 1.8e-15 | True | 2.1e-09 |
| M15_W | scmd_tb/m15_final_W14v7_1000_refined/posterior_strict_yingbox/posterior_summary.csv | 1.8e-15 | True | 7.0e-10 |
| M15_yingiso | scmd_tb/m15_final_yingiso_refined/posterior_strict/posterior_summary.csv | 1.8e-15 | True | 1.0e-09 |
| M30_W | scmd_tb/ying8_W14v7/fits/M30_refined/posterior_strict/posterior_summary.csv | 4.4e-16 | True | 1.5e-10 |
| M55_W | scmd_tb/ying8_W14v7/fits/M55_refined/posterior_strict/posterior_summary.csv | 1.8e-15 | True | 1.2e-10 |
| NGC4147_W | scmd_tb/ying8_W14v7/fits/NGC4147_refined/posterior_strict/posterior_summary.csv | 4.4e-16 | True | 1.8e-09 |
| NGC4147_yingiso | scmd_tb/ying8_W14v7/fits/NGC4147_yingiso_refined/posterior_strict/posterior_summary.csv | 1.8e-15 | True | 2.1e-09 |
| NGC5053_W | scmd_tb/ying8_W14v7/fits/NGC5053_refined/posterior_strict/posterior_summary.csv | 1.8e-15 | True | 7.4e-10 |
| NGC5466_W | scmd_tb/ying8_W14v7/fits/NGC5466_refined/posterior_strict/posterior_summary.csv | 1.8e-15 | True | 3.7e-09 |
| NGC6362_W | scmd_tb/ying8_W14v7/fits/NGC6362_refined/posterior_strict/posterior_summary.csv | 1.8e-15 | True | 6.7e-10 |

The 47 Tuc var files are read from `scmd_tb/tuc_d4v2_build/var/varfeh-077.{run}` (the production script's
`/dartfs-hpc/scratch/f007058/47Tuc_var` is now empty, audit F55); [Fe/H], Y, [alpha/Fe] and mixing length still
reproduce exactly, so the sets are identical.

### 3.2 The S1 previews (lit_boxes BOXES.md sect. 5, FIXES.md) are reproduced
Same runs (`production_lit/<FIT>/summary.json` vs `lit_boxes/S1_scripts/preview_<FIT>.json`), age mean / sd:

| FIT | production | flat box | prior (adopted) | prior m_noL | prior m_all | production cell x prior |
|---|---|---|---|---|---|---|
| 47Tuc_DSEP4 | 11.72 ± 0.66 (S1 11.72 ± 0.66) | 11.23 ± 0.84 (S1 11.23 ± 0.84) | 11.64 ± 0.70 (S1 11.64 ± 0.70) | 11.62 ± 0.70 (S1 11.62 ± 0.70) | 11.67 ± 0.70 (S1 11.67 ± 0.70) | 11.65 ± 0.70 (S1 11.65 ± 0.70) |
| 47Tuc_W | 11.87 ± 0.61 (S1 11.87 ± 0.61) | 11.64 ± 0.73 (S1 11.64 ± 0.73) | 11.88 ± 0.55 (S1 11.88 ± 0.55) | 11.87 ± 0.55 (S1 11.87 ± 0.55) | 11.90 ± 0.55 (S1 11.90 ± 0.55) | 11.90 ± 0.55 (S1 11.90 ± 0.55) |
| M15_DSEP4 | 14.21 ± 0.18 (S1 14.21 ± 0.18) | 14.14 ± 0.19 (S1 14.14 ± 0.19) | 14.19 ± 0.18 (S1 14.19 ± 0.18) | 14.19 ± 0.18 (S1 14.19 ± 0.18) | 14.18 ± 0.17 (S1 14.18 ± 0.17) | 14.19 ± 0.18 (S1 14.19 ± 0.18) |
| M15_W | 15.83 ± 0.14 (S1 15.83 ± 0.14) | 15.70 ± 0.24 (S1 15.70 ± 0.24) | 15.71 ± 0.25 (S1 15.71 ± 0.25) | 15.70 ± 0.25 (S1 15.70 ± 0.25) | 15.72 ± 0.24 (S1 15.72 ± 0.24) | 15.71 ± 0.25 (S1 15.71 ± 0.25) |
| M15_yingiso | 12.57 ± 0.78 (S1 12.57 ± 0.78) | 12.36 ± 0.55 (S1 12.36 ± 0.55) | 12.50 ± 0.49 (S1 12.50 ± 0.49) | 12.41 ± 0.50 (S1 12.41 ± 0.50) | 12.58 ± 0.49 (S1 12.58 ± 0.49) | 12.51 ± 0.49 (S1 12.51 ± 0.49) |
| M30_W | 16.36 ± 0.39 (S1 16.36 ± 0.39) | 16.43 ± 0.36 (S1 16.43 ± 0.36) | 16.46 ± 0.34 (S1 16.46 ± 0.34) | 16.44 ± 0.35 (S1 16.44 ± 0.35) | 16.48 ± 0.33 (S1 16.48 ± 0.33) | 16.46 ± 0.34 (S1 16.46 ± 0.34) |
| M55_W | 15.47 ± 1.20 (S1 15.47 ± 1.20) | 15.69 ± 0.88 (S1 15.69 ± 0.88) | 16.05 ± 0.70 (S1 16.05 ± 0.70) | 16.00 ± 0.74 (S1 16.00 ± 0.74) | 16.09 ± 0.67 (S1 16.09 ± 0.67) | 16.06 ± 0.69 (S1 16.06 ± 0.69) |
| NGC4147_W | 13.89 ± 1.59 (S1 13.89 ± 1.59) | 13.89 ± 1.59 (S1 13.89 ± 1.59) | 14.52 ± 1.46 (S1 14.52 ± 1.46) | 14.14 ± 1.45 (S1 14.14 ± 1.45) | 14.88 ± 1.42 (S1 14.88 ± 1.42) | 14.54 ± 1.45 (S1 14.54 ± 1.45) |
| NGC4147_yingiso | 12.55 ± 0.79 (S1 12.55 ± 0.79) | 12.55 ± 0.79 (S1 12.55 ± 0.79) | 12.90 ± 0.89 (S1 12.90 ± 0.89) | 12.76 ± 0.83 (S1 12.76 ± 0.83) | 13.07 ± 0.96 (S1 13.07 ± 0.96) | 12.93 ± 0.90 (S1 12.93 ± 0.90) |
| NGC5053_W | 13.27 ± 1.68 (S1 13.27 ± 1.68) | 13.27 ± 1.68 (S1 13.27 ± 1.68) | 14.14 ± 1.54 (S1 14.14 ± 1.55) | 13.42 ± 1.59 (S1 13.43 ± 1.59) | 14.68 ± 1.35 (S1 14.68 ± 1.36) | 14.15 ± 1.54 (S1 14.15 ± 1.54) |
| NGC5466_W | 11.36 ± 0.83 (S1 11.36 ± 0.83) | 11.37 ± 0.83 (S1 11.37 ± 0.83) | 11.93 ± 0.96 (S1 11.93 ± 0.96) | 11.66 ± 0.80 (S1 11.66 ± 0.80) | 12.26 ± 1.15 (S1 12.26 ± 1.15) | 11.95 ± 0.96 (S1 11.95 ± 0.96) |
| NGC6362_W | 12.47 ± 1.31 (S1 12.47 ± 1.31) | 12.47 ± 1.30 (S1 12.47 ± 1.30) | 12.35 ± 0.88 (S1 12.35 ± 0.88) | 12.14 ± 0.87 (S1 12.14 ± 0.87) | 12.55 ± 0.89 (S1 12.55 ± 0.89) | 12.34 ± 0.87 (S1 12.34 ± 0.87) |

Largest |difference| over all fits and variants: 0.0037 Gyr. It is NGC 5053 only, and comes entirely from
`posterior_lit.py` keeping only the runs in runs.txt (NGC 5053 has rows of runs 10338, 10738, 10899, 11282 that are
not in its runs.txt). Without that filter (variant prior_allruns) NGC 5053 gives 14.140 ± 1.547 = S1 14.140 ± 1.547.
The other fits with such leaked runs (M15 W 4, M30 8, M55 2, NGC 4147 3 runs) move by <= 0.001 Gyr. Rows outside
the declared grid: 0 in all 12 tables.

### 3.3 Unit checks (`tests_stat/unit_checks.py` -> `tests_stat/unit_checks.json`; 150-run subset of the NGC 4147 W table)
Baseline prior variant 14.479 ± 1.494. Each check edits a copy of the inputs and compares every variant (age mean, sd,
median, rows, runs, mu0, E, n_eff) with the baseline:
- row order shuffled: max |diff| 0.0; MC errors identical: True
  (the per-(run, age) choice uses a deterministic tie-break on (score, KS, mu, E));
- 30 % of the rows duplicated (as a refinement merge could): max |diff| 0.0;
- 5 more runs with no passing cell: max |diff| 0.0 (runs in the bootstrap universe
  150 -> 155; n_eff unchanged 31.28);
- E68 truncation: prior(0.0 at E = -0.001; 0.1229 / 0.1478
  at E = 0 / 0.001); 200 rows with E = -0.003 and KS = m0 - 2 s0 change no literature variant (max |diff|
  0.0; counted as outside the grid: 200). They would change
  the production rule, which has no grid filter. Real tables have 0 such rows (sect. 3.1);
- rows at each run's age limit with KS = m0 - 2 s0: max |diff| 0.0 (age limits applied);
- 200 rows outside the grid (mu 16.90) with KS = m0 - 2 s0: literature variants max |diff| 0.0,
  counted 200;
- 200 rows inside a widened grid but outside the flat literature box (mu 16.60), KS = m0 - 2.5 s0:
  box variant max |diff| 0.0; prior variant -4.4e-09 Gyr
  (prior weight ~0.3 % there); the old-box strict rule on the same widened grid moves +0.0024;
- no cell passes anywhere: every variant is None except prior_shift (the shifted null admits the best cell by
  construction, 13635 rows); primary = None; outputs still written;
- the strict rule re-implemented with a tabulated KDE and canonical tie-break = posterior.weigh to 2.6e-09 Gyr.
ALL_PASS: True.

### 3.4 Toy model with a known truth (`toy/toy_model.py`; `toy/run_all_toy.sh` -> `toy/toy_results.csv`, `toy/toy_log.txt`,
`toy/toy_reps.csv.gz`; real-null scenarios -> `toy/realnull/`)
KS in null z-units. The minimum KS of a (run, age) is z = Delta + zD + zC + min over M = 5 cells of u.
- zD: data noise common to all cells, sd 0.73.
- zC: the CRN seed's common offset, sd 0.5 (audit F07: 0.3-0.8).
- u: cell-specific noise, sd 0.46, so that the per-cell model noise is 0.65 s0 (audit: 0.0035/0.00535) and the
  cell-specific data noise 0.2 s0 (F08: 0.1-0.3). sD^2 + sC^2 + su^2 = 1, so a single fixed cell reproduces the null.
- The min over M cells is the winner's curse of profiling, ~-0.5 s0 (F07: 0.5-0.9).
- Misfit Delta = g_r + ((t - t_r)/w)^2. g_r ~ |N(0, 6.5)| is calibrated to the production NGC 4147 W n_eff (toy
  220-290 vs 260). t_r = t* + beta_r - beta*, with beta ~ N(0, 0.8 Gyr) the physics-age degeneracy.
- Profiled distance mu0_opt = mu0* - (t - t_r)/S, with valley slope S = 15 Gyr/mag (F05/F12: 10-19) and prior
  sd_mu0 = 0.075 (NGC 4147).
- "prod" = the old flat box (+0.03 mag off the centre, half-width 0.15) with an edge penalty ((mu0_opt - edge)/0.03)^2.
- Ages 8-17 in 0.1 (ceiling 17); 1000 runs; 500 replications per scenario (400 for the real-null ones).
- "ens": truth physics (beta*) and distance drawn from their priors at a FIXED truth age t* = 12.0 Gyr (13.5 in
  *_t135): coverage at fixed t*, averaged over physics and distance; NOT Bayesian coverage over the age prior. "ctr":
  truth at the prior centre,
  beta* = 0. "mock": the truth run is one of 150 runs, truth at the prior centre (the injection mocks).
- "realnull_*": the kernel is the KDE of the real NGC 4147 null (skewness 1.0; density at z = 3 / 4 is 0.042 / 0.012 of
  its peak vs 0.011 / 0.0003 for a Gaussian), and u is drawn from that null scaled to its sd.
Columns: bias = mean(estimate - t*); cov1 / cov2 = fraction with |error| <= 1 / 2 sd (nominal 0.683 / 0.954); cov16-84 =
truth inside [p16, p84]; MC sd (runs) = mean bootstrap-over-runs sd of the mean.

| scenario | variant | bias (Gyr) | rmse | mean sd | rmse/sd | cov1 | cov2 | cov16-84 | n_eff | MC sd (runs) |
|---|---|---|---|---|---|---|---|---|---|---|
| informative_ens | prod | -0.080 | 0.840 | 1.020 | 0.82 | 0.776 | 0.970 | 0.764 | 241 | 0.053 |
| informative_ens | box | -0.012 | 0.810 | 1.047 | 0.77 | 0.802 | 0.978 | 0.798 | 242 |  |
| informative_ens | prior | -0.047 | 0.869 | 0.987 | 0.88 | 0.742 | 0.968 | 0.746 | 242 | 0.053 |
| informative_ens | prior_eq | -0.061 | 0.915 | 1.047 | 0.87 | 0.760 | 0.974 | 0.750 | 380 |  |
| informative_ens | prior_shift | -0.033 | 0.836 | 0.924 | 0.91 | 0.730 | 0.966 | 0.732 | 138 |  |
| informative_ens | prior_sharp | -0.021 | 0.837 | 0.823 | 1.02 | 0.682 | 0.940 | 0.674 | 26 |  |
| informative_ens | prior_dgauss | -0.026 | 0.828 | 0.891 | 0.93 | 0.726 | 0.962 | 0.716 | 93 |  |
| informative_ctr | prod | -0.001 | 0.055 | 1.048 | 0.05 | 1.000 | 1.000 | 1.000 | 239 | 0.053 |
| informative_ctr | box | -0.001 | 0.055 | 1.048 | 0.05 | 1.000 | 1.000 | 1.000 | 239 |  |
| informative_ctr | prior | -0.001 | 0.055 | 1.001 | 0.05 | 1.000 | 1.000 | 1.000 | 248 | 0.052 |
| informative_ctr | prior_eq | -0.001 | 0.045 | 1.075 | 0.04 | 1.000 | 1.000 | 1.000 | 395 |  |
| informative_ctr | prior_shift | -0.001 | 0.069 | 0.925 | 0.08 | 1.000 | 1.000 | 1.000 | 138 |  |
| informative_ctr | prior_sharp | +0.005 | 0.200 | 0.812 | 0.25 | 0.996 | 0.998 | 0.988 | 25 |  |
| informative_ctr | prior_dgauss | -0.001 | 0.085 | 0.887 | 0.10 | 1.000 | 1.000 | 1.000 | 92 |  |
| flat_ens | prod | -0.225 | 0.979 | 1.512 | 0.65 | 0.854 | 0.986 | 0.860 | 260 | 0.047 |
| flat_ens | box | +0.082 | 0.773 | 1.803 | 0.43 | 0.960 | 1.000 | 0.972 | 253 |  |
| flat_ens | prior | +0.009 | 1.139 | 1.259 | 0.90 | 0.714 | 0.950 | 0.710 | 264 | 0.049 |
| flat_ens | prior_eq | +0.010 | 1.188 | 1.289 | 0.92 | 0.696 | 0.946 | 0.702 | 417 |  |
| flat_ens | prior_shift | +0.003 | 1.056 | 1.197 | 0.88 | 0.750 | 0.962 | 0.744 | 137 |  |
| flat_ens | prior_sharp | -0.006 | 0.922 | 1.021 | 0.90 | 0.718 | 0.964 | 0.726 | 27 |  |
| flat_ens | prior_dgauss | +0.002 | 1.001 | 1.148 | 0.87 | 0.754 | 0.964 | 0.746 | 90 |  |
| flat_ctr | prod | -0.270 | 0.279 | 1.593 | 0.17 | 1.000 | 1.000 | 1.000 | 250 | 0.049 |
| flat_ctr | box | +0.051 | 0.073 | 1.908 | 0.04 | 1.000 | 1.000 | 1.000 | 241 |  |
| flat_ctr | prior | +0.002 | 0.050 | 1.297 | 0.04 | 1.000 | 1.000 | 1.000 | 263 | 0.050 |
| flat_ctr | prior_eq | +0.004 | 0.041 | 1.332 | 0.03 | 1.000 | 1.000 | 1.000 | 417 |  |
| flat_ctr | prior_shift | +0.001 | 0.067 | 1.223 | 0.05 | 1.000 | 1.000 | 1.000 | 140 |  |
| flat_ctr | prior_sharp | +0.007 | 0.197 | 1.033 | 0.19 | 0.994 | 0.998 | 0.996 | 28 |  |
| flat_ctr | prior_dgauss | +0.000 | 0.083 | 1.167 | 0.07 | 1.000 | 1.000 | 1.000 | 92 |  |
| flatold_ens | prod | +0.393 | 1.056 | 1.220 | 0.87 | 0.760 | 0.976 | 0.786 | 240 | 0.051 |
| flatold_ens | box | +0.923 | 1.260 | 1.475 | 0.85 | 0.734 | 0.990 | 0.772 | 242 |  |
| flatold_ens | prior | +0.307 | 1.127 | 1.142 | 0.99 | 0.718 | 0.948 | 0.720 | 246 | 0.051 |
| flatold_ens | prior_eq | +0.230 | 1.160 | 1.183 | 0.98 | 0.720 | 0.944 | 0.714 | 392 |  |
| flatold_ens | prior_shift | +0.372 | 1.087 | 1.088 | 1.00 | 0.714 | 0.946 | 0.716 | 138 |  |
| flatold_ens | prior_sharp | +0.362 | 1.002 | 0.951 | 1.05 | 0.660 | 0.934 | 0.664 | 26 |  |
| flatold_ens | prior_dgauss | +0.384 | 1.058 | 1.050 | 1.01 | 0.698 | 0.948 | 0.700 | 91 |  |
| flatold_ctr | prod | +0.554 | 0.557 | 1.241 | 0.45 | 1.000 | 1.000 | 1.000 | 245 | 0.051 |
| flatold_ctr | box | +1.143 | 1.145 | 1.539 | 0.74 | 1.000 | 1.000 | 1.000 | 239 |  |
| flatold_ctr | prior | +0.343 | 0.350 | 1.167 | 0.30 | 1.000 | 1.000 | 1.000 | 251 | 0.051 |
| flatold_ctr | prior_eq | +0.264 | 0.270 | 1.217 | 0.22 | 1.000 | 1.000 | 1.000 | 405 |  |
| flatold_ctr | prior_shift | +0.419 | 0.423 | 1.099 | 0.39 | 1.000 | 1.000 | 1.000 | 140 |  |
| flatold_ctr | prior_sharp | +0.432 | 0.471 | 0.952 | 0.49 | 0.986 | 1.000 | 0.986 | 27 |  |
| flatold_ctr | prior_dgauss | +0.438 | 0.446 | 1.056 | 0.42 | 1.000 | 1.000 | 1.000 | 92 |  |
| flatold_ens_t135 | prod | +0.393 | 0.955 | 1.191 | 0.80 | 0.760 | 0.984 | 0.794 | 256 | 0.047 |
| flatold_ens_t135 | box | +0.775 | 1.037 | 1.345 | 0.77 | 0.726 | 0.994 | 0.792 | 256 |  |
| flatold_ens_t135 | prior | +0.339 | 1.020 | 1.106 | 0.92 | 0.712 | 0.956 | 0.720 | 262 | 0.047 |
| flatold_ens_t135 | prior_eq | +0.260 | 1.040 | 1.144 | 0.91 | 0.714 | 0.960 | 0.726 | 408 |  |
| flatold_ens_t135 | prior_shift | +0.419 | 0.996 | 1.051 | 0.95 | 0.686 | 0.954 | 0.710 | 137 |  |
| flatold_ens_t135 | prior_sharp | +0.419 | 0.961 | 0.932 | 1.03 | 0.622 | 0.940 | 0.630 | 26 |  |
| flatold_ens_t135 | prior_dgauss | +0.436 | 0.984 | 1.019 | 0.97 | 0.678 | 0.948 | 0.690 | 90 |  |
| flat_ens_sC063 | prod | -0.144 | 0.934 | 1.491 | 0.63 | 0.868 | 0.984 | 0.874 | 222 | 0.051 |
| flat_ens_sC063 | box | +0.122 | 0.745 | 1.758 | 0.42 | 0.970 | 1.000 | 0.974 | 217 |  |
| flat_ens_sC063 | prior | +0.094 | 1.114 | 1.251 | 0.89 | 0.714 | 0.964 | 0.732 | 230 | 0.053 |
| flat_ens_sC063 | prior_eq | +0.099 | 1.172 | 1.290 | 0.91 | 0.706 | 0.962 | 0.716 | 381 |  |
| flat_ens_sC063 | prior_shift | +0.083 | 1.055 | 1.218 | 0.87 | 0.734 | 0.970 | 0.742 | 163 |  |
| flat_ens_sC063 | prior_sharp | +0.069 | 0.863 | 1.029 | 0.84 | 0.740 | 0.980 | 0.752 | 38 |  |
| flat_ens_sC063 | prior_dgauss | +0.077 | 0.994 | 1.172 | 0.85 | 0.742 | 0.970 | 0.748 | 108 |  |
| flat_ens_sC03 | prod | -0.118 | 0.992 | 1.536 | 0.65 | 0.852 | 0.990 | 0.872 | 274 | 0.045 |
| flat_ens_sC03 | box | +0.176 | 0.788 | 1.834 | 0.43 | 0.956 | 0.998 | 0.972 | 268 |  |
| flat_ens_sC03 | prior | +0.145 | 1.184 | 1.269 | 0.93 | 0.706 | 0.948 | 0.710 | 285 | 0.047 |
| flat_ens_sC03 | prior_eq | +0.151 | 1.233 | 1.296 | 0.95 | 0.694 | 0.948 | 0.692 | 436 |  |
| flat_ens_sC03 | prior_shift | +0.134 | 1.058 | 1.186 | 0.89 | 0.730 | 0.964 | 0.734 | 124 |  |
| flat_ens_sC03 | prior_sharp | +0.136 | 0.954 | 1.010 | 0.94 | 0.718 | 0.952 | 0.704 | 18 |  |
| flat_ens_sC03 | prior_dgauss | +0.130 | 1.002 | 1.140 | 0.88 | 0.738 | 0.962 | 0.738 | 83 |  |
| veryflatold_ens | prod | +0.565 | 1.118 | 1.243 | 0.90 | 0.714 | 0.972 | 0.744 | 254 | 0.050 |
| veryflatold_ens | box | +1.220 | 1.478 | 1.527 | 0.97 | 0.626 | 0.984 | 0.674 | 262 |  |
| veryflatold_ens | prior | +0.455 | 1.144 | 1.162 | 0.98 | 0.706 | 0.952 | 0.710 | 259 | 0.050 |
| veryflatold_ens | prior_eq | +0.356 | 1.144 | 1.193 | 0.96 | 0.716 | 0.956 | 0.724 | 407 |  |
| veryflatold_ens | prior_shift | +0.581 | 1.145 | 1.119 | 1.02 | 0.676 | 0.948 | 0.678 | 138 |  |
| veryflatold_ens | prior_sharp | +0.673 | 1.149 | 1.032 | 1.11 | 0.626 | 0.936 | 0.618 | 25 |  |
| veryflatold_ens | prior_dgauss | +0.629 | 1.149 | 1.095 | 1.05 | 0.650 | 0.948 | 0.660 | 90 |  |
| veryflatold_ctr | prod | +0.601 | 0.606 | 1.252 | 0.48 | 1.000 | 1.000 | 1.000 | 255 | 0.052 |
| veryflatold_ctr | box | +1.329 | 1.330 | 1.588 | 0.84 | 0.982 | 1.000 | 1.000 | 257 |  |
| veryflatold_ctr | prior | +0.376 | 0.388 | 1.184 | 0.33 | 1.000 | 1.000 | 1.000 | 260 | 0.051 |
| veryflatold_ctr | prior_eq | +0.282 | 0.291 | 1.225 | 0.24 | 1.000 | 1.000 | 1.000 | 411 |  |
| veryflatold_ctr | prior_shift | +0.487 | 0.492 | 1.134 | 0.43 | 1.000 | 1.000 | 1.000 | 138 |  |
| veryflatold_ctr | prior_sharp | +0.586 | 0.618 | 1.039 | 0.59 | 0.966 | 0.998 | 0.966 | 25 |  |
| veryflatold_ctr | prior_dgauss | +0.534 | 0.541 | 1.106 | 0.49 | 1.000 | 1.000 | 1.000 | 91 |  |
| mockA_veryflatold | prod | +0.595 | 0.612 | 1.246 | 0.49 | 0.994 | 1.000 | 0.998 | 39 | 0.127 |
| mockA_veryflatold | box | +1.325 | 1.332 | 1.588 | 0.84 | 0.922 | 1.000 | 0.988 | 39 |  |
| mockA_veryflatold | prior | +0.369 | 0.400 | 1.173 | 0.34 | 1.000 | 1.000 | 1.000 | 39 | 0.126 |
| mockA_veryflatold | prior_eq | +0.277 | 0.301 | 1.219 | 0.25 | 1.000 | 1.000 | 1.000 | 62 |  |
| mockA_veryflatold | prior_shift | +0.476 | 0.503 | 1.114 | 0.45 | 1.000 | 1.000 | 1.000 | 22 |  |
| mockA_veryflatold | prior_sharp | +0.597 | 0.677 | 0.942 | 0.72 | 0.860 | 0.988 | 0.836 | 6 |  |
| mockA_veryflatold | prior_dgauss | +0.526 | 0.561 | 1.070 | 0.52 | 0.994 | 1.000 | 1.000 | 15 |  |
| mockB_veryflatold | prod | +0.569 | 0.586 | 1.227 | 0.48 | 1.000 | 1.000 | 0.998 | 40 | 0.119 |
| mockB_veryflatold | box | +1.063 | 1.070 | 1.412 | 0.76 | 0.976 | 1.000 | 0.996 | 40 |  |
| mockB_veryflatold | prior | +0.341 | 0.371 | 1.145 | 0.32 | 1.000 | 1.000 | 1.000 | 41 | 0.119 |
| mockB_veryflatold | prior_eq | +0.249 | 0.274 | 1.193 | 0.23 | 1.000 | 1.000 | 1.000 | 63 |  |
| mockB_veryflatold | prior_shift | +0.446 | 0.471 | 1.082 | 0.44 | 1.000 | 1.000 | 1.000 | 23 |  |
| mockB_veryflatold | prior_sharp | +0.586 | 0.663 | 0.918 | 0.72 | 0.850 | 0.994 | 0.842 | 6 |  |
| mockB_veryflatold | prior_dgauss | +0.496 | 0.527 | 1.041 | 0.51 | 0.994 | 1.000 | 0.998 | 15 |  |
| flat_ens_M10 | prod | -0.219 | 1.012 | 1.519 | 0.67 | 0.840 | 0.982 | 0.862 | 262 | 0.046 |
| flat_ens_M10 | box | +0.088 | 0.773 | 1.815 | 0.43 | 0.960 | 1.000 | 0.974 | 257 |  |
| flat_ens_M10 | prior | +0.022 | 1.189 | 1.261 | 0.94 | 0.702 | 0.956 | 0.696 | 270 | 0.047 |
| flat_ens_M10 | prior_eq | +0.026 | 1.235 | 1.291 | 0.96 | 0.682 | 0.952 | 0.680 | 424 |  |
| flat_ens_M10 | prior_shift | +0.016 | 1.083 | 1.197 | 0.90 | 0.724 | 0.964 | 0.720 | 141 |  |
| flat_ens_M10 | prior_sharp | +0.010 | 0.907 | 1.016 | 0.89 | 0.730 | 0.970 | 0.726 | 29 |  |
| flat_ens_M10 | prior_dgauss | +0.014 | 1.015 | 1.148 | 0.88 | 0.742 | 0.970 | 0.734 | 93 |  |
| flat_ens_slope10 | prod | -0.224 | 1.017 | 1.245 | 0.82 | 0.754 | 0.972 | 0.762 | 255 | 0.050 |
| flat_ens_slope10 | box | +0.031 | 0.903 | 1.516 | 0.60 | 0.880 | 0.998 | 0.904 | 251 |  |
| flat_ens_slope10 | prior | +0.009 | 1.060 | 1.063 | 1.00 | 0.674 | 0.950 | 0.672 | 263 | 0.050 |
| flat_ens_slope10 | prior_eq | +0.008 | 1.079 | 1.074 | 1.00 | 0.668 | 0.948 | 0.678 | 414 |  |
| flat_ens_slope10 | prior_shift | +0.005 | 1.026 | 1.040 | 0.99 | 0.676 | 0.950 | 0.686 | 139 |  |
| flat_ens_slope10 | prior_sharp | +0.003 | 0.955 | 0.953 | 1.00 | 0.666 | 0.948 | 0.658 | 26 |  |
| flat_ens_slope10 | prior_dgauss | +0.002 | 0.997 | 1.019 | 0.98 | 0.688 | 0.952 | 0.684 | 91 |  |
| flat_ens_slope19 | prod | -0.120 | 0.949 | 1.634 | 0.58 | 0.878 | 0.988 | 0.894 | 248 | 0.045 |
| flat_ens_slope19 | box | +0.162 | 0.729 | 1.882 | 0.39 | 0.982 | 0.996 | 0.990 | 246 |  |
| flat_ens_slope19 | prior | +0.077 | 1.234 | 1.380 | 0.89 | 0.716 | 0.954 | 0.724 | 255 | 0.048 |
| flat_ens_slope19 | prior_eq | +0.079 | 1.316 | 1.436 | 0.92 | 0.700 | 0.950 | 0.710 | 406 |  |
| flat_ens_slope19 | prior_shift | +0.060 | 1.085 | 1.284 | 0.84 | 0.752 | 0.980 | 0.756 | 135 |  |
| flat_ens_slope19 | prior_sharp | +0.061 | 0.893 | 1.040 | 0.86 | 0.746 | 0.978 | 0.746 | 28 |  |
| flat_ens_slope19 | prior_dgauss | +0.059 | 1.004 | 1.213 | 0.83 | 0.758 | 0.982 | 0.766 | 89 |  |
| mockA_flatold | prod | +0.547 | 0.565 | 1.238 | 0.46 | 0.998 | 1.000 | 1.000 | 40 | 0.124 |
| mockA_flatold | box | +1.146 | 1.154 | 1.542 | 0.75 | 0.990 | 1.000 | 0.998 | 39 |  |
| mockA_flatold | prior | +0.335 | 0.365 | 1.158 | 0.32 | 1.000 | 1.000 | 1.000 | 41 | 0.124 |
| mockA_flatold | prior_eq | +0.257 | 0.282 | 1.213 | 0.23 | 1.000 | 1.000 | 1.000 | 62 |  |
| mockA_flatold | prior_shift | +0.411 | 0.441 | 1.081 | 0.41 | 1.000 | 1.000 | 1.000 | 23 |  |
| mockA_flatold | prior_sharp | +0.436 | 0.540 | 0.864 | 0.62 | 0.898 | 0.996 | 0.906 | 6 |  |
| mockA_flatold | prior_dgauss | +0.435 | 0.475 | 1.025 | 0.46 | 1.000 | 1.000 | 1.000 | 16 |  |
| mockB_flatold | prod | +0.540 | 0.558 | 1.213 | 0.46 | 1.000 | 1.000 | 1.000 | 38 | 0.123 |
| mockB_flatold | box | +0.954 | 0.960 | 1.384 | 0.69 | 0.998 | 1.000 | 1.000 | 37 |  |
| mockB_flatold | prior | +0.327 | 0.357 | 1.132 | 0.32 | 1.000 | 1.000 | 1.000 | 38 | 0.123 |
| mockB_flatold | prior_eq | +0.246 | 0.271 | 1.187 | 0.23 | 1.000 | 1.000 | 1.000 | 61 |  |
| mockB_flatold | prior_shift | +0.402 | 0.433 | 1.061 | 0.41 | 1.000 | 1.000 | 1.000 | 23 |  |
| mockB_flatold | prior_sharp | +0.454 | 0.540 | 0.843 | 0.64 | 0.876 | 0.994 | 0.874 | 6 |  |
| mockB_flatold | prior_dgauss | +0.432 | 0.470 | 1.008 | 0.47 | 0.994 | 1.000 | 0.998 | 16 |  |
| mockA_flat | prod | -0.267 | 0.299 | 1.581 | 0.19 | 1.000 | 1.000 | 1.000 | 39 | 0.123 |
| mockA_flat | box | +0.049 | 0.129 | 1.897 | 0.07 | 1.000 | 1.000 | 1.000 | 37 |  |
| mockA_flat | prior | +0.003 | 0.126 | 1.282 | 0.10 | 1.000 | 1.000 | 1.000 | 41 | 0.125 |
| mockA_flat | prior_eq | +0.008 | 0.101 | 1.326 | 0.08 | 1.000 | 1.000 | 1.000 | 63 |  |
| mockA_flat | prior_shift | +0.006 | 0.155 | 1.206 | 0.13 | 1.000 | 1.000 | 1.000 | 23 |  |
| mockA_flat | prior_sharp | -0.002 | 0.295 | 0.951 | 0.31 | 0.988 | 0.998 | 0.980 | 6 |  |
| mockA_flat | prior_dgauss | +0.004 | 0.186 | 1.140 | 0.16 | 1.000 | 1.000 | 1.000 | 16 |  |
| mockB_flat | prod | -0.296 | 0.332 | 1.592 | 0.21 | 1.000 | 1.000 | 1.000 | 38 | 0.123 |
| mockB_flat | box | -0.119 | 0.177 | 1.853 | 0.10 | 1.000 | 1.000 | 1.000 | 36 |  |
| mockB_flat | prior | -0.006 | 0.133 | 1.273 | 0.10 | 1.000 | 1.000 | 1.000 | 40 | 0.121 |
| mockB_flat | prior_eq | -0.016 | 0.101 | 1.312 | 0.08 | 1.000 | 1.000 | 1.000 | 62 |  |
| mockB_flat | prior_shift | +0.002 | 0.163 | 1.197 | 0.14 | 1.000 | 1.000 | 1.000 | 23 |  |
| mockB_flat | prior_sharp | -0.002 | 0.302 | 0.933 | 0.32 | 0.986 | 0.994 | 0.966 | 6 |  |
| mockB_flat | prior_dgauss | +0.008 | 0.192 | 1.132 | 0.17 | 1.000 | 1.000 | 1.000 | 15 |  |
| realnull_flat_ens | prod | -0.239 | 0.986 | 1.503 | 0.66 | 0.840 | 0.988 | 0.868 | 242 | 0.046 |
| realnull_flat_ens | box | +0.030 | 0.769 | 1.783 | 0.43 | 0.960 | 0.995 | 0.965 | 239 |  |
| realnull_flat_ens | prior | +0.013 | 1.138 | 1.254 | 0.91 | 0.730 | 0.960 | 0.730 | 247 | 0.049 |
| realnull_flat_ens | prior_eq | +0.030 | 1.193 | 1.289 | 0.93 | 0.705 | 0.953 | 0.713 | 394 |  |
| realnull_flat_ens | prior_shift | +0.014 | 1.112 | 1.235 | 0.90 | 0.733 | 0.965 | 0.728 | 207 |  |
| realnull_flat_ens | prior_sharp | -0.035 | 0.912 | 1.048 | 0.87 | 0.770 | 0.968 | 0.765 | 46 |  |
| realnull_flat_ens | prior_dgauss | -0.003 | 1.042 | 1.182 | 0.88 | 0.743 | 0.968 | 0.743 | 122 |  |
| realnull_flatold_ens | prod | +0.501 | 1.037 | 1.224 | 0.85 | 0.757 | 0.993 | 0.787 | 240 | 0.050 |
| realnull_flatold_ens | box | +1.027 | 1.293 | 1.478 | 0.88 | 0.690 | 0.990 | 0.750 | 241 |  |
| realnull_flatold_ens | prior | +0.405 | 1.085 | 1.145 | 0.95 | 0.735 | 0.970 | 0.728 | 244 | 0.051 |
| realnull_flatold_ens | prior_eq | +0.329 | 1.106 | 1.187 | 0.93 | 0.745 | 0.968 | 0.755 | 385 |  |
| realnull_flatold_ens | prior_shift | +0.432 | 1.064 | 1.127 | 0.94 | 0.743 | 0.963 | 0.740 | 204 |  |
| realnull_flatold_ens | prior_sharp | +0.460 | 0.966 | 0.984 | 0.98 | 0.693 | 0.965 | 0.705 | 46 |  |
| realnull_flatold_ens | prior_dgauss | +0.477 | 1.041 | 1.080 | 0.96 | 0.713 | 0.963 | 0.720 | 122 |  |
| realnull_veryflatold_ens | prod | +0.689 | 1.198 | 1.263 | 0.95 | 0.693 | 0.983 | 0.718 | 244 | 0.050 |
| realnull_veryflatold_ens | box | +1.311 | 1.554 | 1.537 | 1.01 | 0.585 | 0.980 | 0.680 | 248 |  |
| realnull_veryflatold_ens | prior | +0.605 | 1.228 | 1.171 | 1.05 | 0.670 | 0.930 | 0.675 | 249 | 0.049 |
| realnull_veryflatold_ens | prior_eq | +0.516 | 1.225 | 1.202 | 1.02 | 0.675 | 0.935 | 0.693 | 398 |  |
| realnull_veryflatold_ens | prior_shift | +0.645 | 1.233 | 1.156 | 1.07 | 0.650 | 0.930 | 0.657 | 208 |  |
| realnull_veryflatold_ens | prior_sharp | +0.776 | 1.234 | 1.065 | 1.16 | 0.590 | 0.917 | 0.615 | 47 |  |
| realnull_veryflatold_ens | prior_dgauss | +0.715 | 1.243 | 1.125 | 1.11 | 0.637 | 0.925 | 0.642 | 125 |  |
| realnull_veryflatold_g3_ens | prod | +0.505 | 1.053 | 1.241 | 0.85 | 0.760 | 0.990 | 0.777 | 480 | 0.036 |
| realnull_veryflatold_g3_ens | box | +1.171 | 1.426 | 1.531 | 0.93 | 0.642 | 0.993 | 0.725 | 486 |  |
| realnull_veryflatold_g3_ens | prior | +0.390 | 1.054 | 1.165 | 0.90 | 0.720 | 0.973 | 0.735 | 487 | 0.036 |
| realnull_veryflatold_g3_ens | prior_eq | +0.276 | 1.062 | 1.200 | 0.88 | 0.730 | 0.980 | 0.738 | 724 |  |
| realnull_veryflatold_g3_ens | prior_shift | +0.435 | 1.052 | 1.150 | 0.91 | 0.718 | 0.973 | 0.730 | 419 |  |
| realnull_veryflatold_g3_ens | prior_sharp | +0.594 | 1.058 | 1.059 | 1.00 | 0.655 | 0.965 | 0.680 | 99 |  |
| realnull_veryflatold_g3_ens | prior_dgauss | +0.516 | 1.059 | 1.118 | 0.95 | 0.703 | 0.970 | 0.710 | 260 |  |
| realnull_veryflatold_g3_ctr | prod | +0.591 | 0.595 | 1.263 | 0.47 | 1.000 | 1.000 | 1.000 | 500 | 0.036 |
| realnull_veryflatold_g3_ctr | box | +1.321 | 1.322 | 1.599 | 0.83 | 1.000 | 1.000 | 1.000 | 503 |  |
| realnull_veryflatold_g3_ctr | prior | +0.366 | 0.376 | 1.188 | 0.32 | 1.000 | 1.000 | 1.000 | 508 | 0.036 |
| realnull_veryflatold_g3_ctr | prior_eq | +0.258 | 0.268 | 1.234 | 0.22 | 1.000 | 1.000 | 1.000 | 759 |  |
| realnull_veryflatold_g3_ctr | prior_shift | +0.424 | 0.426 | 1.164 | 0.37 | 1.000 | 1.000 | 1.000 | 420 |  |
| realnull_veryflatold_g3_ctr | prior_sharp | +0.590 | 0.595 | 1.063 | 0.56 | 1.000 | 1.000 | 1.000 | 99 |  |
| realnull_veryflatold_g3_ctr | prior_dgauss | +0.503 | 0.506 | 1.127 | 0.45 | 1.000 | 1.000 | 1.000 | 261 |  |
| realnull_mockA_veryflatold | prod | +0.599 | 0.614 | 1.241 | 0.49 | 1.000 | 1.000 | 1.000 | 38 | 0.126 |
| realnull_mockA_veryflatold | box | +1.326 | 1.332 | 1.579 | 0.84 | 0.935 | 1.000 | 0.993 | 38 |  |
| realnull_mockA_veryflatold | prior | +0.377 | 0.402 | 1.172 | 0.34 | 1.000 | 1.000 | 1.000 | 38 | 0.125 |
| realnull_mockA_veryflatold | prior_eq | +0.280 | 0.306 | 1.219 | 0.25 | 1.000 | 1.000 | 1.000 | 60 |  |
| realnull_mockA_veryflatold | prior_shift | +0.418 | 0.441 | 1.148 | 0.38 | 1.000 | 1.000 | 1.000 | 32 |  |
| realnull_mockA_veryflatold | prior_sharp | +0.575 | 0.624 | 0.979 | 0.64 | 0.925 | 1.000 | 0.960 | 8 |  |
| realnull_mockA_veryflatold | prior_dgauss | +0.490 | 0.521 | 1.099 | 0.47 | 0.998 | 1.000 | 1.000 | 20 |  |

prior_k2 / prior_k4 are within 0.03 Gyr and 0.015 in coverage of prior in every scenario (full table in the CSVs).
Scenarios: informative w = 1 Gyr; flat w = 3; flatold w = 1 young / 4 old; veryflatold 1 / 8; sC063 / sC03 = CRN
offset 0.63 / 0.3 s0; M10 = 10 cells minimised; slope10 / slope19 = valley slope 10 / 19 Gyr/mag; t135 = truth
13.5 Gyr; g3 = misfit scale 3 (twice as many marginal runs). prior_sharp = Gaussian kernel 0.3 s0 wide in z - z_min;
prior_dgauss = the same with sd 1/sqrt2 (posterior_lit.py's prior_dgauss = audit F16's "sd/sqrt2" rule).

Reading. VERIFIED in the toy; INFERRED for the real fits. All ranges are over the "ens" scenarios.
- **prior (primary).** Coverage of +-1 sd 0.674..0.742 (Gaussian null) and 0.670..0.735 (real
  null); +-2 sd 0.948..0.968 / 0.930..0.973; rmse/sd 0.88..1.00 /
  0.90..1.05. Bias ~0 for symmetric valleys (<= 0.15). Toward the flat side of an
  asymmetric valley: +0.31..+0.46 (Gaussian null) and +0.39..+0.61 (real null).
- **prod (old flat box).** Over-dispersed in flat valleys (coverage up to 0.878, rmse/sd down to
  0.58). Biased -0.12..-0.27 there (the box sits off the truth and clips the valley) and up to +0.69 with a
  flat old side.
- **box (flat +-3 sd literature box).** The worst calibrated: coverage 0.626..0.982 / 0.585..0.960.
  Bias up to +1.22 / +1.31 with a flat old side: the wide flat box lets the weight follow the valley.
- **prior_eq.** ~0.08 Gyr less flat-side bias, coverage the same.
- **prior_shift.** A little more bias and less n_eff.
- **Likelihood-like kernels.** dgauss: coverage 0.650..0.758 / 0.637..0.743, bias up
  to +0.63 / +0.71, n_eff 83..108 of 1000 runs.
  sharp: coverage down to 0.590, n_eff 18..38.
  They are not better than the primary even here, where the noise model is exactly known and there is no
  model-misspecification plateau (sect. 3.5). They follow the CRN minimum (F08: on one-seed grids).
- **The toy has no k-sensitivity** (k = 2..4 within 0.03 Gyr even with the real null), unlike the real grids
  (sect. 3.5). In the toy the age-distance valley is rigid, so the literature prior suppresses old cells; the real W fits
  have a plateau of marginal cells at the literature distance. So the toy calibrates the primary only for landscapes
  without such a plateau. The mocks do not test it either: with W as the truth they keep W's model-side degeneracies
  but have no misfit and so no plateau (STATCHECK R5; mock_check.json "landscape" puts the mock's z-bands next to the
  real fit's).
- **Conditional on a truth at the prior centre** ("ctr", "mock"), every variant over-covers: the sd contains the prior
  spread, which a fixed truth lacks. Expected mock errors of the primary: flat +0.00 +- 0.13; flatold +0.33 +- 0.15;
  veryflatold +0.34..+0.38 +- 0.15 (real null +0.38); MC sd 0.12 with 150 runs; n_eff ~40. prior_dgauss: +0.43..+0.53.
- **MC error.** With the truth and common noise fixed and 200 new sets of 1000 runs (flatold_ctr), the sd of the prior mean
  is 0.047 and the mean bootstrap-over-runs estimate is 0.049 (`toy/toy_log.txt`, last line).

### 3.5 Cut sensitivity on the real grids (`tests_stat/cut_sensitivity.py` -> `tests_stat/cut_sensitivity.json`; production grids)
On the real grids the primary depends on the cut much more than in the toy. Production-grid prior variant,
k = 2 / 3 / 4 (results.md robustness table): NGC 5466 11.36 / 11.93 / 12.66 (k = 5: 12.84), NGC 5053 12.66 / 14.14 / 14.09
(k = 5: 14.10), NGC 4147 W 14.22 / 14.52 / 14.60 (k = 5: 14.61), NGC 4147 Ying-iso 12.72 / 12.90 / 12.98, 47 Tuc W
11.59 / 11.88 / 12.05; M15 DSEP4 and 47 Tuc DSEP4 have no cell at k = 2 (best z +2.24 / +2.03). Why (VERIFIED):
- NGC5466_W: null skewness 1.00; KDE density at z = 3 / 4 = 0.042 / 0.0061 of z = 0. k = 3: z -9..1: weight 0.010 on 12 cells, age 10.77; z 1..2: weight 0.297 on 313 cells, age 11.38; z 2..3: weight 0.694 on 1812 cells, age 12.19. k = 4 adds z 3..4: weight 0.479 on 6173 cells at age 13.46.
- NGC5053_W: null skewness 0.99; KDE density at z = 3 / 4 = 0.043 / 0.0078 of z = 0. k = 3: z -9..1: weight 0.003 on 4 cells, age 11.05; z 1..2: weight 0.065 on 176 cells, age 12.71; z 2..3: weight 0.932 on 4310 cells, age 14.25. k = 4 adds z 3..4: weight 0.521 on 13177 cells at age 14.04.
- NGC4147_W: null skewness 1.02; KDE density at z = 3 / 4 = 0.042 / 0.0116 of z = 0. k = 3: z -9..1: weight 0.073 on 255 cells, age 13.19; z 1..2: weight 0.421 on 2321 cells, age 14.39; z 2..3: weight 0.506 on 5262 cells, age 14.81. k = 4 adds z 3..4: weight 0.144 on 5747 cells at age 15.11.
Reading:
- The weight is dominated by the most numerous accepted cells, the marginal fits at z 2-4, not by the best fits. Their
  number grows ~3-5x per unit of z while the kernel falls only 4-7x, because the real null has a fat right tail.
- On W's flat old side the marginal cells are older: NGC 5466 10.77 Gyr at z < 1, 13.46 at z 3-4. So the cut acts as
  a tolerance whose value moves the mean.
- This is the counting behaviour of audit F16, quantified. Under a likelihood built from the comparison noise (F08:
  differences 3-10x below the null sd), z 3-4 cells would be strongly disfavoured against z ~ 0-1 cells. Under the
  null-density kernel they are not.
- INFERRED: for clusters where W's marginal cells are older than its best cells (NGC 5466, NGC 5053, NGC 4147 W), the
  primary is biased old by up to the k = 3 -> 2 difference (0.3-1.5 Gyr) if the best cells are right, and correct if
  the marginal cells carry real physics freedom. The real data cannot tell which.
- Decision: keep k = 3 (production convention). Report the **rule range** with every number and its half-range as the
  "± rule" component of the headline (results.md, results_table.png). NGC 4147 is the small-N cluster with the SMALLEST
  rule range (k 2-4: 14.22-14.60 = 0.39 Gyr vs 1.30 for NGC 5466 and 1.48 for NGC 5053).
- The mocks do NOT decide k (STATCHECK R5): the real cut sensitivity comes from the plateau of marginal cells that W's
  misfit creates (NGC 5053: 93 % of the weight at z 2-3, best z +0.74), and a mock with W as the truth has no misfit.
  They test the estimator under a correct model. A test that could speak to k is a misspecified mock (truth generated
  with one ingredient changed, e.g. binary fraction 0.02 -> 0.10; STATCHECK O1, not run: it needs new sCMDs on Slurm).
- mock/variant_decision.json reports rule alternatives better than the primary by > 2 paired MC sd in BOTH mocks;
  that would be a candidate for the user to consider, not an automatic switch.

## 4. Injection-recovery mocks (`lit_fits/mock/`; run by the driver on Slurm after NGC4147_W)

### 4.1 Design and how the mock enters (decision)
- True model: W, NGC 4147. **Mock A** = run 10423 at 12.0 Gyr; **mock B** = run 11249 at 13.5 Gyr. Both at
  (mu606, E68) = (16.35, 0.022): the refine-grid nodes nearest the literature-prior centre (16.351, 0.0223), implied
  mu0 16.291 (prior 16.292).
- Choice of truth runs (production NGC 4147 table, `mock/make_mocks.py`): among runs whose best KS at that age is in
  the best 10 % (z <= 2.96 at 12.0 / 2.36 at 13.5) and whose age limit is >= 17, the best-fitting one with near-median
  physics (standardised distance in [Fe/H], Y, [alpha/Fe], mixing length <= 0.6): 10423 (z 1.90, [Fe/H] -1.787,
  mixing length 1.709) and 11249 (z 1.45, -1.822, 1.705). Both have age limit 17.1.
- Mock catalogue = `ASTContext.model(run, age)` -> `make(RandomState(seed), mu, E, with_radius=True)` with seeds
  31,000,001 (A) and 31,000,002 (B). These differ from crn_seed 20261025 and from the bootstrap streams (0-9999,
  1,000,000+i, 2,000,000+i). Each mock has 4203 stars = the real fit-star count (n_target), all in the V window.
  Files: `mock/<A|B>/mock_obs.csv` (v, i, vi, r); the CSV round trip is exact to 3.6e-15 mag.
- **How it enters (like-for-like):**
  - Every MODEL input stays the real fit's: ridge, colour zero-point map, AST windows and neighbourhoods, radial
    distribution from the raw photometry, n_target, KS and KDE windows.
  - make() already applies to the synthetic stars the same processing the data get: AST completeness and errors by
    radius, binaries, its own ridge traced with the data's settings, the same cut. The mock is therefore a catalogue
    processed exactly like each model.
  - It replaces the observed stars where they enter stage 2 and the KS (Context.obs, p_obs, obs3). It does not go
    through obs_raw -> zero-point map -> ridge again: that would cut it twice and apply a "correction" estimated from
    noise, so the truth model would no longer be the mock's distribution.
  - Implementation: a copy of the frozen code, `mock/code_mock`, with ONE Setup field `mock_obs` (default False) and two
    lines at the end of `ASTContext._model_inputs`, after n_target is taken from the real stars:
    `if s.mock_obs: obs = pd.read_csv(s.obs)`. The diff is `mock/code_mock.diff`: 6 added lines, nothing else changed.
    `mock/<X>/code` and `mock/<X>_refined/code` link to it, so the grid workers, the refinement (refine.py imports
    OUT/code) and the bootstrap all run it.
- Fit setup = `fits/NGC4147_W/setup.json` (same new grid dm 15.99-16.78 x E 0-0.07, refine E step 0.001, same
  statistics settings and crn_seed) with `obs` = the mock and `mock_obs` = true. refine/setup_override.json is a copy of
  NGC4147_W's.
- Runs: the same 150 for both mocks (`mock/<X>/runs.txt`): both truth runs plus 148 drawn at random (seed 20261211)
  from NGC4147_W's runs.txt. age_limits.json is NGC4147_W's for those runs.

### 4.2 Checks before READY (login node; `mock/check_mock.py`, outputs in `mock_tests/<X>/`)
- The context of the mock setup:
  - obs == mock: True (A) / True (B); obs3 4203 stars;
    n_target 4203 = real 4203.
  - Identical to the real NGC4147_W context: ridge True/True, zero-point map
    True/True, radial stars True/True,
    n_trace True/True.
  - Only the observed side differs: p_obs differs True.
- KS of the truth cell against the mock, with the CRN draw the grid scores (= `regenerate`):
  A 0.01358, B 0.01856. With 20 other seeds: A 0.01535 ± 0.00529,
  B 0.01458 ± 0.00338.
- Null at the truth cell: 200 realisations of `bootstrap.realisations` (fresh reference + AST resample = the production
  null).
  - A: mean 0.01612, sd 0.00571; the truth-cell KS is at z = -0.45, percentile 39.5.
  - B: mean 0.01609, sd 0.00531; z = +0.47, percentile 74.0.
  - The production NGC 4147 null is 0.01538 ± 0.00535, so the null is the
    same at the truth cells (isochrone-independent, F67).
  - **Consistent: A True, B True** (criterion: 0.5-99.5 percentile).
- One worker unit in a scratch copy (`mock_tests/A/unit/`: truth run, ages 11.9-12.1, dm 16.30-16.40, the mock setup
  otherwise):
  - worker / refine / collect / merge exit codes 0/0/0/0;
    CSVs written (units/10423/10423_11.9-12.1.ks.csv, .js.csv, refine/units/...csv); 87 merged rows.
  - 4 merged rows re-scored directly agree to 1e-15 (CSV precision): True.
  - The descent reached the truth cell. Its table KS 0.0135794733 = the direct check
    0.0135794733; the best cell at 12.0 Gyr is (mu 16.33, E 0.021),
    KS 0.00945 (z -1.11: the winner's curse
    of the descent).
  - A full unit (13 ages x 640 cells) takes ~35 min, too long for the login node, so the reduced grid was used.

### 4.3 Pass/fail criteria (fixed here BEFORE the mocks run; implemented in `lit_fits/mock_check.py`)
Evaluated on `mock/<X>_refined/posterior_lit/summary.json` (FIT = NGC4147_W prior) and the refined table, with truth
t*, mu0* = 16.291, E* = 0.022. Primary = the "prior" variant.
Revised by STATFIX (STATCHECK R3) BEFORE the mocks ran: the first criteria (C1 |err| <= sqrt(sd^2 + MC^2), C2
|err| <= 0.5 sd, BIASED up to 1 sd, C3 on the prior variant) allowed errors of ~1.2-1.5 / 0.6-0.7 / 1.3 Gyr, 3-7 x the
expected mock error scatter (~0.2 Gyr), so they could not fail on the biases in question; C3 on the prior variant is
vacuous because the prior is centred on the truth.
- **C1 coverage** (informational only: the sd over-covers by construction for a centred truth; toy rmse/sd 0.10-0.49):
  |mean - t*| <= sqrt(sd^2 + MC^2).
- **C2 accuracy**: |mean - t*| <= 2 tol, tol = sqrt(MC^2 + 0.15^2) (0.15 Gyr = the toy's conditional error sd for a
  truth at the prior centre; ~0.38 Gyr at MC 0.12). The toy predicts +0.00 +- 0.13 Gyr for a symmetric valley and
  +0.33..+0.37 +- 0.15 with a flat old side.
- **C3 distance and reddening, from the DATA**: for the no-prior variants prod (strict rule, whole new grid) AND oldbox,
  |weighted implied mu0 - 16.291| <= 0.075 (1 prior sd) and |weighted E - 0.022| <= 0.0118. (The prior variant's
  values are printed as information.)
- **C4 truth accepted**: the truth run's lowest KS at t* in the refined table is <= m0 + 3 s0 of the mock's own null.
- **C5 null**: the mock fit's bootstrap null mean and sd are within 10 % of the production NGC 4147 null
  (0.01538, 0.00535).
- **C6 best cell**: the best KS of the fit lies at z between -4 and +1 of the mock's null.
- **C7 Monte Carlo**: n_eff >= 10 and MC sd of the mean <= 0.3 sd.

**Verdict**: PASS if C2-C7 all pass. BIASED if only C2 fails and |error| <= 4 tol (~0.75 Gyr): the estimator is
biased for this landscape, and the bias is reported and carried into the refit ages as a known systematic. FAIL
otherwise.
**Variant comparison** (posterior_lit.py's paired resamples): a variant is better than the primary only if
|err_prior| - |err_v| > 2 x its paired MC sd (mc_sd_diff_vs_prior); `mock/variant_decision.json` lists rule
alternatives better in EVERY mock. Mocks A and B share 148 of 150 runs and the CRN seed: correlated, not two
independent confirmations.
**Extensions (STATCHECK R4, no new sCMDs; mock_check.json "prior_pull_and_missing_run")**: posterior_lit.py with the
prior centre shifted by +-1 sd in mu0 and in E68 (`--centre-shift`), and with the truth run removed (`--drop-runs`).
The mock truth sits at the prior centre and the truth run is in the sample, whereas the real KS-best cells sit 1.5-2.1
prior sd from the centre and the prior moves the real ages by +0.6..+0.9 Gyr: the shifts measure how much of the
recovered age comes from the prior (on a 150-run stand-in of the real NGC 4147 table: -0.96 Gyr per sd(mu0),
-0.39 per sd(E68); STATFIX.md sect. 3).
**Landscape (STATCHECK R5; "landscape")**: best z, passing (run, age) counts at k = 2/3/4, z-band weights and ages and
the k2-k4 spread for the mock next to the real NGC 4147 W fit. Informational.
Informational only (printed, not part of the verdict): the errors of prod (strict, whole new grid), oldbox, box,
prior_k2/k4, prior_eq, prior_shift and prior_prodcell; whether t* is inside [p16, p84]; the truth run's share of the
weight; the per-age KS profile at t*. Expectations from the toy, given in advance: the flat box and the whole-grid
strict rule err old by up to ~+1 Gyr with a flat old side; prior_eq is ~0.08 closer to the truth than prior.
What the mocks can and cannot show:
- The truth sits at the prior centre and is one of the runs, so every variant's sd over-covers (toy: rmse/sd 0.1-0.35).
  The mocks test bias and pipeline integrity under a correct model, not the calibration of the sd, and not the prior's
  pull when prior and KS disagree (the R4 extensions measure that pull), nor the cut k (no misfit plateau).
- A PASS validates the statistics for NGC 4147-like W fits. It says nothing about whether W is the right model for the
  real clusters (M30/M55/M15-W).

### 4.4 Status
- 2026-12-11 01:53: `mock/A/READY` and `mock/B/READY` written after the checks of sect. 4.2. The driver runs the mocks
  after NGC4147_W and once STATS_FINAL.json exists (`driver/run_campaign.sh`: `mocks()`), with
  `fit_dir mock/<X> NGC4147 mock_<X>`, then `posterior_lit.py mock/<X>_refined NGC4147_W` and `mock_check.py mock/<X>_refined`.
- STATFIX (2026-12-11): mock_check.py rewritten for the revised criteria, extensions and landscape; the mock set-ups
  (`mock/A`, `mock/B`) and their READY files are unchanged. Tested on 150-run stand-ins of the real table
  (`statfix/stubA_refined`, `statfix/stubB_refined`: real data with a fake truth -> FAIL, as it should; STATFIX.md sect. 3).
- `mock_check.py` was first tested on a stand-in (`tests_stat/mockcheck_test_refined`: links to the production NGC 4147 W
  table with mock A's truth.json). It runs posterior_lit.py when the summary is missing, evaluates C1-C7 and writes
  mock_check.json. On real data with a fake truth it correctly reports FAIL (prior 14.52 vs "truth" 12.0: C1/C2 fail).
- Cost (INFERRED from the production timing): a production unit (124 cells x 13 ages) takes ~400 s, so a refit unit
  (640 cells) takes ~2000 s. One mock = 150 runs x 7 units ~ 580 CPU-h, ~2.2 h on 272 CPUs, plus refinement and bootstrap.

### 4.6 Second mock set (`lit_fits/mock2/`; user request 2026-12-14 after A and B came back BIASED; report `mock2/MOCK2.md`)
Design (decided before any of these mocks ran; same machinery as 4.1: `mock/code_mock` with the mock_obs switch, mock =
one draw of the pipeline's own generator with every model input from the real data, n_target = real fit-star count):
- **The truth model and the fit model may differ.** The catalogue is drawn with the TRUTH model's setup (iso, format,
  ages), the fit runs the FIT model's refit setup with obs = the mock (`mock2/make_mocks2.py`). Truth runs by the 4.1 rule,
  made explicit in `mock2/select_truths.py` (best 10 % at the truth age, age limit, standardised physics distance <= 0.6,
  Ying sets cocoef >= 1, set number in the fit's run list; first-mock truths excluded) -> `mock2/selection.json`.
- Known answer (W truth, NGC4147_W fit, prior NGC4147_W): **WC** set 10619 at 11.0 Gyr and **WD** 10161 at 14.5 Gyr, at
  the prior centre (16.35, 0.022) (are A/B's +0.4..+0.7 Gyr biases age-dependent?); **WE / WF** 10619 at 12.5 Gyr, E 0.022,
  mu606 16.28 / 16.43 = implied mu0 -0.94 / +1.06 prior sd (the prior's pull when the truth is NOT at the prior centre, in
  the sCMD itself rather than by shifting the prior, 4.3 R4).
- Cross-model (no pass/fail; the offset fit-model age - truth age is a MODEL-FAMILY offset): **YN** Ying's isochrone
  (set 10035, 12.4 Gyr) at NGC 4147's prior centre fitted with W; **YM** Ying's (21315, 12.4) at M30's centre (14.73, 0.048)
  fitted with W (M30_W refit setup built with make_lit_setups.py's logic in `mock2/M30_W_setup`); **WM** W (20649,
  16.4 Gyr) at M30's centre fitted with Ying's isochrones (M30_yingiso setup; his grid stops at 16.0, so WM's offset is
  <= -0.4 Gyr by construction). They ask whether the W-vs-Ying age differences of the real fits (NGC 4147, M30) are what
  the two model families do to the same cluster.
- 150 runs per mock (one fixed sample per fit setup, seed 20261214, truth set numbers included), seeds 31000011-17
  (distinct from crn_seed 20261025, bootstrap streams 0-9999 / 1e6+i / 2e6+i, check seeds 9e6+i, A/B 31000001/2).
- Checks before READY (`mock2/check_mock2.py` -> `mock2/tests/<X>/`): fit- and truth-setup contexts have obs = mock and
  the real fit's ridge, zp map, radial stars, n_trace, n_target, windows (all True x7); truth-cell KS under the truth model
  within a 170-200-realisation production-style null at the truth cell (percentiles 3.0-88.5, all consistent);
  cross-model previews of the fit model's KS at 3-6 ages; a reduced worker unit for WM (dsep fit on M30) re-scores
  exactly. All truth cells fit the REAL data badly (KS 0.10-0.38, as A/B 0.22/0.23): the real KS-best cells are 1.5-2 sd
  from the prior centre, so these mocks test the estimator, not the real clusters' distance tension.
- Evaluation: `lit_fits/mock2_check.py MOCK_REFINED_DIR` (prior_fit and fit_var from truth.json): every variant's age
  error with MC and paired MC sd, posterior implied mu0 and E vs the truth; known-answer mocks get the 4.3 verdict from
  mock_check.py itself; `mock2/variant_decision2.json` combines the known-answer mocks (correlated: shared runs, CRN).
- Status 2026-12-14: all 7 READY, `mock2/ALL_READY.json`; the driver runs them (`mocks2()`, ~5000-6000 CPU-h INFERRED).

## 5. Results so far (literature prior on the existing production grids; `results.md`, `results_table.png`, `results.csv`)

Rows marked "production grid" are FINAL: NGC 6362, 47 Tuc and M15 are not refitted, because their prior previews are not
truncated by their grids (lit_boxes BOXES.md sect. 5). The other rows are old-grid previews until their refits finish;
the driver then reruns posterior_lit.py and collect_results.py. All numbers are VERIFIED outputs of posterior_lit.py
(`production_lit/<FIT>/summary.json`; regenerated by STATFIX 2026-12-11: primary centres unchanged, ± rule added, ladder
with the conditional sd).

| fit | status | production (old box) | literature prior: mean ± sd ± MC ± rule | total | n_eff | runs | ladder (sd_c) | rule range | flags | best z | implied mu0 (z) | E68 (z) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| M15_DSEP4 | production grid | 14.21 ± 0.18 | **14.19 ± 0.18 ± 0.05 ± 0.09** | 0.20 | 8 | 43/500 | 14.18–14.19 | 14.00–14.19 (k2: none) |  | +2.24 | 15.289 (+2.4) | 0.0949 (-0.5) |
| M15_W | production grid | 15.83 ± 0.14‡ | **15.71 ± 0.25 ± 0.02 ± 0.11** | 0.27 | 39 | 569/984 | 15.70–15.72 | 15.61–15.84 | ‡ | +0.95 | 15.103 (-0.2) | 0.0717 (-2.4) |
| M15_yingiso | production grid | 12.57 ± 0.78* | **12.50 ± 0.49 ± 0.03 ± 0.10** | 0.51 | 62 | 175/500 | 12.50–12.70 | 12.37–12.58 |  | +0.04 | 15.253 (+1.9) | 0.0873 (-1.1) |
| M30_W | old-grid preview (refit pending) | 16.36 ± 0.39* | **16.46 ± 0.34 ± 0.04 ± 0.06** | 0.35 | 26 | 158/986 | 16.43–16.48 | 16.34–16.46 | * | +1.17 | 14.566 (-0.4) | 0.0223 (-2.3) |
| M30_yingiso | pending | — | pending | | | | | | | | | |
| M55_W | old-grid preview (refit pending) | 15.47 ± 1.20* | **16.05 ± 0.70 ± 0.04 ± 0.02** | 0.70 | 139 | 452/991 | 16.01–16.11 | 16.02–16.06 | * | +0.33 | 13.578 (+0.7) | 0.0955 (-1.8) |
| M55A_W | pending | 15.47 ± 1.20* | pending | | | | | | | | | |
| M55_yingiso | pending | — | pending | | | | | | | | | |
| NGC4147_W | old-grid preview (refit pending) | 13.89 ± 1.59* | **14.52 ± 1.46 ± 0.09 ± 0.25** | 1.48 | 177 | 553/983 | 14.19–14.98 | 14.22–14.71 | * | -0.51 | 16.330 (+0.5) | 0.0112 (-0.9) |
| NGC4147_yingiso | old-grid preview (refit pending) | 12.55 ± 0.79* | **12.90 ± 0.89 ± 0.05 ± 0.36** | 0.96 | 74 | 323/977 | 12.81–13.18 | 12.62–13.33 | * | -1.12 | 16.402 (+1.5) | 0.0142 (-0.7) |
| NGC5053_W | old-grid preview (refit pending) | 13.27 ± 1.68* | **14.14 ± 1.54 ± 0.10 ± 0.75** | 1.72 | 212 | 548/992 | 13.57–15.02 | 12.66–14.16 | * | +0.74 | 16.180 (+0.5) | 0.0068 (-0.8) |
| NGC5466_W | old-grid preview (refit pending) | 11.36 ± 0.83* | **11.93 ± 0.96 ± 0.08 ± 0.65** | 1.16 | 55 | 222/997 | 11.82–12.78 | 11.36–12.66 | * | +0.27 | 16.066 (+1.3) | 0.0125 (-0.3) |
| NGC6362_W | production grid | 12.47 ± 1.31* | **12.35 ± 0.88 ± 0.02 ± 0.03** | 0.88 | 243 | 716/999 | 12.12–12.56 | 12.34–12.39 |  | +0.14 | 14.454 (-0.1) | 0.0719 (-0.0) |
| 47Tuc_DSEP4 | production grid | 11.72 ± 0.66 | **11.64 ± 0.70 ± 0.17 ± 0.14** | 0.73 | 9 | 30/995 | 11.62–11.67 | 11.64–11.93 (k2: none) |  | +2.03 | 13.334 (+1.4) | 0.0244 (-0.4) |
| 47Tuc_W | production grid | 11.87 ± 0.61 | **11.88 ± 0.55 ± 0.05 ± 0.28** | 0.62 | 17 | 42/687 | 11.87–11.90 | 11.59–12.15 |  | +1.44 | 13.314 (+1.0) | 0.0259 (-0.3) |

How to read them (INFERRED from sect. 1-3 unless stated):
- **NGC 6362 W 12.35 ± 0.88 (MC 0.02).** The cleanest case: no truncation, no ceiling, rule range 12.34-12.39. It sits on
  the prior (mu0 z -0.1, E z -0.0). The ladder (12.12-12.56) is the main systematic.
- **47 Tuc DSEP4 11.64 ± 0.70 and W 11.88 ± 0.55.** Stable against the ladder (<= 0.05). The best fits are z +2.03 / +1.44
  above the null, so only 30 / 42 runs carry weight. n_eff is 9 (DSEP4, MC 0.17) and 17 (W). The DSEP4 rule range
  11.64-11.93 comes from the shifted null; k = 2 admits no cell.
- **M15 DSEP4 14.19 ± 0.18.** n_eff 8, best z +2.24, k = 2 admits no cell. The posterior sits +2.4 prior sd beyond the
  literature mu0 (audit F04). Its weight lies at 13.9-14.5 Gyr with none at 14.6-15.0 (production_lit/M15_DSEP4/
  hist_age.csv): 81 % is above 14.0 Gyr, but this is not a pile-up at the 15-Gyr grid edge (age_ceiling 0.00). Its sd is NOT a credible
  width (audit F15): the shifted null gives 14.00, and audit F15 found 13.89 ± 0.84. Quote it with that caveat.
- **M15 W 15.71 ± 0.25‡.** 99 % of the weight in the top Gyr and 18 % at the age ceiling; E68 2.4 prior sd below the
  literature. An isochrone failure (audit F12), not an age.
- **M15 Ying-iso 12.50 ± 0.49** (n_eff 62; mu0 +1.9 prior sd).
- **Old-grid previews of the refitted clusters** (†; replaced when the refits finish): NGC 4147 W 14.52, NGC 5053 14.14
  and NGC 5466 11.93 have rule ranges 14.22-14.71, 12.66-14.16 and 11.36-12.66 (sect. 3.5) and ladder ranges as large.
  For these small-N fits the reported age is a statement about the rule and the distance scale as much as about the data.

## 6. Files, interfaces, open items

Code (all in `lit_fits/`; no git commit: CONTEXT says the driver backs up code; it runs polaris/push_code.sh at its end):
- `posterior_lit.py REFINED_DIR FIT [--var VAR] [--out OUT] [--boot B] [--no-plots]`: the estimator. Default OUT =
  REFINED_DIR/posterior_lit. It refuses to write inside a production dir. FIT names: the 9 refits of make_lit_setups.py
  plus NGC6362_W, 47Tuc_DSEP4, 47Tuc_W, M15_DSEP4, M15_W, M15_yingiso; mocks use NGC4147_W.
  - Outputs: summary.json ("primary", "variants", "reproduction", null, prior, best cell), summary.csv,
    posterior_summary_<variant>.csv (all parameters, production format), hist_age.csv, ks_profile.csv, posterior.png,
    ks_profile.png. ~20-70 s per fit on the login node.
  - The prior comes from boxes_core.json at full precision; it is asserted equal to BOXES.json's rounded values.
  - The lit variants keep only rows inside the declared grid and runs in runs.txt; the production rule keeps the file's
    rows, as production did.
- `collect_results.py` (no arguments) -> `results.csv`, `results.md`, `results_table.png` (style of ../age_table.py).
  - It reruns posterior_lit.py on production dirs (into `production_lit/<FIT>/`) when the summary is missing or older
    than posterior_lit.py. For refits it runs posterior_lit.py only if the refit has finished and has no summary.
  - Missing refits are shown as "old-grid preview" (†) or "pending"; tested with every refit missing.
  - M55A_W's production comparator is the production M55 W fit (old [alpha/Fe]).
- `mock_check.py MOCK_REFINED_DIR` -> verdict + MOCK_REFINED_DIR/mock_check.json (criteria sect. 4.3, revised by
  STATFIX), the R4 extension runs in MOCK_REFINED_DIR/posterior_lit_tests/<tag>/, and mock/variant_decision.json once
  two mocks are checked.
- STATFIX additions to `posterior_lit.py`: `--centre-shift A,B` and `--drop-runs RUNS` (tests); summary.json blocks
  "frontier", "tolerance_curve", "age_gaps", "ladder", per-variant "diff_vs_prior"/"mc_sd_diff_vs_prior", primary
  "rule_*" and "total_sd_with_rule"; variants prior_sum and prior_sd08. `statfix/ascent/ascent.py` = the sampled
  product ascent (R8b, login node, resumable).
- `mock/make_mocks.py`, `mock/check_mock.py`, `mock/code_mock/` (+ `mock/code_mock.diff`), `mock/A`, `mock/B` (READY),
  `mock/A_refined/code`, `mock/B_refined/code` (links), `mock_tests/<A|B>/` (truth_check.json, null_*.csv,
  null_check.json; A: unit/, unit_check.json).
- `toy/toy_model.py`, `toy/run_all_toy.sh`, toy outputs; `tests_stat/unit_checks.py` (+ unit_dir/, unit_checks.json),
  `tests_stat/cut_sensitivity.py` (+ .json), `tests_stat/mockcheck_test*` (stand-in for mock_check);
  `production_lit/<FIT>/` (12 production fits); `logs_stat/` (run scripts and logs).

Open items and caveats for STATCHECK / STATFIX:
1. The cut sensitivity on real grids (sect. 3.5) is the largest open statistical question. Neither the toy nor the
   mocks can settle it (no misfit plateau); it is now carried in every headline as "± rule". A misspecified mock
   (STATCHECK O1) or a K x N rescoring (to make k = 2 usable) would be needed to narrow it.
2. The primary inherits the audit's unresolved approximations: one CRN draw per cell, a profiled (not marginalised)
   (mu, E), a null that is not minimised, and a stage-2 + local-descent minimiser that only scores cells near the KS
   minimum. With a prior, cells near the prior centre far from the KS minimum may never be scored. On the refit grids the
   descent covers the whole +-4 sigma box only where the KS leads it; production cell x prior agrees with the product
   choice within 0.03 Gyr (S1; prior_prodcell here). STATFIX measured the minimiser's truncation of the prior by a
   product ascent on samples: -0.006 ± 0.018 (NGC 4147 W), -0.030 ± 0.015 Gyr (NGC 5466 W) (sect. 1.6). A K x N
   rescoring (audit step 9) would remove the first three. The CRN-seed term (STATCHECK O2: a second crn_seed on a subset)
   is still not quantified and is not in any total.
3. The toy assumes Gaussian common noise, a rigid valley, no E dimension, independent noise along age within a run, and
   no age-dependent W misfit. It calibrates the primary only under those assumptions (sect. 3.4).
4. MC errors are small (0.02-0.10) except for the large-N fits with few runs: 47 Tuc DSEP4 0.17 (n_eff 9), M15 DSEP4
   0.05 (n_eff 8, so the bootstrap itself is uncertain).
5. The mocks place the truth at the prior centre and include the truth run, so they test bias, not sd calibration.
   NGC 4147 is a small-N fit; the large-N regime (M15/47 Tuc, n_eff < 20) is not mock-tested.
6. The prior's pull is now measured on each mock by shifting the prior centre +-1 sd (mock_check.json; stand-in:
   -0.96 Gyr per sd(mu0)). Not done: a mock whose truth is off the prior centre in its sCMD (needs Slurm); a misspecified
   mock (O1); a K x N mock; mocks for other clusters; a toy with t* drawn from the age prior (O8).

END OF REPORT
