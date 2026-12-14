# MOCK2: second injection-recovery mock set (WC, WD, WE, WF, YN, YM, WM)

Started 2026-12-14 (agent). Report appended as results come in. "Verified" = computed/checked by me in this session;
"inferred" = reasoning without direct check.

## 1. Truth-run selection (VERIFIED; `mock2/select_truths.py` -> `mock2/selection.json`)

Rule of the first mocks (STATS.md 4.1), made explicit in select_truths.py docstring: best KS at the truth age in the best 10 % of runs of the reference table; age limit >= 17 (W) or > truth age (Ying); standardised Euclidean physics distance ([Fe/H], Y, [alpha/Fe], CMIXLA) <= 0.6; Ying sets cocoef >= 1; set number in the FIT model's run list; NGC 4147 W: the first mocks' truths 10423/11249 excluded (new runs).

| key | age | run | reference table | best KS | z (table null) | top-10% z | rank | phys dist | cocoef | age limit |
|---|---|---|---|---|---|---|---|---|---|---|
| W4147 | 11.0 | 10619 | ying8_W14v7/fits/NGC4147_refined | 0.05875 | +8.11 | +8.31 | 93/983 | 0.60 | 1.092 | 17.1 |
| W4147 | 12.5 | 10619 | ying8_W14v7/fits/NGC4147_refined | 0.02266 | +1.36 | +2.12 | 34/983 | 0.60 | 1.092 | 17.1 |
| W4147 | 14.5 | 10161 | ying8_W14v7/fits/NGC4147_refined | 0.02731 | +2.23 | +2.85 | 53/981 | 0.30 | 0.781 | 17.1 |
| YN | 12.4 | 10035 | ying8_W14v7/lit_fits/fits/NGC4147_yingiso_refined | 0.01312 | -0.44 | +0.39 | 14/969 | 0.28 | 1.066 | 16.2 |
| YM | 12.4 | 21315 | ying8_W14v7/lit_fits/fits/M30_yingiso_refined | 0.01732 | +1.59 | +2.73 | 10/996 | 0.27 | 1.454 | 16.2 |
| WM | 16.4 | 20649 | ying8_W14v7/fits/M30_refined | 0.01985 | +2.24 | +3.21 | 19/983 | 0.36 | 1.345 | 17.1 |

Adopted: WC = W 10619 at 11.0; WD = W 10161 at 14.5; WE/WF = W 10619 at 12.5 (the rule's pick at 12.5; same set and age,
only the distance differs); YN = Ying 10035 at 12.4; YM = Ying 21315 at 12.4 (M30); WM = W 20649 at 16.4 (M30).
Note (verified): at 11.0 Gyr no W run fits the REAL NGC 4147 well (top-10 % threshold z = +8.31; real cluster is older), so
"well-fitting" at 11.0 is relative; 10619 is also the rule's pick at 12.5 (z +1.36), i.e. a genuinely well-fitting set.
Note: WM's truth age 16.4 is above the top of Ying's age grid (16.0; the set's Ying age limit is 16.2): the fit model
cannot reach the truth age by construction (as specified by the user).

## 2. Mock construction (VERIFIED; `mock2/make_mocks2.py` -> `mock2/make_mocks2.log`)

`make_mocks2.py` (copy + generalisation of `mock/make_mocks.py`; `mock/` and the production code untouched; code links
point at the existing `mock/code_mock`, whose only change vs the frozen code is the `mock_obs` switch, `mock/code_mock.diff`).
The catalogue is drawn with the TRUTH setup's context (`context(truth setup)` -> `model(run, age)` ->
`make(RandomState(seed), mu, E, with_radius=True)`), the fit dir gets the FIT setup + `obs` = mock + `mock_obs` = true.
M30_W setup built with make_lit_setups.py's own `FITS["M30_W"]` and `grids()` into `mock2/M30_W_setup/` (fits/M30_W not
created): dm [14.26, 15.195, 0.01], E [0.0, 0.1025, 0.01], refine E [0.0, 0.1005, 0.001] = M30_yingiso's grid (True);
runs = production fits/M30/runs_all.txt (1000), age limits = fits/M30/age_limits.json.
Run samples (seed 20261214, one per FIT setup, `run_samples()`): NGC4147_W sample (WC, WD, WE, WF, YN) contains the truth
sets 10035, 10161, 10619; M30_W sample (YM) and M30_yingiso sample (WM) contain 20649 and 21315 where in the list.

| mock | kind | truth model / run / age | mu606, E68 | implied mu0 (offset in prior sd) | seed | stars (= real n_target) | fit setup | truth set's fit age limit |
|---|---|---|---|---|---|---|---|---|
| WC | known-answer | W 10619, 11.0 | 16.35, 0.022 | 16.2910 (-0.01) | 31000011 | 4203 | NGC4147_W | 17.1 |
| WD | known-answer | W 10161, 14.5 | 16.35, 0.022 | 16.2910 (-0.01) | 31000012 | 4203 | NGC4147_W | 17.1 |
| WE | known-answer | W 10619, 12.5 | 16.28, 0.022 | 16.2210 (-0.94) | 31000013 | 4203 | NGC4147_W | 17.1 |
| WF | known-answer | W 10619, 12.5 | 16.43, 0.022 | 16.3710 (+1.06) | 31000014 | 4203 | NGC4147_W | 17.1 |
| YN | cross-model | Ying 10035, 12.4 | 16.35, 0.022 | 16.2910 (-0.01) | 31000015 | 4203 | NGC4147_W | 17.1 |
| YM | cross-model | Ying 21315, 12.4 | 14.73, 0.048 | 14.6014 (+0.01) | 31000016 | 8441 | M30_W (mock2/M30_W_setup) | 17.1 |
| WM | cross-model | W 20649, 16.4 | 14.73, 0.048 | 14.6014 (+0.01) | 31000017 | 8441 | M30_yingiso | 16.2 (Ying grid top 16.0) |

Prior centres (posterior_lit.prior_of): NGC 4147 mu606 16.3515, E68 0.02226, mu0 16.2918 +- 0.0749, E sd 0.01175;
M30 mu606 14.7284, E68 0.0477, mu0 14.6006 +- 0.0851, E sd 0.01116. WE/WF: mu0 +-1 sd = 16.2169/16.3667 -> mu606
16.2759/16.4257 at E 0.022 -> nearest 0.01 nodes 16.28/16.43 (-0.94/+1.06 sd). All CSV round trips exact to < 1e-12.

## 3. Checks before READY (`mock2/check_mock2.py`, outputs `mock2/tests/<NAME>/`)

Note: no script for the first mocks' truth-run choice exists on disk (grep for 10423 in lit_fits/*.py finds only
mock/make_mocks.py, which hard-codes the runs); select_truths.py is my explicit implementation of the STATS.md 4.1 wording
("standardised distance ... <= 0.6" read as the Euclidean norm of the four standardised parameters: INFERRED reading).

### 3.1 Contexts (VERIFIED; `tests/<NAME>/truth_check.json`)
For every mock: the FIT-setup context of the mock dir (setup.json + refine override, as the driver runs it) has
obs == mock_obs.csv (True x7); the TRUTH-setup context with the mock also (True x7); ridge, zp map, radial stars,
n_trace, n_target, V window, KS/KDE windows of both equal the REAL fit's context (fit setup without the mock): True x7
(`all_inputs_equal`); p_obs differs from the real one (True x7). n_target = real fit-star count: NGC 4147 4203 (x5),
M30 8441 (x2); obs3 = 4203 / 8441 (all mock stars in the KS window).

| mock | fit iso_format | truth iso_format | truth-cell KS (CRN draw) | = regenerate (truth model) | 20 other seeds mean +- sd | truth cell vs REAL data |
|---|---|---|---|---|---|---|
| WC | mist | mist | 0.02096 | 0.02096 | 0.01578 +- 0.00512 | 0.09857 |
| WD | mist | mist | 0.01235 | 0.01235 | 0.01108 +- 0.00367 | 0.22929 |
| WE | mist | mist | 0.01805 | 0.01805 | 0.01051 +- 0.00279 | 0.19495 |
| WF | mist | mist | 0.02316 | 0.02316 | 0.02568 +- 0.00633 | 0.14855 |
| YN | mist | dsep | 0.01179 | 0.01179 | 0.01267 +- 0.00359 | 0.19465 |
| YM | mist | dsep | 0.01252 | 0.01252 | 0.00979 +- 0.00267 | 0.16311 |
| WM | dsep | mist | 0.00591 | 0.00591 | 0.00948 +- 0.00202 | 0.38019 |

The truth cells fit the REAL data badly (KS 0.10-0.38), as for mocks A/B (0.221/0.231, mock_tests/A|B/truth_check.json):
the real data's KS-best cells lie away from the literature-prior centre (e.g. YN's set 10035 best real cell at
(16.48, 0.007), selection.json; WM's set 20649 best real cell at (14.60, 0.010)), so a mock at the prior centre is a
cluster unlike the real one in distance/reddening. This is the specified design, noted, not a defect.

### 3.2 Null chunks
The first attempt (7 processes x 100 realisations in parallel) was killed (exit 137, login-node limit; INFERRED memory,
~450 MB per process). Rerun with `mock2/run_nulls.sh`: chunks of 50, 3 at a time, OMP threads 1 (results in 3.4 below).

### 3.3 `lit_fits/mock2_check.py` tested on stand-ins (VERIFIED)
Stand-ins in `mock2/tests/standin_{ka,cm}_refined` link mock A's finished refined tables (mock/A_refined, read-only).
- known-answer path (`tests/standin_ka.log`; truth = mock A's): runs mock_check.py's own main() (its mock/variant_decision.json
  update switched off) and reproduces mock A exactly: VERDICT BIASED, primary 12.68 +- 1.14, error +0.6775 (=
  mock/variant_decision.json 0.6775005), prior_dgauss +0.15 (paired d -0.527, MC 0.044), C3 prod dmu0 -0.028 / dE +0.0100,
  prior pull -0.77 Gyr per sd(mu0); 3 min 42 s on the login node (with the nulls running).
- cross-model path (`tests/standin_cm.log`; fake truth 12.4 "Ying"): prints offsets (primary +0.28, MC 0.088; dgauss -0.25;
  prod +0.45), fit quality, the truth set's best KS per age, writes mock2_check.json; 39 s.
- `mock2/variant_decision2.json` (combination over mock2/*_refined known-answer mocks) is written by the driver's runs.

### 3.4 Truth-cell KS vs a small null at the truth cell, under the TRUTH model (VERIFIED; `tests/<NAME>/null_check.json`)
Null = `bootstrap.realisations(truth-model context, run, age, mu, E, ids, resample_ast=True, fresh_reference=True)`
(the production null). Real-fit nulls for reference: the truth model's and the fit model's real refined fits.

| mock | n null | null mean | null sd | truth-cell KS | z | percentile | consistent (0.5-99.5) | truth model's real null | fit model's real null |
|---|---|---|---|---|---|---|---|---|---|
| WC | 170 | 0.01613 | 0.00577 | 0.02096 | +0.84 | 79.4 | True | 0.01538+-0.00535 | 0.01538+-0.00535 |
| WD | 200 | 0.01584 | 0.00526 | 0.01235 | -0.66 | 28.5 | True | 0.01538+-0.00535 | 0.01538+-0.00535 |
| WE | 200 | 0.01616 | 0.00533 | 0.01805 | +0.35 | 69.5 | True | 0.01538+-0.00535 | 0.01538+-0.00535 |
| WF | 200 | 0.01607 | 0.00547 | 0.02316 | +1.30 | 88.5 | True | 0.01538+-0.00535 | 0.01538+-0.00535 |
| YN | 200 | 0.01618 | 0.00568 | 0.01179 | -0.77 | 22.0 | True | 0.01545+-0.00533 | 0.01538+-0.00535 |
| YM | 200 | 0.01151 | 0.00399 | 0.01252 | +0.25 | 66.0 | True | 0.01116+-0.00386 | 0.01124+-0.00384 |
| WM | 200 | 0.01113 | 0.00380 | 0.00591 | -1.38 | 3.0 | True | 0.01124+-0.00384 | 0.01116+-0.00386 |

(WC: 170 realisations, ids 0-19 and 50-199; the others 0-199.) All 7 consistent. The small nulls agree with the real fits'
nulls to <= 5 % in mean (null isochrone-independent, as F67). WM's CRN draw is low (3rd percentile), its 20 other seeds
average 0.00948 (z -0.43): a lucky draw of the CRN stream, not a defect (INFERRED).

### 3.5 Cross-model previews (VERIFIED numbers; `tests/<NAME>/preview_*.json`, `preview*.log`)
FIT model, truth set number only, CRN draw (as the grid scores), coarse (mu, E) box truth +-0.08 x +-0.016 (steps 0.02 x
0.008); best KS per age (z vs the mock's small null). A preview, not a fit: one set, coarse box, several minima sit on the
box edge (YN 11.6/12.0/14.0, YM 12.0/14.0/14.6, WM 14.4/14.8 at mu or E edges), so the true per-age minima can be lower.
- YN (W fit, null 0.0162 +- 0.0057): 11.6 0.0393 (16.43, 0.038); 12.0 0.0118 (16.43, 0.030); 12.4 0.0242 (16.39, 0.022);
  12.8 0.0185 (16.33, 0.022); 13.4 0.0129 (16.27, 0.014); 14.0 0.0296 (16.27, 0.006). W fits this Ying mock at z < 0 at
  12.0 and 13.4 with the age-distance degeneracy visible (older -> shorter mu); the CRN KS is noisy age to age.
- YM (W fit, null 0.0115 +- 0.0040): 12.0 0.0284; 12.4 0.0322; 12.8 0.0275; 13.4 0.0262 (14.69, 0.040); 14.0 0.0243
  (14.65, 0.032); 14.6 0.0801. Set 21315 under W does not reach the null (z >= +3.2) in this box; other runs/cells may.
- WM (Ying fit, null 0.0111 +- 0.0038): 14.4 0.0255; 14.8 0.0425; 15.2 0.0243; 15.6 0.0433; 16.0 0.0196 (14.69, 0.048;
  z +2.2). His grid stops at 16.0, below the truth 16.4.

### 3.6 Reduced worker unit, WM (VERIFIED; `tests/WM/unit_check.json`)
The most different code path (M30, dsep-format fit isochrones, mock_obs): set 20649, ages 15.6/15.8/16.0, dm 14.70-14.76,
the WM setup otherwise. worker / refine / collect / merge exit codes 0/0/0/0; units/20649/20649_15.6-16.0.{ks,js}.csv and
refine/units/... written; 67 merged rows; 4 rows re-scored directly agree to <= 4e-17 (recompute_ok True); obs is the mock
(True); best 0.01939 at 16.0 Gyr (14.70, 0.048). Worker 64 s, total 124 s. (The NGC 4147 W path was unit-tested for mock A,
STATS.md 4.2; the M30 W path differs from it only by inputs.)

### 3.7 Cost (INFERRED from STATS.md 4.4's timing: ~580 CPU-h per 150-run NGC 4147 W mock)
WC/WD/WE/WF/YN ~580 CPU-h each; YM (M30 W: 1034 cells per (run, age) vs 640, 2x the stars) ~2-3x that; WM (Ying, 41 ages
instead of 91, M30) ~1-1.5x. Order of 5000-6000 CPU-h in all, i.e. ~20 h on 272 CPUs.

## 4. READY (VERIFIED)
Final per-mock verification (all required files; truth.json keys name, kind, cluster, truth_model, fit_model, truth_run,
truth_age, mu, E, implied_mu0, prior_fit, fit_var, seed, runs; code links -> mock/code_mock for <X> and <X>_refined;
setup obs = mock, mock_obs true; 150 distinct runs incl. the truth set; age limits for exactly those runs; context and null
checks passed): OK x7. `READY` written in WC, WD, WE, WF, YN, YM, WM; `mock2/ALL_READY.json` = {"ok": true, "mocks":
["WC","WD","WE","WF","YN","YM","WM"], ...}. STATS.md sect. 4.6 inserted before sect. 5 (nothing else changed; pre-edit copy
`mock2/tests/STATS.md.before_4.6`).

Files written (all inside lit_fits): mock2/{select_truths.py, selection.json, make_mocks2.py, make_mocks2.log,
check_mock2.py, run_nulls.sh, M30_W_setup/, <X>/, <X>_refined/code, tests/}, lit_fits/mock2_check.py, STATS.md (4.6).
Nothing in mock/, fits/, production dirs or code was edited; no Slurm jobs. The driver needs nothing new: mocks2() reads
cluster / prior_fit / fit_var from truth.json and runs mock2_check.py.

Open points / caveats:
- The truth-run rule's "standardised distance" reading is mine (INFERRED); WC and WE/WF share set 10619 (the rule's pick at
  11.0 and 12.5), so those three mocks are correlated beyond the shared run sample and CRN seed.
- WM cannot recover 16.4 by construction (Ying grid top 16.0): read its offset as an upper bound on the family offset.
- All truth cells sit at the prior centre (or +-1 sd) where the real data fit badly; the cross-model offsets are what the
  families do to a cluster at the literature distance, not a reproduction of the real fits' (mu, E).
Backup: no git commit / push_code.sh run by this agent (CONTEXT.md: "No git commits (the driver backs up code)").

END OF REPORT
