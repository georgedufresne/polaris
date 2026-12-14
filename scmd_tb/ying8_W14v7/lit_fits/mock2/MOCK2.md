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

