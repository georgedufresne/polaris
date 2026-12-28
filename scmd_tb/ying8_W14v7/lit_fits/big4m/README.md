# big4m: the 2D KS against a 4,000,000-star synthetic CMD (Martin Ying's sample size)

2026-12-27. The user asked: "can we test m30 ... generates 4,000,000 synthetic stars ... and then let's see what the
posterior looks like? with the bootstrap there will have to be one side that is normal amount of observed. then one side
the 4mil".

## Why
Our sCMDs have as many stars as observed (M30: 8,441 in the KS window); Martin's code (runsCMD.py ->
TestCMDPAR.sh ... 4000000) draws 4M per (set, age). Each of our KS values therefore carries the model draw's noise,
about one of his weighting widths (0.003), so many sets and ages tie and the posterior is wider
(compare/vcbox/width_check.txt). This test changes only the sample size.

## What
- `scmd4m.py`: the fit's own frozen code, setup and generator (make_scmd_ast, ridge cut, AST errors), with a widened
  box so a big sCMD drawn at one cell can be scored at nearby (mu, E) by shifting the observed stars, as Martin's
  vorbin_chi2.py KS_2d.evaluate does. ECDF from a cumulative histogram (0.0005 x 0.001 mag), bilinear.
- `fit4m.py`: every (set, age) of M30_VCBOX99: a ~4M sCMD at its n_obs best cell (crn seed), the fit's own lattice
  (mu 0.01, E 0.001) within +-0.03 / +-0.012, redrawn at the minimum when it is >= 0.02 mag away in mu; then a fine
  search (mu 0.0025, E 0.0001) as his continuous optimiser.
- `boot4m.py`: the null, our bootstrap (fresh n_obs reference with all ASTs, model with an AST resample) with a ~4M model.
- `post4m.py`: strict posterior (and his Gaussian rule, both with our 3-sigma cut) vs the n_obs fit, his file and Table 7.
- `run_big4m.sh`: the chain (planner prefix lm30big4m, top rank; CPUs from draining NGC6362_W8).

## Checks (pilot.py, pilot2.py, unit_test.py; outputs pilot_*.txt)
- Code and setup load right: the standard KS of the null cell reproduces the grid's row (0.017937).
- Histogram counting vs exact counting on the same 4M sCMD: 0.022204 vs 0.022214 (400k: -5e-6).
- Shift vs exact 4M regeneration near the minimum: +0.0001 at 0.01 mag, -0.00004 at 0.015, +0.0003 to +0.0005 at
  0.04-0.05 (hence the redraw rule at 0.02).
- The strict rule in post4m.py on the n_obs fit's rows gives its published posterior (12.38 +- 0.62, 72 sets).
- Timing: ~14 s per (set, age) (one 4M draw), 1.3 GB.

## Found on the way
- The KS is very sharp in E: 0.0025 in E moves it from 0.020 to 0.043 (pilot2_m30.txt). Our 0.001 lattice in E can
  leave up to ~0.004 on a cell's best KS, more than his whole weighting width; his optimiser searches E continuously.
- At the n_obs fit's best cell the 4M KS is 0.0222 vs 0.0179 with n_obs stars: the best fits are partly lucky draws.

## Results
`m30_4m_posterior.txt`, `m30_4m_posterior.png`, `M30_VCBOX99_4M/post4m_summary.json`.
