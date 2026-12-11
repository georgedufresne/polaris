# Injection-recovery mock B of NGC 4147 (lit_fits statistics; STATS.md sect. 4)

Truth: W v1.4 run 11249 at 13.5 Gyr, mu606 = 16.35, E68 = 0.022 (implied mu0 16.291;
the refine-grid nodes nearest the literature-prior centre mu606 16.351, E68 0.0223 of lit_boxes/BOXES.json).
Mock catalogue `mock_obs.csv` (v, i, vi, r): 4203 stars = the real fit-star count, drawn by the pipeline's own
generator, `ASTContext.model(11249, 13.5)` -> `make(RandomState(31000002), mu, E, with_radius=True)`, with every
model input built from the real NGC 4147 data. Built by `../make_mocks.py`.

How the mock enters the fit: `code` links to `../code_mock`. That is the frozen pipeline code plus one Setup field
`mock_obs` and two lines (`../code_mock.diff`): after every model input has been built from the real data (ridge,
colour zero-point map, AST windows, radial stars, n_target), the observed stars are replaced by `obs` = mock_obs.csv.
The mock is already processed like every model sCMD (AST errors, binaries, its own ridge and cut), so it is not passed
through the raw-data zero-point map and ridge cut again. Everything else = `../../fits/NGC4147_W` (new grid
dm 15.99-16.78 x E 0-0.07, refine E step 0.001, same statistics, same crn_seed 20261025).

Files: setup.json (NGC4147_W's + obs/mock_obs), runs.txt (150 runs, one per line: both truth runs [10423, 11249] + 148
random, seed 20261211; the same set for A and B), age_limits.json (NGC4147_W's for these runs), refine/setup_override.json
(NGC4147_W's), truth.json.

Checks before READY (`../check_mock.py`, outputs `../../mock_tests/B/`):
- the context's obs is the mock, and its ridge, zero-point map, radial stars and n_target (4203) equal the real fit's;
- the truth cell's KS against the mock (CRN draw) is 0.01856: z = +0.47, percentile 74.0 of a
  200-realisation null at the truth cell (mean 0.01609, sd 0.00531); consistent;
- mock A only: one reduced worker unit plus refinement and merge ran in `../../mock_tests/A/unit/` and wrote its CSVs; its
  rows re-score exactly.

The driver runs this dir with `fit_dir` (grid -> KS refinement -> bootstrap -> lit_statistics.py) into `../B_refined`, then
`posterior_lit.py ../B_refined NGC4147_W` and `mock_check.py ../B_refined`. The pass/fail criteria are in STATS.md
sect. 4.3. The plotting scripts the driver also runs (ying8_best3_and_null.py, refined_plots.py) may show the REAL
NGC 4147 photometry (they read obs_raw); they are not part of the test.
