# Mock WE (lit_fits second mock set; STATS.md sect. 4.6; report ../MOCK2.md)

Purpose: known answer: prior pull, truth implied mu0 ~1 sd SHORT of the prior centre (12.5 Gyr).
Kind: known-answer; cluster NGC4147. Truth: W v1.4 set 10619 at 12.5 Gyr,
mu606 = 16.28, E68 = 0.022 (implied mu0 16.221, -0.94 prior sd from the
literature-prior centre mu0 16.2918; E -0.02 sd). Truth setup /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/NGC4147_W/setup.json
(iso /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_ngc4147w1000/{run}/isos/isochrones_example.txt, format mist).
Mock catalogue `mock_obs.csv` (v, i, vi, r): 4203 stars = the real fit-star count, drawn by the pipeline's own
generator with the TRUTH setup: `context(truth setup).model(10619, 12.5)` ->
`make(RandomState(31000013), mu, E, with_radius=True)`, every model input built from the real NGC4147 data.
Built by `../make_mocks2.py` (truth run chosen by `../select_truths.py`, `../selection.json`).

Fit: W v1.4, setup /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/NGC4147_W/setup.json with obs = mock_obs.csv and mock_obs = true (`setup.json`), its refine
override (`refine/setup_override.json`), 150 runs (`runs.txt`, one per line; truth set number included; fixed random
sample seed 20261214), the fit's age limits for them (`age_limits.json`; truth set's 17.1),
fit age grid 8.0-17.0 Gyr. `code` and `../WE_refined/code` -> /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/mock/code_mock
(frozen code + the mock_obs switch, ../../mock/code_mock.diff). Literature prior for posterior_lit: NGC4147_W,
var /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/ngc4147_1000/var/varfeh-182.{run}.

Checks before READY (`../check_mock2.py`, outputs `../tests/WE/`):
- fit-setup context: obs == mock True; ridge / zp map / radial stars / n_trace / n_target
  (4203 = real 4203) / windows equal the real fit's: True;
  the truth-setup context the same: True.
- truth-cell KS under the truth model (CRN draw = regenerate) 0.01805; null at the truth cell
  (200 realisations, production style) 0.01616 +- 0.00533: z = +0.35, percentile
  69.5: consistent True. 20 other seeds 0.01051 +- 0.00279.
  The truth cell against the REAL data: KS 0.1949 (the mock is not the real cluster).

The driver runs this dir with `fit_dir` (grid -> KS refinement -> bootstrap -> lit_statistics.py) into `../WE_refined`, then
`posterior_lit.py ../WE_refined NGC4147_W --var /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/ngc4147_1000/var/varfeh-182.{run}` and `../../mock2_check.py ../WE_refined`
(STATS.md 4.3 criteria via mock_check.py).
The plotting scripts the driver also runs may show the REAL photometry; they are not part of the test.
