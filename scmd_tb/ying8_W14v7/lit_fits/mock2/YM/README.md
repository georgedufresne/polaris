# Mock YM (lit_fits second mock set; STATS.md sect. 4.6; report ../MOCK2.md)

Purpose: cross-model: what W reads for an M30 that looks like Ying's model at 12.4 Gyr.
Kind: cross-model; cluster M30. Truth: Ying's isochrones (Zenodo, iso_ying) set 21315 at 12.4 Gyr,
mu606 = 14.73, E68 = 0.048 (implied mu0 14.6014, +0.01 prior sd from the
literature-prior centre mu0 14.6006; E +0.03 sd). Truth setup /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/M30_yingiso/setup.json
(iso /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/iso_ying/M30/{run}/ying_cmd.{run}, format dsep).
Mock catalogue `mock_obs.csv` (v, i, vi, r): 8441 stars = the real fit-star count, drawn by the pipeline's own
generator with the TRUTH setup: `context(truth setup).model(21315, 12.4)` ->
`make(RandomState(31000016), mu, E, with_radius=True)`, every model input built from the real M30 data.
Built by `../make_mocks2.py` (truth run chosen by `../select_truths.py`, `../selection.json`).

Fit: W v1.4, setup /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/mock2/M30_W_setup/setup.json with obs = mock_obs.csv and mock_obs = true (`setup.json`), its refine
override (`refine/setup_override.json`), 150 runs (`runs.txt`, one per line; truth set number included; fixed random
sample seed 20261214), the fit's age limits for them (`age_limits.json`; truth set's 17.1),
fit age grid 8.0-17.0 Gyr. `code` and `../YM_refined/code` -> /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/mock/code_mock
(frozen code + the mock_obs switch, ../../mock/code_mock.diff). Literature prior for posterior_lit: M30_W,
var /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{run}.

Checks before READY (`../check_mock2.py`, outputs `../tests/YM/`):
- fit-setup context: obs == mock True; ridge / zp map / radial stars / n_trace / n_target
  (8441 = real 8441) / windows equal the real fit's: True;
  the truth-setup context the same: True.
- truth-cell KS under the truth model (CRN draw = regenerate) 0.01252; null at the truth cell
  (200 realisations, production style) 0.01151 +- 0.00399: z = +0.25, percentile
  66.0: consistent True. 20 other seeds 0.00979 +- 0.00267.
  The truth cell against the REAL data: KS 0.1631 (the mock is not the real cluster).
- preview (cross-model): the FIT model's lowest KS for set 21315 (CRN draw, (mu, E) box truth +-0.08 x +-0.016,
  steps 0.02 x 0.008; coarse, truth set only): 12 Gyr KS 0.0284 (z +4.2); 12.4 Gyr KS 0.0321 (z +5.2); 12.8 Gyr KS 0.0275 (z +4.0); 13.4 Gyr KS 0.0262 (z +3.7); 14 Gyr KS 0.0243 (z +3.2); 14.6 Gyr KS 0.0801 (z +17.2).

The driver runs this dir with `fit_dir` (grid -> KS refinement -> bootstrap -> lit_statistics.py) into `../YM_refined`, then
`posterior_lit.py ../YM_refined M30_W --var /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{run}` and `../../mock2_check.py ../YM_refined`
(model-family offset, no pass/fail).
The plotting scripts the driver also runs may show the REAL photometry; they are not part of the test.
