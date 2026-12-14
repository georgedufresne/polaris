# Mock WM (lit_fits second mock set; STATS.md sect. 4.6; report ../MOCK2.md)

Purpose: reverse cross-model: what Ying's isochrones read for an M30 that looks like W at 16.4 Gyr (above his grid top 16.0).
Kind: cross-model; cluster M30. Truth: W v1.4 set 20649 at 16.4 Gyr,
mu606 = 14.73, E68 = 0.048 (implied mu0 14.6014, +0.01 prior sd from the
literature-prior centre mu0 14.6006; E +0.03 sd). Truth setup /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/mock2/M30_W_setup/setup.json
(iso /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{run}/isos/isochrones_example.txt, format mist).
Mock catalogue `mock_obs.csv` (v, i, vi, r): 8441 stars = the real fit-star count, drawn by the pipeline's own
generator with the TRUTH setup: `context(truth setup).model(20649, 16.4)` ->
`make(RandomState(31000017), mu, E, with_radius=True)`, every model input built from the real M30 data.
Built by `../make_mocks2.py` (truth run chosen by `../select_truths.py`, `../selection.json`).

Fit: Ying's isochrones (Zenodo, iso_ying), setup /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/M30_yingiso/setup.json with obs = mock_obs.csv and mock_obs = true (`setup.json`), its refine
override (`refine/setup_override.json`), 150 runs (`runs.txt`, one per line; truth set number included; fixed random
sample seed 20261214), the fit's age limits for them (`age_limits.json`; truth set's 16.2),
fit age grid 8.0-16.0 Gyr. `code` and `../WM_refined/code` -> /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/mock/code_mock
(frozen code + the mock_obs switch, ../../mock/code_mock.diff). Literature prior for posterior_lit: M30_yingiso,
var /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{run}.

Checks before READY (`../check_mock2.py`, outputs `../tests/WM/`):
- fit-setup context: obs == mock True; ridge / zp map / radial stars / n_trace / n_target
  (8441 = real 8441) / windows equal the real fit's: True;
  the truth-setup context the same: True.
- truth-cell KS under the truth model (CRN draw = regenerate) 0.00591; null at the truth cell
  (200 realisations, production style) 0.01113 +- 0.00380: z = -1.38, percentile
  3.0: consistent True. 20 other seeds 0.00948 +- 0.00202.
  The truth cell against the REAL data: KS 0.3802 (the mock is not the real cluster).
- preview (cross-model): the FIT model's lowest KS for set 20649 (CRN draw, (mu, E) box truth +-0.08 x +-0.016,
  steps 0.02 x 0.008; coarse, truth set only): 14.4 Gyr KS 0.0255 (z +3.8); 14.8 Gyr KS 0.0425 (z +8.3); 15.2 Gyr KS 0.0243 (z +3.5); 15.6 Gyr KS 0.0433 (z +8.5); 16 Gyr KS 0.0196 (z +2.2).
- reduced worker unit (set 20649, ages 15.6-16.0, dm 14.70-14.76; ../tests/WM/unit_check.json): worker / refine /
  collect / merge exit 0; 67 merged rows; 4 rows re-scored directly agree to 1e-15; best KS 0.01939 at 16.0 Gyr (14.70, 0.048).

The driver runs this dir with `fit_dir` (grid -> KS refinement -> bootstrap -> lit_statistics.py) into `../WM_refined`, then
`posterior_lit.py ../WM_refined M30_yingiso --var /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{run}` and `../../mock2_check.py ../WM_refined`
(model-family offset, no pass/fail).
The plotting scripts the driver also runs may show the REAL photometry; they are not part of the test.
