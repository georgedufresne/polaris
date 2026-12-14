# Mock YN (lit_fits second mock set; STATS.md sect. 4.6; report ../MOCK2.md)

Purpose: cross-model: what W reads for an NGC 4147 that looks like Ying's model at 12.4 Gyr.
Kind: cross-model; cluster NGC4147. Truth: Ying's isochrones (Zenodo, iso_ying) set 10035 at 12.4 Gyr,
mu606 = 16.35, E68 = 0.022 (implied mu0 16.291, -0.01 prior sd from the
literature-prior centre mu0 16.2918; E -0.02 sd). Truth setup /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/NGC4147_yingiso/setup.json
(iso /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/iso_ying/NGC4147/{run}/ying_cmd.{run}, format dsep).
Mock catalogue `mock_obs.csv` (v, i, vi, r): 4203 stars = the real fit-star count, drawn by the pipeline's own
generator with the TRUTH setup: `context(truth setup).model(10035, 12.4)` ->
`make(RandomState(31000015), mu, E, with_radius=True)`, every model input built from the real NGC4147 data.
Built by `../make_mocks2.py` (truth run chosen by `../select_truths.py`, `../selection.json`).

Fit: W v1.4, setup /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/NGC4147_W/setup.json with obs = mock_obs.csv and mock_obs = true (`setup.json`), its refine
override (`refine/setup_override.json`), 150 runs (`runs.txt`, one per line; truth set number included; fixed random
sample seed 20261214), the fit's age limits for them (`age_limits.json`; truth set's 17.1),
fit age grid 8.0-17.0 Gyr. `code` and `../YN_refined/code` -> /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/mock/code_mock
(frozen code + the mock_obs switch, ../../mock/code_mock.diff). Literature prior for posterior_lit: NGC4147_W,
var /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/ngc4147_1000/var/varfeh-182.{run}.

Checks before READY (`../check_mock2.py`, outputs `../tests/YN/`):
- fit-setup context: obs == mock True; ridge / zp map / radial stars / n_trace / n_target
  (4203 = real 4203) / windows equal the real fit's: True;
  the truth-setup context the same: True.
- truth-cell KS under the truth model (CRN draw = regenerate) 0.01179; null at the truth cell
  (200 realisations, production style) 0.01618 +- 0.00568: z = -0.77, percentile
  22.0: consistent True. 20 other seeds 0.01267 +- 0.00359.
  The truth cell against the REAL data: KS 0.1946 (the mock is not the real cluster).
- preview (cross-model): the FIT model's lowest KS for set 10035 (CRN draw, (mu, E) box truth +-0.08 x +-0.016,
  steps 0.02 x 0.008; coarse, truth set only): 11.6 Gyr KS 0.0393 (z +4.1); 12 Gyr KS 0.0118 (z -0.8); 12.4 Gyr KS 0.0242 (z +1.4); 12.8 Gyr KS 0.0184 (z +0.4); 13.4 Gyr KS 0.0129 (z -0.6); 14 Gyr KS 0.0296 (z +2.4).

The driver runs this dir with `fit_dir` (grid -> KS refinement -> bootstrap -> lit_statistics.py) into `../YN_refined`, then
`posterior_lit.py ../YN_refined NGC4147_W --var /dartfs-hpc/scratch/f007058/emul_W14/gc_v7/ngc4147_1000/var/varfeh-182.{run}` and `../../mock2_check.py ../YN_refined`
(model-family offset, no pass/fail).
The plotting scripts the driver also runs may show the REAL photometry; they are not part of the test.
