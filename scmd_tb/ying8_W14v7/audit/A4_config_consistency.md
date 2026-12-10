# A4 audit: configuration consistency of every fit (2026-12-10)

Auditor A4_config_consistency. Read-only on everything outside `audit/`. Scripts and raw outputs in `audit/A4_work/`.
Partial work of the cut-off first run (2026-12-09, `A4_work/`: tab_setups.py, zpk.py, zpk_*.txt, bc_check.*, check_outputs.py,
out_NGC4147.txt, age_block.py) is reused after re-running/re-checking it here.

Severity scale: critical / high / medium / low / info (info = verified OK).

## 1. Setup tabulation (23 setup.json files)

Script `A4_work/tab_setups.py` -> `A4_work/tab_setups.txt` (re-run 2026-12-10). Fits: M15 DSEP4 (`m15_final_mc`, `_refined`),
M15 W (`m15_final_W14v7_1000`, `_refined`), M15 Ying-iso (`m15_final_yingiso`, `_refined`), 47 Tuc DSEP4/W (`tuc_final_mc`,
`tuc_final_W14v7`, both `_refined`), ying8 `fits/<CL>` and `fits/<CL>_refined` for M55, NGC4147, NGC4147_yingiso, NGC5053,
NGC5466, NGC6362, plus `fits/M30` (M30_refined added in section 3).

### F1 [info] Keys identical in all 23 setups
model "ast", obs_color/mag vi/v, exact_age true, keep 12, ks_percentile 95, window_dmag 2.0, pad 1.0, fid_width 0.08,
martin_sign false, ast_errors "nearest", ast_k 30, ast_metric "crowding", ast_split false, radial "corrected",
radial_source "raw", crn true, crn_seed 20261025, extra_sigma_v/i 0, extra_sigma_table [], zp_correct true, zp_k 50,
cut "ridge", ridge_width 0.15, ridge_margin 0.3, ridge_scales null, ridge_warp [0.04, [[0.055,-0.05],[0.095,-0.15],
[0.135,-0.3],[0.19,-0.45]], -0.5] with ridge_warp_from_turnoff true, ridge_smoothing 5e-5, reddening "evi",
ks_3sigma 0.0105, completeness/scatter_red/scatter_blue = NGC 6791 files. So the statistic (95th-percentile KS, CRN with one
seed, keep 12), AST error model and ridge cut are the same everywhere: no hidden per-cluster statistical difference.
The only differences between a base and its `_refined` setup are `ebv_grid` (0.001 step) - as intended.

### F2 [info] NGC 6791 completeness/scatter files and `ks_3sigma` 0.0105 in every HST setup are inert
`completeness`, `scatter_red/blue` are read only by the Gaia `Context._model_inputs` (`code/isochronetoolbox/scmd/pipeline.py:223-226`);
`ASTContext._model_inputs` (pipeline.py:302-359) overrides it. `ks_3sigma` (47 Tuc's 0.0105) is used only to write
`filtered_ks_scmd.csv` (pipeline.py:603) and a print in `collect` (`__main__.py:156`); every posterior uses the fit's own
bootstrap mean + 3 sigma (`ying8_statistics.py:57`, `__main__.py:185`). Effect on ages: none. Caveat: any
`filtered_ks_scmd.csv` in the ying8/M15 fit dirs is cut at 47 Tuc's 0.0105, not at the cluster's null - do not use them.

### F3 [info] NGC 6362 `obs` = `fit_stars` = `fiducial_lines.csv` is harmless
NGC 6362 has no Ying fit-star file in `Catherine/NGC6362/simulateCMD/`, so `make_setups.py:63-64` points `obs`/`fit_stars`
at the fiducial. With `cut = "ridge"` the obs file is only opened (`pipeline.py:209`) and then replaced by the ridge-cut
raw stars (`pipeline.py:305-327`, `obs = raw[keep]`); `fit_stars` is read only when cut != ridge (pipeline.py:329).
All other ying8 fits point at Ying's ZPCR fit stars, equally unused. Effect: none.

### F4 [info] zp_v, zp_i, short_long_v/i match prep.json for all six ying8 clusters
`fits/<CL>/setup.json` values = `inputs/<CL>/prep.json` (M30 31.7105/30.8259/17.60/16.66; M55 30.9626/30.2245/16.86/16.08;
NGC4147 32.6706/31.7851/18.49/17.61; NGC5053 32.6734/31.8202/18.53/17.61; NGC5466 32.6730/31.8198/18.44/17.63;
NGC6362 31.6287/30.9003/17.33/16.70), copied by `make_setups.py:85`.

