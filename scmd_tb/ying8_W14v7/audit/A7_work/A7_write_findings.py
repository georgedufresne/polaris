"""Writes audit/A7_observational_inputs.findings.json (the structured version of A7_observational_inputs.md)."""
import json
R = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A7_observational_inputs.md"
F = []
def f(title, clusters, category, severity, claim, evidence, impact, fix, conf):
    F.append(dict(title=title, clusters=clusters, category=category, severity=severity, claim=claim, evidence=evidence,
                  impact=impact, fix_or_test=fix, confidence=conf))
ALL = ["M15", "47Tuc", "NGC4147", "NGC5053", "NGC5466", "NGC6362", "M55", "M30"]
f("Width deficit: sCMDs ~0.003 mag (sigma) too narrow in colour in every GC fit; no PSF-mismatch term in production",
  ALL, "error-model", "medium",
  "Observed upper-MS colour widths exceed the production sCMD widths by 0.005-0.009 mag in quadrature in every cluster; all production setups have extra_sigma = 0 and extra_sigma_table = []. The excess is a floor independent of crowding and radius, and real stars fit the PSF 1.2-4.6x worse (qfit) than artificial stars, i.e. PSF mismatch as Ying 2025 sect. 4.1 and Milone et al. 2012 sect. 3.2-3.3 describe.",
  "A7_work/A7_ctx_width_<CL>.txt: obs/sCMD/excess M15 0.0148/0.0121/0.0084, 47Tuc 0.0121/0.0088/0.0084, M30 0.0089/0.0061/0.0064, NGC4147 0.0095/0.0080/0.0050, M55 0.0077/0.0050/0.0059, NGC6362 0.0086/0.0056/0.0065, NGC5466 0.0084/0.0058/0.0061, NGC5053 0.0113/0.0073/0.0087; flat with radius. A7_qfit_psf.txt: median qfitV real/AST on the MS e.g. NGC6362 0.029/0.014 (inner) to 0.060/0.013 (outer), NGC5053 0.029/0.014 to 0.044/0.014, M15 0.103/0.064 to 0.024/0.017. A7_width_quality.txt: width rises with qfit quartile (NGC5053 0.0083 -> 0.0151), not with neighbour flux in sparse clusters.",
  "See the width-valley finding: at the per-age best cells, adding the missing scatter changes the seed-averaged KS by <= 0.004-0.006 and moves the valley minimum by <= 1 Gyr only within seed noise; it cannot explain the large M55/M30/NGC4147 offsets from Ying.",
  "Add the Milone-style term per cluster (extra_sigma_table from the measured excess vs F606W, colour-only or per band), or at least run the best cells with it as a systematic; it is already supported in ast.py:523-532.",
  "high")
f("Width deficit barely moves the 2D-KS valley for the ying8 clusters and M15; it explains none of the large offsets",
  ["M15", "NGC4147", "NGC5053", "NGC5466", "NGC6362", "M55"], "error-model", "low",
  "Adding the missing colour scatter (constant sigma per band = excess/sqrt 2) at each age's production best cell changes the seed-averaged KS by -0.006..+0.004 and moves the per-age valley minimum by 0 or 1 Gyr, within the per-cell seed noise (sd 0.003-0.006 for the ying8 clusters).",
  "A7_work/A7_width_valley2_<KEY>.txt and A7_width_valley_NGC5053_W.txt: minima production -> with scatter NGC4147 12 -> 12, NGC5053 11 -> 11, NGC5466 10 -> 11, NGC6362 12 -> 13, M55 16 -> 17 (11 Gyr 0.0259 vs 17 Gyr 0.0168), M15 DSEP4 14 -> 14 (0.01436 -> 0.01552; 12-13 Gyr 0.0228).",
  "Possible small (<~0.5 Gyr) shifts of the posterior means for the sparse clusters, direction cluster-dependent; not a source of the 1-4 Gyr disagreements with Ying (M55 stays at 16-17 Gyr).",
  "Rerun the best-cell neighbourhood or the posterior cells with a measured extra_sigma_table and report the change as a systematic.",
  "medium")
f("47 Tuc: the missing PSF term changes which cells pass the strict cut; posterior would widen towards ~10 Gyr",
  ["47Tuc"], "error-model", "medium",
  "47 Tuc's KS is precise (null 0.0054 +- 0.0017) and its production valley is flat over 11-13 Gyr. With the original preset's calibrated extra_sigma_table the best-cell KS falls from 0.0098 to 0.0070 (minimum still 12 Gyr) and 10 Gyr (0.0086) and 13 Gyr (0.0093) drop below the strict cut 0.0105 that production 10 Gyr (0.0135) failed; a constant 0.0059/band scatter instead moves the minimum to 10 Gyr.",
  "A7_work/A7_width_tuc_table.txt and _b.txt (KS production -> table at 10/11/12/13/14 Gyr: 0.01349 -> 0.00862, 0.01068 -> 0.01046, 0.00975 -> 0.00704, 0.01075 -> 0.00926, 0.01253 -> 0.01187); A7_width_valley2_Tuc_D4.txt (constant scatter: 0.01245, 0.01623, 0.01355, 0.01365 at 10-13 Gyr). tuc_final_mc_refined/setup.json: extra_sigma_table = [] although PRESETS['47tuc'] (pipeline.py:174) defines it.",
  "The 47 Tuc strict posterior (DSEP4 11.72 +- 0.66, W 11.87 +- 0.61) is probably too narrow and may move younger by several tenths of a Gyr; the size depends on how the PSF term is modelled.",
  "Refit (or re-score the posterior cells of) 47 Tuc with the calibrated extra_sigma_table and with a colour-only variant; regenerate the bootstrap null with the same model; do the same check for M15.",
  "medium")
f("M15 fits read a truncated copy of the ACS catalogue (14.3% of rows, 8.2% of fit stars, all at r > 800 px)",
  ["M15"], "data-integrity", "medium",
  "Files_from_Martin/M15_data/M15.dat (obs_raw of all three M15 fits) is the first 231,846 of 270,678 rows of NGC7078R.RDVIQ.cal.adj.zpt, cut mid-row at 41,500,672 bytes = 10,132 x 4096 (interrupted copy). The missing rows are the top of the field (y 3988-5602). Ying's own M15 fit stars (M15_fitstars_2dKS.dat, max y 4987) come from the same truncated file.",
  "cmp of the 231,847-line prefixes identical; A7_work/A7_m15_trunc.txt: fit stars 32,085 vs 34,938 (2,853 missing), missing share 0 inside 800 px, 5.6-43% beyond; median radius of missing 1675 vs 778 px; ridge colour truncated - full +0.0017 (MS), +0.0013 (RGB); zp map mean over missing region -0.0106.",
  "Internally consistent (radial distribution taken from the same file); loses 8% of the stars and shifts colours by ~0.0015 (absorbed by E). The full-catalogue KS valley has the same minimum (14.0-14.5 Gyr) as the production one (F1b). Not a cause of the M15 disagreements with Ying, who used the same stars.",
  "Use the full catalogue (inputs/acs/NGC7078.M15/final/REAL/NGC7078R.RDVIQ.cal.adj.zpt) as obs_raw in any M15 refit.",
  "high")
f("M15 truncation does not move the DSEP4 2D-KS age valley",
  ["M15"], "data-integrity", "info",
  "At the per-age best cells of the M15 DSEP4 fit, KS against the full-catalogue fit stars (context rebuilt) has the same age profile and minimum (14.0-14.5 Gyr) as against the truncated set.",
  "A7_work/A7_m15_full_valley_M15_D4.txt: truncated / full(best E) KS at 11, 12, 12.5, 13, 13.5, 14, 14.5, 15 Gyr = 0.0277/0.0276, 0.0196/0.0196, 0.0202/0.0203, 0.0205/0.0222, 0.0217/0.0218, 0.0146/0.0163, 0.0153/0.0162, 0.0201/0.0227.",
  "Estimated < 0.2 Gyr change of the M15 age; needs a refit on the full file to quantify exactly (E edge at 0.08 limits the full-set E optimisation).",
  "Refit M15 with the full catalogue when it is next rerun.",
  "medium")
f("47 Tuc and all ying8 photometry files are complete, byte-identical ACS catalogues",
  ["47Tuc", "NGC4147", "NGC5053", "NGC5466", "NGC6362", "M55", "M30"], "data-integrity", "info",
  "No truncation or modification outside M15.",
  "cmp identical: 47Tuc.dat vs NGC0104R.RDVIQ.cal.adj.zpt (158,157 lines); inputs/<CL>/<CL>.dat vs the ACS files (M30 73,713; M55 47,164; NGC4147 21,882; NGC5053 26,881; NGC5466 33,248; NGC6362 34,794 lines).",
  "None.", "None needed.", "high")
f("Artificial-star tables: row matching and provenance verified",
  ALL, "artificial-stars", "info",
  "Row k of <NGC>A.XYVIQ is input k of ARTSTAR.LIST in every cluster (column 19 = 1..n); every setup AST table equals ARTSTAR.LIST cols 1-4 next to A.XYVIQ cols 1-4; non-detections have output 0.0 and are correctly counted as lost.",
  "A7_work/A7_ast_rows.txt: recovery 0.834 (M15), 0.753 (47 Tuc), 0.913 (M30), 0.943 (M55), 0.936 (NGC4147), 0.969 (NGC5053), 0.964 (NGC5466), 0.941 (NGC6362); median position residual 0.005-0.013 px.",
  "None.", "None needed.", "high")
f("NGC 6362 truncated AST run (71,000 of 99,999) is an unbiased subsample",
  ["NGC6362"], "artificial-stars", "info",
  "Inputs are randomly ordered; the used 71% match the dropped 29% in radius and magnitude; prep_cluster.py drops never-inserted stars rather than counting them as lost.",
  "A7_work/A7_ast_rows.txt: radius percentiles 594/1390/2135 vs 598/1400/2143 px; KS p = 0.30 (radius), 0.44 (F606W); ~2,900 recovered ASTs per 0.5 mag in the window.",
  "None beyond ~30% fewer error samples (slightly more AST-resampling noise).", "Optionally rerun the remaining ASTs; not needed.", "high")
f("M15 and 47 Tuc AST zero points are 0.012 / 0.004 mag below the documented real-star rule",
  ["M15", "47Tuc"], "zero-points", "low",
  "Setups use M15 31.6176/30.8912 and 47 Tuc 30.5911/29.7079 (origin not recorded); the rule in prep_cluster.py gives 31.630/30.902 and 30.595/29.711 (the ying8 setups use the rule).",
  "prep_cluster.py:9-15, 66-71; setup.json of m15_final_mc_refined, tuc_final_mc_refined; README.md:65.",
  "zp only selects which artificial stars (0.1-mag neighbourhoods) give a synthetic star its errors (ast.py:514); a 0.012 mag offset is negligible (< 0.01 Gyr).",
  "Use the rule's values when the M15 inputs are rebuilt.", "high")
f("AST input-output offsets are ~0.001 mag; no short/long scale offset enters the sCMDs",
  ALL, "artificial-stars", "info",
  "Median (input - output) of recovered ASTs per 0.5 mag is <= 0.0019 in each band and <= 0.0011 in colour for every cluster.",
  "A7_work/A7_ast_offsets_a.txt, _b.txt.", "None.", "None needed.", "high")
f("Short/long exposure boundaries: no colour step at the boundary, and the ASTs reproduce the regime mix",
  ALL, "artificial-stars", "info",
  "Short- minus long-exposure colour of zp-corrected fit stars within +-0.4 mag of the boundary is consistent with zero (M15 +0.0025 +- 0.0013, others |d| <= 0.0026 within 1-1.3 sigma); the long-exposure share vs magnitude in the ASTs tracks the real stars; with ast_split=False the drawn AST's own regime sets the error.",
  "A7_work/A7_shortlong.txt.", "None expected.", "None needed.", "high")
f("Fit-star selection: ridge cut contains 99.8-100% of Ying's fit stars plus 1-3% more, applied symmetrically to sCMDs",
  ["M15", "47Tuc", "NGC4147", "NGC5053", "NGC5466", "M55", "M30"], "selection", "info",
  "Our ridge-cut sets contain Ying's 0.08-mag-fiducial fit stars almost exactly; the extras are spread over RGB/SGB/MS in proportion; our zp-corrected colours equal Ying's ZPCR colours to rms 0.002-0.003.",
  "A7_work/A7_fitstar_compare.txt: e.g. M15 32,085 vs 31,444 (his in ours 0.998), 47 Tuc 47,418 vs 46,538 (1.000), NGC 5053 2,014 vs 1,979 (1.000), M55 6,206 vs 6,130 (0.999), M30 8,441 vs 8,328 (1.000).",
  "None from the cut definition.", "None needed.", "high")
f("SGB point, window and blue-straggler box are harmless",
  ALL, "selection", "info",
  "The exclusion box lies 0.03-0.05 mag blueward of the ridge, removes 0-0.35% of ridge-band stars and is applied to observed and synthetic stars alike; the ying8 windows are centred on Ying's SGB values, up to 0.11 mag off our ridge's SGB point, which only moves the common window.",
  "A7_work/A7_bss_box.txt; ridge.py:258-276; make_setups.py:35, 88.", "None.", "None needed.", "high")
f("zp_mag_frac 0.57 copied from M15 to the ying8 clusters is unmeasured but harmless because the zp map has mean ~0",
  ["NGC4147", "NGC5053", "NGC5466", "NGC6362", "M55", "M30", "M15"], "zero-points", "low",
  "The colour zero-point map averages |mean| <= 0.0010 on the fit stars, so the F606W shift zp_mag_frac applies averages <= 0.0006 mag; per-cluster k measured with generic windows is poorly constrained (M15 0.82 vs 0.57 with diag3.py's windows; 47 Tuc 0.48 vs 0.08; ying8 -0.25..2.17 with +-0.5-1.0 errors).",
  "A7_work/A7_zpmap.txt; pipeline.py:318-325; m15_errchain/diag/diag3.py; tuc_errchain/diag/diag_10788536.out.",
  "Negligible bias (~0.005 Gyr); only redistributes F606W locally by k x 0.005 mag rms.",
  "Set zp_mag_frac = 0 or measure per cluster with fixed windows; KS check at the best cells with k = 0 vs 0.57.", "medium")
f("Radial distribution and completeness correction reproduce the observed radial mix",
  ALL, "artificial-stars", "info",
  "radial='corrected' with radial_source='raw' gives synthetic fit-star radius percentiles within ~2% of the observed ones in every cluster; the completeness floor is never reached.",
  "A7_work/A7_ctx_width_<CL>.txt, e.g. M15 sCMD 240/783/1831 vs obs 236/778/1825 px; completeness median 0.96 (M15, 0.66 inside 200 px), >= 0.97 elsewhere; share c < 0.1 = 0. Centre offsets AST vs fit stars 9-28 px (centres of sparse clusters from only 20-79 stars).",
  "None measurable.", "None needed.", "high")
f("NGC 6791: real Gaia file is clean; all NGC 6791 sCMD fits so far used the 8.3 Gyr DSEP mock (confirmed earlier)",
  ["NGC6791"], "data-integrity", "info",
  "The pipeline copies are byte-identical to the home files; the real catalogue has 2,073 stars, 1,182 in the KS window, no duplicates or NaN; mock and real differ by a 2D KS of 0.020-0.024, below the null mean 0.0268, so the mock is statistically close to the data.",
  "cmp results; A7_work/A7_ngc6791_obs.txt.",
  "Existing NGC 6791 numbers are mock-recovery results (8.3 Gyr input), not the cluster age.",
  "Use the real-data rerun in scmd_ngc6791_real.", "high")
F.sort(key=lambda d: ["critical", "high", "medium", "low", "info"].index(d["severity"]))
summary = ("Observational inputs are sound except two items: (1) all three M15 fits (and Ying's own M15 fit) read a truncated copy of the ACS catalogue "
           "missing 14% of rows / 8% of fit stars at r > 800 px; a KS test with the full catalogue leaves the DSEP4 age valley minimum at 14.0-14.5 Gyr, so it is a "
           "data-integrity fix, not the cause of the M15 disagreement. (2) No production fit includes PSF-mismatch scatter: observed main sequences are "
           "0.005-0.009 mag (quadrature) wider in colour than the sCMDs in every cluster, independent of crowding; real stars fit the PSF 1.2-4.6x worse than "
           "artificial stars, supporting Ying's PSF explanation. Adding the scatter moves the per-age KS valley by 0-1 Gyr within seed noise for the ying8 clusters and M15 "
           "and cannot explain the 1-4 Gyr offsets (M55 stays at 16-17 Gyr), but for 47 Tuc (precise KS, flat 11-13 Gyr valley) the calibrated PSF term lets 10-13 Gyr all pass "
           "the strict cut, so its posterior is probably too narrow and may move younger by several tenths of a Gyr. AST tables, row matching, NGC 6362's partial AST run, zero points (M15/47 Tuc off by <=0.012, harmless), "
           "short/long boundaries, ridge cut vs Ying's fit stars, BSS box, zp map (zp_mag_frac copied but mean-zero map), radial/completeness model all verified. "
           "NGC 6791 real Gaia file is clean; existing fits used the mock (confirmed earlier).")
json.dump(dict(summary=summary, report_path=R, findings=F), open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A7_observational_inputs.findings.json", "w"), indent=1)
print(len(F), "findings written")
