import json
out = {
 "verdict": "confirmed",
 "corrected_claim": (
  "Confirmed with corrections. (1) Our strict posteriors: weight on any (mu, E) box edge (exact edge cell) = M30 W 0.60 (0.587 at mu 14.60), "
  "M15 W Ying box 0.44 (0.261 mu 15.30, 0.327 E 0.080; plus 0.264 at the 16.0 Gyr age ceiling), M55 W 0.33 (0.255 mu 13.80, 0.107 E 0.080), "
  "NGC 4147 Ying-iso 0.51 (0.423 at mu 16.50, 0.541 within one 0.01 step), NGC 4147 W 0.29, NGC 5053 0.31, NGC 5466 0.20, 47 Tuc D17 0.115 (DSEP4) / 0.098 (W), "
  "NGC 6362 0.095, M15 DSEP4 Ying box 0.12, M15 Ying-iso 0.07. E = 0 shares: NGC 4147 0.15, 5053 0.17, 5466 0.07, 4147 Ying-iso 0.11. "
  "No fit has weight on a short-distance edge except M30/M55/M15 W (mu bottom, i.e. older). 47 Tuc whole-grid (mu to 13.55) edge weight is only 0.04/0.02; "
  "the D17 cut moves DSEP4 11.21 -> 11.72 and W 11.64 -> 11.87. "
  "(2) corr(age, mu) is NOT uniformly -0.73..-0.94: it is -0.79..-0.95 where the age is data-driven (47 Tuc, M55, NGC 4147 both, 5053, 5466, 6362, M15 Ying-iso), "
  "but -0.30 for M30 W, -0.04 for M15 W Ying box and +0.20 for M15 DSEP4 Ying box (mu pinned at the edge, so no diagonal is left). "
  "(3) Ying's numbers are not his published posteriors but a reconstruction from his own 2D-KS files with the Gaussian rule exp(-0.5((KS-KSmin)/0.003)^2), "
  "which reproduces his Table 7 2D-KS rows for M30, M55, NGC 4147, NGC 5466 (not NGC 5053). His mu and E are continuous (gp_minimize), and the quoted weights "
  "are within 0.01 mag of the mu bound / 0.002 of the E bound: mu top NGC 4147 0.57, M55 0.22, NGC 5053 0.16, M30 0.13, NGC 5466 0.08; E floor NGC 4147 0.25, "
  "NGC 5053 0.21 (verified). Exactly at the bound the weights are small (NGC 4147 mu top 0.06, E floor 0.03), but 57% of NGC 4147's weight in the top 3% of the box "
  "width is still a pile-up. No weight within 0.01 of any short-distance bound (verified). M15 published E 0.08 +- 0.01 = Table 4 floor 0.08 (main.tex l.171, Table 7 l.453/455); "
  "his M15 Voronoi file puts 0.33 of the rule weight within 0.002 of that floor. His rule corr(age, mu) is -0.38 (NGC 4147) to -0.82. "
  "(4) M55: 31% of his best-1% rows lie within 0.01 of mu 14.10 (0.03 exactly at it); best 1%: 12.58 +- 0.87, mu 14.041. The wide-box file gives best 1% 13.97 +- 1.48 at mu 13.916 "
  "(rule s=0.003: 14.12 +- 1.61, mu 13.887) with no edge weight, but it is an older, different run (outchi2_ZPCR, written 2023-10, 8537 vs 9979 MC sets, older fit stars per A8), "
  "so its worse min KS (0.0183 vs 0.0135) is not shown to be gp_minimize convergence, and it is not a clean box test: 'published M55 age set by his box top' is a strong indication, not a proof."),
 "evidence": (
  "Own recomputation: verify/F06_fact_work/edges.py -> edges.txt (posterior_<variant>/posterior_weights.csv of all fits, P_KS_normalized weights, exact edge cells from setup.json dm_grid/ebv_grid "
  "or the yingbox/D17 boxes; weighted corr(age, mu)); verify/F06_fact_work/ying_edges.py -> ying_edges.txt (Catherine/NGC4147/utile/NGC4147_chi2_vorbin.csv, NGC5053/utiles/NGC5053_chi2_2dKS.csv, "
  "NGC5466/utiles/NGC5466_chi2_2dKS.csv, M55/utile/M55_2dks_chi2.csv and M55_chi2_2dks_wide_range.csv, M30/utile/M30_chi2_2dks.csv, M15/utile/M15_vorbin_chi2.csv; chi2<1; rule s=0.003 and best-1% rows). "
  "Boxes: Ying 2025 main.tex Table 4 (l.155-200: M55 mu 13.8-14.1 E 0.08-0.15; M15 15.3-15.6 / 0.08-0.15; M30 14.6-14.9 / 0-0.10; NGC 4147 16.2-16.5 / 0-0.03; 5053 16.1-16.4; 5466 15.95-16.25). "
  "Table 7 (l.443-520): M15 2D KS 13.39 +- 0.39, mu 15.49 +- 0.03, E 0.08 +- 0.01; M55 12.22 +- 0.56, 14.03 +- 0.05; NGC 4147 12.48 +- 0.54, 16.48 +- 0.03. "
  "My numbers match tests/edge_check.txt and A3 fit_box_audit.txt section 2 (note edge_check.txt uses the setup grid 15.15 as M15 W's mu bottom, so it shows 0.000 there; "
  "the Ying-box bottom 15.30 carries 0.261). M55 wide-run provenance: A8_work/m55_dir_provenance.txt and file dates (wide file 2023-10-30, narrow 2024-05-27)."),
 "impact_on_ages": (
  "Verified: strict means/sds are truncated where >~20% of the weight sits on an edge (M30 W, M15 W, M55 W, NGC 4147 both, NGC 5053, NGC 5466). Direction follows the sign of corr(age, mu): "
  "mu-bottom pile-ups (M30, M55, M15 W) would go older still if opened; mu-top pile-ups (NGC 4147/5053/5466; Ying's NGC 4147, M55, M30) would go younger. The quoted sds of those fits "
  "understate the uncertainty. 47 Tuc: the D17 box cut itself shifts ages +0.52 (DSEP4) and +0.23 Gyr (W); the whole grid is edge-clear. For Ying's M55 the only box test available "
  "(older wide run) suggests ~+1.4-1.8 Gyr older and much broader, but confounded by different inputs. The BV21 '~1 Gyr older' statement (A3) was not re-derived here (uncertain)."),
 "explains_failing_clusters": (
  "Partly. Box edges do not create the large W-vs-Ying gaps for M30 (16.36 vs 12.57) and M55 (15.47 vs 12.22): those fits pile at the SHORT-distance edge and the age ceiling, "
  "i.e. W/our isochrones want an even older/closer solution than the box allows; opening the box would widen, not close, the gap (an isochrone offset, as the claim says). "
  "For NGC 4147/5053/5466 the mu-top and E = 0 pile-ups broaden and bias our posteriors and hold Ying's NGC 4147 (and M55/M30) ages up, so the box is a shared systematic of ~0.5-1 Gyr "
  "scale, not the cause of the multi-Gyr M30/M55/M15 discrepancies. It does not explain NGC 5053's published row (a separate issue).")
}
json.dump(out, open("F06_fact.json", "w"), indent=1)
