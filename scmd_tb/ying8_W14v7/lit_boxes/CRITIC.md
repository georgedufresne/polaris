# CRITIC: skeptical referee report on the literature-box research (lit_boxes/)

Started 2026-12-11. Scope: BOXES.md/.json, boxes.csv, boxes_table.png, lit_ages.csv/.md/.json, lit_ages_table*.png, L0-L9.
Work files: `lit_boxes/CRITIC_scripts/`, downloads in `lit_boxes/dl/critic/`.
Findings are appended as they are made (working log first, then the final numbered REQUIRED-fixes list at the end).

## Working log

### W1. Lengen et al. 2026 (A&A 706, A87; arXiv:2509.16331) re-read in the original
Fetched myself: arXiv abstract + LaTeX source (`dl/critic/lengen2026/x/main.tex`) and the VizieR tables
J/A+A/706/A87/tablee2 (anchors) and tablee3 (hosts) from the CfA VizieR mirror (CDS refused automated requests):
`dl/critic/lengen2026/cfa_tablee2.tsv`, `cfa_tablee3.tsv`. Columns mufit, e_mufit, muBV21.

| cluster | table, recno | mufit +- e (VizieR, read in original) | used in make_boxes.py (L=(mu, stat)) | verdict |
|---|---|---|---|---|
| 47 Tuc | E2 (anchor) recno 1 | 13.1916 +- 0.0647 (1 RRab) | 13.1916, 0.0647 | OK |
| NGC 6362 | E2 recno 26 | 14.3166 +- 0.0227 | 14.3166, 0.0227 | OK |
| M55 | E2 recno 36 | 13.4272 +- 0.0328 | 13.4272, 0.0328 | OK |
| M30 | E2 recno 37 | 14.3722 +- 0.0326 | 14.3722, 0.0326 | OK |
| NGC 4147 | E3 (host) recno 6 | 16.1847 +- 0.0328 | 16.185, 0.033 | OK (rounded) |
| NGC 5053 | E3 recno 9 | 15.9405 +- 0.0285 | 15.94, 0.03 | OK (rounded) |
| NGC 5466 | E3 recno 11 | **15.7655 +- 0.0265** | 15.77, 0.03 | rounded by +0.0045 (minor) |
| M15 | E3 recno 53 | **14.8746 +- 0.0226** | 14.875, 0.025 (L7: "stat 0.025 = sqrt(0.103^2-0.10^2)") | stat should be 0.0226 (minor; L7's derivation of 0.025 is not the tabulated e_mufit) |

Text checks (main.tex): l.552 "mean difference of Delta mu = 0.15 mag among anchors and 0.17 mag among hosts [vs BV21],
with dispersions of 0.08 and 0.15 mag" -> BOXES.md's "0.15-0.19 mag shorter than BV21 globally" is roughly right (0.15/0.17).
For our clusters mufit - muBV21 = -0.084 (47 Tuc), -0.102 (6362), -0.215 (M55), -0.265 (M30), -0.156 (4147), -0.280 (5053),
-0.271 (5466), -0.274 (M15): our 8 clusters sit at or beyond the mean offset. l.558: Lengen themselves attribute the
disagreement with Bhardwaj 2023 to residual Gaia parallax bias at G < 13; l.487-489: a 2 muas parallax change = 0.020 mag.

### W2. SF11 E(B-V) at the cluster centres, re-queried myself (IRSA DUST service, refPixelValueSandF = 0.86 x SFD; files `dl/critic/irsa/*.xml`)
| cluster | IRSA SandF ref pixel (SFD raw) | value quoted in BOXES/L report | adopted E(B-V) | verdict |
|---|---|---|---|---|
| 47 Tuc | 0.0279 (0.0325) | SF11 0.028 | 0.028 | OK |
| NGC 6362 | 0.0646 (0.0751) | SF11 0.064 | 0.068 | OK (quote); adopted is +0.004 above SF11, inside its sd 0.010 |
| M55 | 0.1168 (0.1358) | SF11 0.117 | 0.113 | OK |
| M30 | 0.0442 (0.0514) | SF11 0.044 | 0.045 | OK |
| NGC 4147 | 0.0221 (0.0257) | SF11 0.022 | 0.021 | OK |
| NGC 5053 | 0.0149 (0.0174) | SF11 0.0149 | 0.015 | OK |
| NGC 5466 | 0.0147 (0.0171) | SF11 0.0149 | 0.015 | quote off by 0.0002 (negligible) |
| M15 | 0.0940 (0.1093) | SF11 0.094 | 0.095 | OK |
(Coordinates: Lengen VizieR _RA/_DE for 47 Tuc, 4147, 5053, 5466; Harris 2010 centres for the others. Note: curl to IRSA
fails SSL verification on this host unless `--cacert <certifi bundle>` is given.)

### W3. BV21 (Baumgardt & Vasiliev 2021, MNRAS 505, 5957, arXiv:2105.09526) re-read in the original (`dl/critic/bv21/x/findis_tab.tex`, `paper.tex`)
findis_tab.tex distances (kpc) -> mu0 = 5 log10(100 d) (my arithmetic) vs the family values used in make_boxes.py:
| cluster | BV21 column | d (kpc) | mu0 | used | verdict |
|---|---|---|---|---|---|
| 47 Tuc | subdwarf | 4.406 | 13.220 | 13.22 | OK |
| 47 Tuc | GEDR3 kin / HST kin | 4.533 / 4.522 | 13.282 / 13.277 | part of 13.26 composite | OK |
| NGC 4147 | subdwarf | 17.947 | 16.270 | 16.270 | OK |
| NGC 5053 | subdwarf | 18.030 | 16.280 | in 16.31 composite | OK |
| NGC 5466 | subdwarf | 15.776 | 15.990 | in 16.07 composite | OK |
| NGC 6362 | GEDR3 kin / HST kin / subdwarf | 7.717 / 7.720 / 7.656 | 14.437 / 14.438 / 14.420 | 14.44 / 14.44 | OK |
| M55 | GEDR3 kin / subdwarf / parallax | 5.201 / 5.200 / 5.020 | 13.580 / 13.580 / 13.504 | 13.58 / 13.58 / (13.45 composite) | OK |
| M30 | GEDR3 kin / subdwarf / parallax | 8.682 / 8.630 / 7.981 | 14.693 / 14.680 / 14.510 | 14.69 / 14.68 / (14.45 composite) | OK |
| M15 | HST kin | 10.375 | 15.080 | 15.080 | OK |

**Isochrone dependence of the BV21 subdwarf distances (paper.tex l.299-308, read in the original):** "We dereddened the
photometry of each globular cluster using the reddening values given by Dotter et al. 2010 ... We then fitted PARSEC
isochrones ... to select the cluster members"; metallicity colour corrections from PARSEC isochrones (< 0.02 mag).
Dotter et al. 2010 (ApJ 708, 698, arXiv:0911.2469; `dl/critic/dotter2010/x/PaperIX_ph.tex` Table l.1193-1242, read in
the original) E(6-8) are **DSEP isochrone-fit values**: 47 Tuc 0.023, NGC 4147 0.018, NGC 5053 0.021, NGC 5466 0.023,
NGC 6362 0.070, M55 0.113, M15 0.083, M30 0.053. The adopted E68 differ by +0.007, +0.004, -0.005, -0.007, +0.002,
+0.007, +0.018, -0.005. An MS-fitting distance moves by roughly (MS slope dM814/dcolour ~6-7 minus A814/E68 ~1.7) ~ +5
mag per mag of E68, i.e. by -0.035 to +0.035 mag here (M15 +0.09, but M15 uses no subdwarf family). So the BV21 subdwarf
family is (a) not strictly isochrone-independent (its reddening is an isochrone fit) and (b) inconsistent with the adopted
E(B-V); its mu0 error is positively correlated with E68, while the box treats mu0 and E68 as independent. Same applies to
the O'Malley 2017 / Chaboyer 2017 subdwarf fits only if they adopted isochrone-fitted reddenings (not checked).

### W4. Ying et al. 2025 (ApJ 987, 52; arXiv:2505.02969) Table 4 boxes and Table 7 ages, re-read in the original (`dl/critic/ying2025/x/main.tex`)
- Table 4 (l.150-212): M55 mu 13.8-14.1, E 0.08-0.15; M15 15.3-15.6, 0.08-0.15; M30 14.6-14.9, 0.0-0.10; NGC 4147 16.2-16.5,
  0.0-0.03; NGC 5053 16.1-16.4, 0.0-0.03; NGC 5466 15.95-16.25, 0.0-0.03; 47 Tuc 13.15-13.45, 0.0-0.05; NGC 6362 14.40-14.80,
  0.05-0.10. **All 8 match** boxes.csv `ying_t4_mu/ying_t4_E` and BOXES.md.
- Table 7 (l.453-512): M15 13.23 +- 0.51 (Voronoi; 15.45, 0.08) / 13.39 +- 0.39 (2D KS; 15.49, 0.08); M30 12.62 +- 0.59 /
  12.57 +- 0.54 (14.81, 0.03); M55 12.22 +- 0.56 (14.03, 0.10); NGC 4147 12.48 +- 0.54 (16.48, 0.01); NGC 5053 13.14 +- 0.54
  (16.25, 0.01); NGC 5466 11.82 +- 0.73 (16.14, 0.02); 47 Tuc 11.89 +- 0.84 / 11.76 +- 0.76 (13.40, 0.02) / DEB 11.36 +- 0.81;
  NGC 6362 11.61 +- 0.98 (14.69, 0.06) / DEB 11.83 +- 0.52. **All match** lit_ages.csv rows 0,1,22,23,46,65,81,99,118-120,147,148.

### W5. Dotter et al. 2010 ages (Table l.1193-1242, read in the original): 47 Tuc 12.75 +- 0.50, NGC 4147 12.75 +- 0.75,
NGC 5053 13.50 +- 0.75, NGC 5466 13.00 +- 0.75, NGC 6362 12.50 +- 0.50, M55 13.50 +- 1.00, M15 13.25 +- 1.00, M30 13.25 +- 1.00.
**All 8 match** lit_ages.csv rows 8, 30, 50, 71, 87, 106, 126, 153.
- Marin-Franch 2009 scaled ages: arithmetic checked (normalised x 12.8): M15 1.00 -> 12.80, NGC 4147 0.93 -> 11.90 / 0.89 -> 11.39,
  NGC 5053 0.95 -> 12.16, NGC 5466 1.03 (ZW) -> 13.18, NGC 6362 1.06 -> 13.57, M55/M30 1.01 -> 12.93, 47 Tuc 0.96 -> 12.29: OK.
  But note the scale is mixed: NGC 5466 row uses the ZW value (13.18) while NGC 6362 and 47 Tuc rows use CG (see lit_ages.csv
  `errors_as_published`); state the scale per row consistently (optional).
- Gaia open-cluster catalogue ages: log t 9.80 -> 6.31, 9.859 -> 7.23, 9.580 -> 3.80, 9.645 -> 4.42 Gyr: arithmetic OK.

### W6. EB and HB-alignment family values, re-read in the original
- Kaluzny et al. 2014 (AcA 64, 11; arXiv:1403.6325; `dl/critic/kaluzny2014/x/*.tex` l.577-580): M55 V54 mean (m-M)_V =
  13.94 +- 0.05, "Assuming A_V = 3.1 x E(B-V), the dereddened modulus is 13.58 mag" (their E(B-V) 0.115). Used 13.58: OK
  as published; at the adopted E(B-V) 0.113 it is 13.59.
- Kaluzny et al. 2015 (AJ 150, 155; arXiv:1508.04894; `dl/critic/kaluzny2015/x/ads.tex` l.249-258, 427-428, 449-450):
  NGC 6362 V40/V41 weighted mean (m-M)_V = 14.74 +- 0.04, with adopted E(B-V) = 0.075. Used mu0 14.511 (= 14.74 - 3.1 x 0.075
  = 14.508): OK as published, but at the adopted E(B-V) 0.068 it is 14.529 (+0.021; partly offset because the EB Teffs come
  from dereddened B-V).
- Cerny et al. 2020 (arXiv:2012.09701; `dl/critic/cerny2020/x/Table1_v3.tex`, main.tex l.154-159, 197-202): ZAHB alignment
  within metallicity bins, zero point = omega Cen DEB (Thompson 2001, (m-M)_V 14.05 +- 0.11, E(B-V) 0.12 -> 13.678; 0.10 sys).
  Empirical (no isochrones): OK as an isochrone-independent family. Table 1 (m-M)_0 / E(B-V): NGC 6362 14.47 / 0.08,
  NGC 4147 16.37 / 0.02, M55 13.53 / 0.12, NGC 5466 15.98 / 0.01, M30 14.52 / 0.04, NGC 5053 16.19 / 0.01, M15 15.11 / 0.08.
  Used: 14.486, 16.37, 13.53, 15.98, 14.51, 16.19, 15.11. M30 was moved to the adopted E(B-V) (L4: 0.04 -> 0.045, -0.01);
  NGC 6362 moved (+0.016); **M15 (0.08 -> adopted 0.095: should be ~15.08, A_I ~1.9 E) and M55 (0.12 -> 0.113: ~13.54)
  were not**. The rule "move reddening-dependent distances to the adopted E(B-V)" is applied to some clusters and not others.
- All seven Cerny entries share one zero point (omega Cen DEB, 0.10 sys): they are correctly carried with 0.10-0.11 sigma.

### W7. Arithmetic: independent recomputation of every centre, sigma and box (`CRITIC_scripts/recompute_boxes.py`, own code, family values retyped from BOXES.md sect. 1a, Lengen values from VizieR)
| cluster | my mu0 +- sd | csv mu0 +- sd | my E68 +- sd | my mu606 centre (csv) | my box implied mu0 (csv) | my 3-sigma mu606 rectangle, unrounded (csv rounded) |
|---|---|---|---|---|---|---|
| M15 | 15.121 +- 0.072 | 15.122 +- 0.071 | 0.1007 +- 0.0123 | 15.391 (15.392) | 14.905-15.337 (14.909-15.336) | 15.076-15.706 (15.07-15.71) |
| 47 Tuc | 13.263 +- 0.051 | same | 0.0297 +- 0.0118 | 13.342 (13.342) | 13.111-13.415 (same) | 13.111-13.589 (13.11-13.59) |
| M30 | 14.602 +- 0.084 | same | 0.0477 +- 0.0112 | 14.730 (14.730) | 14.348-14.855 (same) | 14.387-15.073 (14.38-15.08) |
| M55 | 13.529 +- 0.070 | same | 0.1198 +- 0.0136 | 13.850 (13.850) | 13.319-13.739 (same) | 13.531-14.170 (13.53-14.17) |
| NGC 4147 | 16.292 +- 0.075 | same | 0.0223 +- 0.0118 | 16.351 (16.351) | 16.068-16.515 (same) | 16.068-16.669 (16.06-16.67) |
| NGC 5053 | 16.137 +- 0.103 | 16.138 +- 0.103 | 0.0159 +- 0.0108 | 16.179 (16.180) | 15.826-16.447 (15.829-16.446) | 15.826-16.576 (15.82-16.58) |
| NGC 5466 | 15.951 +- 0.095 | 15.955 +- 0.093 | 0.0159 +- 0.0108 | 15.994 (15.997) | 15.667-16.236 (15.677-16.232) | 15.667-16.365 (15.66-16.37 vs csv 15.67-16.37) |
| NGC 6362 | 14.455 +- 0.067 | same | 0.0721 +- 0.0111 | 14.649 (14.649) | 14.254-14.656 (same) | 14.358-14.939 (14.35-14.94) |
- The rule is implemented as stated (mu606 = mu0 + 2.68 E68; E68 = 1.06 E(B-V); sigma formula; box = parallelogram; rectangle
  rounded outward). The only differences come from the rounded Lengen inputs (W1): NGC 5466 centre -0.004, box low edge -0.010,
  grid3 low edge 15.66 (not 15.67); M15 / NGC 5053 <= 0.004. Negligible but trivially fixable.
- R = 2.68 and E68/E(B-V) = 1.06 are internally consistent with L0 sect. 7 (F99, R_V 3.1); A606 = 2.84 E(B-V) = 2.68 x 1.06. OK.

### W8. Preview reproduction (own script `CRITIC_scripts/repro_preview.py`, frozen posterior.weigh, own prior code)
| fit | variant | mine | BOXES.md sect. 2/4 | verdict |
|---|---|---|---|---|
| NGC 6362 W | production | 12.470 +- 1.309, 19828 rows, 716 runs | 12.47 +- 1.31 (19828, 716) | reproduced |
| NGC 6362 W | new box | 12.469 +- 1.305, 19762 rows, 707 runs | 12.47 +- 1.30 (19761, 707) | reproduced (1 boundary row, rounded centre) |
| NGC 6362 W | prior | 12.399 +- 0.882, 716 runs; mu 14.643, E 0.0718 | 12.40 +- 0.88 (716); 14.643 / 0.0718 | reproduced |
| M55 W | production | 15.474 +- 1.200, 4501 rows, 452 runs | 15.47 +- 1.20 (4501, 452) | reproduced |
| M55 W | new box | 15.690 +- 0.871, 4135 rows, 423 runs | 15.69 +- 0.87 (4135, 423) | reproduced |
| M55 W | prior | 16.057 +- 0.692; mu 13.834, E 0.0956 | 16.06 +- 0.69; 13.834 / 0.0955 | reproduced |

### W9. Sensitivity of the prior age to the Lengen 50/50 choice (NGC 5466 W, same script, sd 0.093, E68 0.0159 +- 0.0108)
| mu0 centre | meaning | prior age | mean mu606 |
|---|---|---|---|
| 15.897 | m_all (Lengen in at full weight) | 12.23 +- 1.12 (truncated: mu606 centre 15.94 < grid bottom 15.95) | 16.071 |
| 15.951 | adopted (m_all + m_noL)/2 (exact Lengen input) | 11.92 +- 0.94 | 16.101 |
| 16.013 | m_noL (Lengen out) | 11.66 +- 0.79 | 16.128 |
The single judgment call "mu0 = (m_all + m_noL)/2" moves the NGC 5466 age by >= 0.6 Gyr across its range (more for
NGC 5053 and M30, where |m_all - m_noL| is 0.125 and 0.103). It is a choice between two distance ladders, not a measurement,
and it applies coherently to every cluster (Lengen's shift vs BV21 is a global zero-point offset, l.552), so it should be
reported as a common systematic (all 8 ages move together), not only as a per-cluster sd term.

### W10. Missing 2022-2026 literature (searches: WebSearch + arXiv abstracts/sources fetched into `dl/critic/`)
- **MISSED: CARMA V**, "Cluster Ages to Reconstruct the Milky Way Assembly (CARMA). V. The chronological merger tree of the
  Milky Way", arXiv:2608.27611 (Aug 2026; "Accepted for publication in A&A", arXiv comments). LaTeX read in the original
  (`dl/critic/arx_2608.27611/x/aa61469-26.tex`, Table `tab:results` l.122-165; columns [M/H], E(B-V), DM, Age; BaSTI
  isochrone fits to HST ACS F606W/F814W, same method as CARMA II whose DM is a true modulus (L4)):
  | cluster | [M/H] | E(B-V) | DM | age (Gyr) | progenitor | line |
  |---|---|---|---|---|---|---|
  | NGC 4147 | -1.52 +0.05/-0.02 | 0.00 +- 0.01 | 16.43 +- 0.01 | 13.06 +0.13/-0.30 | GSE | l.134 |
  | NGC 5053 | -1.84 +0.14/-0.17 | 0.01 +- 0.01 | 16.15 +0.02/-0.01 | 13.18 +0.26/-0.28 | H99 | l.156 |
  | M15 (NGC 7078) | -1.85 +- 0.02 | 0.08 +- 0.00 | 15.08 +- 0.01 | 13.34 +0.36/-0.27 | H99-GSE | l.159 |
  | NGC 5466 | -1.69 +0.06/-0.01 | 0.00 +- 0.01 | 16.00 +0.01/-0.02 | 13.17 +0.10/-0.28 | Seq-GSE | l.164 |
  Not in lit_ages.csv/.md/PNGs and not mentioned in L1 (which lists CARMA II as "without NGC 4147"), L5, L6 or L7. Ages
  belong in the age table; DM/E(B-V) are isochrone fits (cross-checks only, not centres). Note CARMA V's NGC 4147 DM 16.43
  is +0.14 beyond the adopted mu0 16.29 and its E(B-V) 0.00 is 2 sigma below the adopted 0.021.
- Checked and correctly handled: CARMA II (Aguado-Agelet+2025, A&A 704, A255, arXiv:2502.20436; M30 row l.172: [M/H] -1.83,
  E(B-V) 0.04, DM 14.61, 13.05 +0.12/-0.09: matches lit_ages row 43); CARMA III (Ceccarelli+2025, arXiv:2503.02939,
  `aa54354-25.tex` l.163: NGC 6362 -0.92, 0.07, 14.43, 13.86 +0.33/-0.36: matches row 170); Valcin et al. 2026
  (arXiv:2603.04872): no per-cluster age table in the LaTeX, correctly excluded; Lardo, Valcin & Jimenez 2026
  (arXiv:2603.11814): re-uses the Valcin hierarchical ages (no new per-cluster values) - optional mention only.
- Searches for 2025-2026 M15 and M55 distance/age papers (RR Lyrae NIR, EB, WD, JWST) found nothing beyond what the L
  reports already use (Bhardwaj 2021 M15 15.196 +- 0.026 +- 0.039, arXiv:2108.11388, confirmed in its abstract).

### W11. Effect of moving every reddening-dependent family distance to the adopted E(B-V) (`CRITIC_scripts/recompute_boxes_redfix.py`)
Approximate corrections (my estimates; Cerny I-band HB alignment -2 x dE(B-V) as L4 used for M30; Kaluzny EB -3.1 x dE(B-V);
BV21 subdwarf +5 x dE68 vs Dotter's E(6-8), slope estimated, not taken from a paper): M15 Cerny 15.11 -> 15.08; M55 Cerny 13.53 ->
13.544, Kaluzny 13.58 -> 13.586, BV21 subdwarf 13.58 -> 13.614; NGC 6362 Kaluzny 14.511 -> 14.529; 47 Tuc BV21 SD 13.22 -> 13.254;
NGC 4147 BV21 SD 16.27 -> 16.29; M30 BV21 SD 14.68 -> 14.654. Centres move by M15 -0.002, 47 Tuc +0.002, M30 -0.005, M55 +0.009,
NGC 4147 +0.004, NGC 6362 +0.004 mag. Numerically small (<= 0.01 mag, < 0.15 sd), but the rule should be applied the same way
to every cluster, or the reports should say it is not applied.

### W12. PNGs (each read)
- **boxes_table.png**: readable, no clipping or overlaps; every number checked against boxes.csv / BOXES.md (centres, sd,
  rectangles, Ying T4 boxes, ages and flags agree). Problems: (a) the production column carries no flags, though production
  posteriors are the most truncated (M30 W 59 % at mu606 14.60, NGC 4147 Ying-iso 42 % at 16.50, M55 W 26 % at 13.80, M15 W
  26 % at the age ceiling; BOXES.md sect. 2). For NGC 4147 and 5053 the "new box" age is the production age and is flagged *,
  while the production cell is not. (b) The reference footer leaves out the papers behind the sources column: Cerny+2020
  (arXiv:2012.09701), Bhardwaj+2021 (ApJ 922, 20), Kaluzny+2014/2015, Thompson+2020, Brogaard+2011/2012 (NGC 6791 EB),
  Li+2023 and Muraveva+2025 (M15 RRL), Legnardi+2023 (differential reddening), Fitzpatrick 1999 / L0 (R = 2.68),
  O'Malley/Chaboyer 2017 (subdwarfs), Dotter+2010 (the reddenings inside the BV21 subdwarf distances). (c) For NGC 6791 the
  "old box (Ying T4)" column shows the existing grid; NGC 6791 is not in Ying.
- **lit_ages_table_1-4.png, _ngc6791.png**: readable, no clipping; footnotes complete for the symbols used (b, d, e, a, m,
  *, dagger, c, u). Spot-checked values against lit_ages.csv and the originals (W4, W5, W10): OK except (d) Thompson+2020
  (page 4) shows mu0 13.224, which is the value in a figure caption (`thompson2020/.../47Tuc_Thompson_etal_final.tex` l.964).
  The paper's distance is 4.55 +- 0.03 kpc, i.e. mu0 13.29 (l.773-776; individual stars 13.283-13.306), and that is the value
  used in the 47 Tuc EB family and by Salaris+2025 (page 4: "mu0 13.29 (Thompson 2020)"). (e) Dufresne+2026 rows: the PNG says
  (m-M)_G 13.333 +- 0.058 / 13.337 +- 0.062, but the paper text calls it "(m-M)_V = 13.333 +- 0.058"
  (`audit/A1_dl_ngc6791/dufresne2026.txt` l.34, 898). Reading it as an apparent G modulus is the audit's interpretation (A3 F10)
  and should be footnoted. (f) CARMA V is missing for NGC 4147, 5053, 5466 and M15 (W10).
- **lit_ages_refs.png**: readable and alphabetical. Missing CARMA V. Incomplete journal data (not errors): Valcin+2025
  (arXiv:2503.19481, no journal; JCAP per a web snippet, unverified), Wagner-Kaiser+2017b (arXiv:1609.01527, no journal),
  Gontcharov+2026 VIII (arXiv:2605.28505). Gontcharov+2023b is listed as "MNRAS 526, 5628, arXiv:2402.06524"; the arXiv record
  (paper V, NGC 6397 and M55) has no journal reference, so the volume is unverified.
- Correction to my W5 note: all Marin-Franch rows use the ZW scale consistently (lit_ages.csv `errors_as_published`), so no
  fix is needed there.

### W13. Isochrone independence of the centres (check 2)
- Correctly excluded from the centres: BV21 mean distances (half isochrone/ZAHB), Ying T7, Dotter, VandenBerg ZAHB, Valcin,
  Gontcharov, CARMA, WK17. E(B-V) centres are SF11 / RR Lyrae / spectroscopic, not isochrone fits (W2).
- Not strictly isochrone-independent: (i) BV21 subdwarf distances (Dotter 2010 DSEP-fit reddenings; PARSEC membership and
  metallicity corrections; W3). (ii) Huang+2019 SkyMapper giant distances in the M30 families (14.65 +- 0.13): Huang et al.
  2019 (ApJS 243, 7; `dl/m55/huang2019/x/SMSS-Giant.tex` l.41-43, 309, 335-336, read in the original) take absolute
  magnitudes from giant-branch fiducials of six clusters (Bernard et al. 2014) placed at adopted literature distances. That is
  empirical but circular, since it uses compiled GC distances. Small weight, but it should be labelled.
- Lengen anchors: their mufit uses the cluster's own Gaia parallax, so for M30, M55, NGC 6362 and 47 Tuc it double-counts the
  "Gaia parallax" family (BOXES sect. 7 acknowledges this).

### W14. Sigmas (check 4)
sd(mu0) 0.051-0.103 and sd(E68) 0.011-0.014. A flat box of width w has sd w/sqrt(12), so the old 0.30-0.40 mag Ying boxes had
sd 0.087-0.115: **the new Gaussian priors are about as informative as the old flat boxes but do not have hard edges**. With
the +-4 sigma grids they will not truncate the posterior. Along the 10-19 Gyr/mag KS valley they map to 0.5-2 Gyr in age,
so they are not uninformative. The +-3 sigma flat boxes (0.48-0.76 mag in mu606) are weak, as BOXES sect. 5 says.
Concern: sd(E68) 0.011-0.014 treats the fitted E68 as pure reddening. In the fit, E68 also absorbs any colour zero-point
error of the isochrones (BCs, Teff scale), typically 0.01-0.03 mag. So the prior partly acts as a prior on the isochrone
colour calibration (for example, M15 W wants E68 ~ 0.03 vs 0.101 +- 0.012). Recommended as a sensitivity run (optional below).

## REQUIRED FIXES
1. **Add the missed CARMA V ages** (arXiv:2608.27611, accepted A&A; Table `tab:results`, read in the original):
   NGC 4147 13.06 +0.13/-0.30 Gyr ([M/H] -1.52, E(B-V) 0.00, DM 16.43); NGC 5053 13.18 +0.26/-0.28 (-1.84, 0.01, 16.15);
   M15 13.34 +0.36/-0.27 (-1.85, 0.08, 15.08); NGC 5466 13.17 +0.10/-0.28 (-1.69, 0.00, 16.00). Add them to lit_ages.csv/.md/
   .json, lit_ages_table_1/2/3.png and lit_ages_refs.png. Add the DM / E(B-V) as isochrone-fit cross-checks (not centres) in
   L1, L5, L6, L7 and BOXES.md. Correct L1's statement that the CARMA work omits NGC 4147 (CARMA II does; CARMA V includes it).
2. **Report the Lengen 50/50 choice as a common, correlated systematic** and bracket every prior-preview age with the m_noL
   and m_all centres. For example, NGC 5466 W: 11.66 +- 0.79 (m_noL 16.013) / 11.92 +- 0.94 (adopted) / 12.23 +- 1.12
   (m_all 15.897, truncated) Gyr (W9). Lengen's offset from BV21 is global: mean -0.15 mag (anchors) / -0.17 mag (hosts),
   dispersions 0.08 / 0.15 (Lengen+2026 main.tex l.552). For our clusters it is -0.08 to -0.28 mag (W1). It must not be
   averaged down as if it were independent per cluster when ages are combined.
3. **Use the exact Lengen inputs** (VizieR J/A+A/706/A87): NGC 5466 15.7655 +- 0.0265 (not 15.77 +- 0.03); M15 14.8746 +-
   0.0226 (not stat 0.025); NGC 5053 15.9405 +- 0.0285; NGC 4147 16.1847 +- 0.0328. Corrected centres: NGC 5466 mu0 15.951 +-
   0.095, mu606 15.994, box implied mu0 15.667-16.236, grid3 mu606 15.66-16.37 (the low edge moves from 15.67); M15 15.121 +-
   0.072 (rectangles unchanged); NGC 5053 16.137 +- 0.103 (W7). In L7, fix the "stat 0.025 = sqrt(0.103^2-0.10^2)"
   derivation: the tabulated e_mufit is 0.0226.
4. **Apply the reddening rule consistently.** Move every reddening-dependent family distance to the adopted E(B-V) for every
   cluster, or for none. Today M30 and NGC 6362 Cerny values are moved, but M15 and M55 are not, and neither are the
   Kaluzny EBs or BV21 subdwarfs. Values at the adopted E(B-V): M15 Cerny 15.11 -> 15.08 (Cerny+2020 Table 1 at E 0.08);
   M55 Cerny 13.53 -> 13.54 (Table 1 at E 0.12); M55 Kaluzny+2014 13.58 -> 13.59 ((m-M)_V 13.94, l.577-580); NGC 6362
   Kaluzny+2015 14.511 -> 14.529 ((m-M)_V 14.74 at E 0.075, l.249-258, 427). Effect on the centres is <= 0.01 mag (W11).
5. **Relabel the BV21 subdwarf family and propagate its dependence on reddening.** BV21 de-reddened with Dotter+2010
   DSEP-fit E(6-8) and selected members with PARSEC (BV21 paper.tex l.299-308). Dotter E(6-8): 47 Tuc 0.023, NGC 4147 0.018,
   NGC 5053 0.021, NGC 5466 0.023, NGC 6362 0.070, M55 0.113, M15 0.083, M30 0.053 (PaperIX_ph.tex l.1193-1242), vs adopted
   E68 0.030, 0.022, 0.016, 0.016, 0.072, 0.120, 0.101, 0.048. Either rescale (about +5 mag per mag of dE68: 47 Tuc 13.254,
   NGC 4147 16.29, M55 13.61, M30 14.65; my estimate) or add the term to its sigma. In BOXES sect. 1, stop calling this family
   isochrone-independent without qualification. Also label Huang+2019 (M30 family 14.65 +- 0.13) as calibrated on
   cluster fiducials at compiled distances (W13).
6. **boxes_table.png**: (a) flag the production column with the same */‡/§ rule. Production is the most truncated case:
   M30 W 59 % at mu606 14.60; NGC 4147 Ying-iso 42 % at 16.50; M55 W 26 % at 13.80; M15 W 26 % at the age ceiling.
   (b) Complete the reference footer with the papers listed in W12. (c) Footnote that the NGC 6791 "old box" entry is the
   existing grid (np.arange(13.23, 13.51, 0.01) x np.arange(0.10, 0.21, 0.01)), not a Ying box.
7. **lit_ages (csv/md/json/PNG page 4)**: for Thompson+2020, show the paper's distance mu0 13.29 (4.55 +- 0.03 kpc; MNRAS 492,
   4254, arXiv:2001.01481, l.773-776). 13.224 appears only in a figure caption (l.964); if it is kept for the CMD comparison
   that gave 12.0 Gyr, say so. **NGC 6791 PNG**: footnote that Dufresne+2026 writes "(m-M)_V = 13.333 +- 0.058" (paper l.34,
   898) and that the table shows it as an apparent G modulus by the audit's reading (A3 F10).
8. **BOXES.md sect. 1 wording**: "0.15-0.19 mag shorter than BV21 globally" should read "mean 0.15 mag (37 anchors) and 0.17
   mag (56 hosts) shorter, dispersions 0.08 and 0.15 mag (Lengen+2026 l.552); 0.08-0.28 mag for our eight clusters".

## OPTIONAL SUGGESTIONS
- Run an E68-prior sensitivity case with an extra isochrone-colour term (e.g. sd(E68) (+) 0.02). The fitted E68 absorbs
  colour-calibration errors, so the literature E68 prior also constrains the isochrones' colours (M15 W, M30 W pile at the
  E68 floor) (W14).
- The rule "best cell per (run, age) by KS-density x prior" changes the production rule (min KS per (run, age)). State this
  in the recommendation and show that it matters little (e.g. compare with min-KS cell selection and then the prior weight).
- Model the mu0-E(B-V) correlation of reddening-dependent families (EBs: mu0 = (m-M)_V - 3.1 E, Teff from dereddened colours;
  subdwarfs: about +5 dE68) instead of independent N(mu0) x N(E68). Inference: a modest correlation would tilt the prior
  ellipse. Its size is not computed here.
- The NIR/Wesenheit RR Lyrae and kinematic families are independent of reddening. A reddening-free cross-check centre
  (kinematics + Wesenheit/NIR RRL + parallax only) would show how much the optical families pull each centre.
- 47 Tuc sys 0.04 vs 0.05 elsewhere is justified in BOXES; keep the justification next to the table.
- Mention Lardo, Valcin & Jimenez 2026 (arXiv:2603.11814) only as re-using the Valcin ages (no new per-cluster values).
- lit_ages_refs.png: add journal data where known (Valcin+2025; Wagner-Kaiser+2017b). Mark Gontcharov+2023b's "MNRAS 526,
  5628" as unverified (the arXiv:2402.06524 record has no journal reference).

## Summary of what was verified in the original (counts)
Distances/reddenings: 8 Lengen mufit (VizieR), 8 SF11 E(B-V) (IRSA), 13 BV21 entries (findis_tab), 8 Dotter E(6-8),
7 Cerny (m-M)_0 and E(B-V), Kaluzny 2014 and 2015 EB moduli, Thompson 2020 distance, Ying T4 boxes (8). Ages: 13 Ying T7
values, 8 Dotter ages, CARMA II M30, CARMA III NGC 6362, 4 CARMA V (new). Arithmetic: all 8 boxes recomputed, 8 Marin-Franch
and 4 log-age conversions; previews reproduced for NGC 6362 W and M55 W (production, box, prior).
END OF REPORT
