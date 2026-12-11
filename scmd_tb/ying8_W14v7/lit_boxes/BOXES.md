# BOXES: literature-based distance / reddening boxes for every fit (S1_boxes 2026-12-10; revised by F1_final 2026-12-11)

Agent S1_boxes, revised by F1_final after the referee report `CRITIC.md` (changes listed in `FIXES.md`; the pre-fix
version is kept at `F1_scripts/before/BOXES.md`). Rules: CONTEXT.md. Inputs: L0_conversions, L1-L9 reports, audit A3 and
F05/F06/F12/F33. No Slurm; login-node only.

## 1. The rule (one rule for all clusters; script `S1_scripts/make_boxes.py`, output `S1_scripts/make_boxes.out`, `S1_scripts/boxes_core.json`)

Parameters of our fits (CONTEXT, audit A3 F1/F2): mu = mu606 = apparent F606W modulus, E = E68 = E(F606W-F814W).
Coefficients (L0_conversions.json, `coefficients.acs`, own synthetic photometry, F99 R_V 3.1, read in the L0 output):
A606 = 2.84 E(B-V), E68 = 1.06 +- 0.04 E(B-V) (Johnson / SF11-true scale), R = A606/E68 = 2.68 +- 0.10, so
**mu606 = mu0 + 2.68 E68 and implied mu0 = mu606 - 2.68 E68.** (The audit's 2.885/1.025/2.815 moves centres by <= 0.005
and implied mu0 by <= 0.016, L0.)

**Centres.**
- mu0: only isochrone-independent distances (EB, Gaia parallax, Gaia/HST kinematics, subdwarf MS fitting (see (c) below), RR Lyrae /
  SX Phe / T2Cep with empirical zero points, empirical HB alignment to the omega Cen DEB, white dwarfs), grouped in method
  families as in the L reports (each family sigma = stat (+) its zero-point systematic, as tabulated there).
  The one unresolved scale question that affects every cluster is the Gaia-parallax-anchored Leavitt-law ladder of
  Lengen et al. 2026 (A&A 706, A87, arXiv:2509.16331; VizieR J/A+A/706/A87 tablee2 anchors / tablee3 hosts, read in
  the original by L1-L8), which is shorter than BV21 by a mean 0.15 mag (37 anchors) and 0.17 mag (56 hosts), dispersions 0.08 and 0.15 mag
  (Lengen+2026 main.tex l.552), and by 0.08-0.28 mag for our eight clusters (CRITIC W1). **Rule: m_all = weighted mean of all
  families including the Lengen value (sigma = its stat (+) 0.04 zero point, for anchors and hosts alike);
  m_noL = the same without it; mu0 = (m_all + m_noL)/2.** (Changes vs the L reports: L3/L4/L8 left the anchor Lengen
  value out and L2 merged it into an RR Lyrae input; L5-L7 used a Lengen sigma of 0.08-0.10 instead of stat (+) 0.04.
  Relative to the L reports' adopted values the centres move by -0.048 (M30), -0.031 (M55), -0.028 (M15), -0.025
  (NGC 5466), -0.012 (NGC 5053), -0.008 (NGC 4147), -0.007 (47 Tuc), -0.005 (NGC 6362).)
  BV21's mean distance (half isochrone/ZAHB fits, formal errors) and all isochrone fits (incl. Ying 2025 Table 7 and
  CARMA II/III/V) are cross-checks only.
  **F1 additions to the rule.** (a) Exact Lengen inputs from VizieR J/A+A/706/A87 (e.g. NGC 5466 15.7655 +- 0.0265, M15
  14.8746 +- 0.0226). (b) Every reddening-dependent family distance with a documented reddening dependence is moved to the
  adopted E(B-V): Cerny+2020 Table 1 with dmu0/dE(B-V) = -1.8 (all seven clusters), Kaluzny EBs with mu0 = (m-M)_V -
  3.1 E(B-V) (M55, NGC 6362), L2's NGC 6362 RR Lyrae / SX Phe from E 0.070 to 0.068. Not moved: optical RR Lyrae
  composites with mixed member reddenings (NGC 4147, 5053, M15; |dE| <= 0.005), and L8's 47 Tuc composites.
  (c) **The BV21 subdwarf distances are not strictly isochrone-independent**: BV21 dereddened with the DSEP-fit E(6-8) of
  Dotter+2010 and selected members with PARSEC isochrones (BV21 paper.tex l.299-308). Their values are kept, but
  5 |E68_adopted - E68_Dotter| (estimated MS-fit slope, not a published number) is added in quadrature to the sigma of
  every family containing them. The M30 SkyMapper-giant family (Huang+2019) is calibrated on GC fiducials placed at
  compiled distances (empirical but partly circular).
- E(B-V): the isochrone-independent consensus of each L report on the Johnson / SF11-true scale (SF11 over the ACS field,
  RR Lyrae colours, spectroscopic/Stromgren/NIR determinations); Harris 2010 (undocumented compilation) and raw SFD
  (14 % high) are not used as centres. E68 = 1.06 E(B-V).

**Sigmas** (total = stat + sys + disagreement, plus conversion, zero point and differential reddening):
- sd(mu0)^2 = sf^2 + sys^2 + (|m_all - m_noL|/2)^2 + (0.10 E68)^2 + 0.02^2, floor 0.03; sf = formal error of m_noL,
  scaled by sqrt(chi2_nu) if > 1; sys = 0.05 distance-ladder systematic (RR Lyrae / subdwarf / HB / parallax-ZP scales;
  0.04 for 47 Tuc, whose distance is EBs + SMC-referenced Gaia parallax + kinematics, set by the EB Teff scale, L8 sect. 6);
  half the Lengen split = disagreement between ladders; 0.10 E68 = R uncertainty (L0) propagated into the implied mu0;
  0.02 = ACS F606W zero point (L8 sect. 8 after Brogaard et al. 2017, MNRAS 468, 645, l.598-612).
- sd(E(B-V)) = max(L report sd, 0.01, 0.1 E(B-V)) (the floor binds for every cluster except M55);
  sd(E68)^2 = (1.06 sd_E)^2 + (0.04 E(B-V))^2 + sd_DR^2, sd_DR = differential reddening in E68 units inside the ACS field
  (Legnardi et al. 2023, MNRAS 522, 367, arXiv:2304.05076, as read by the L reports; NGC 4147 not in Legnardi: upper limit
  0.005 used).

**Boxes and priors.**
- Literature box = mu0 +- 3 sd in implied mu0 (= mu606 - 2.68 E68) and E68 +- 3 sd (E68 >= 0): a parallelogram in our
  (mu606, E68) grid. Its 2-sigma core is used for the coverage numbers.
- Grid range = the rectangle containing the parallelogram, rounded outward (0.01 in mu, 0.005 in E); for the prior
  variant the rectangle containing +-4 sigma.
- Gaussian prior: N(mu606 - 2.68 E68; mu0, sd_mu0) x N(E68; E68_c, sd_E68), truncated at E68 = 0, multiplied into the
  production weights (null-KDE density of the KS); the best cell per (run, age) is then chosen by the product.


**The distance-ladder choice is a common systematic.** mu0 = (m_all + m_noL)/2 is a choice between two distance ladders,
not a measurement. Lengen's offset from BV21 is global, so moving the centre to m_noL or m_all moves every cluster the same
way. Each prior preview is therefore bracketed by priors centred on m_noL and on m_all (sect. 4/5). When ages are combined
over clusters, carry this as one correlated term (about half the m_noL..m_all age range), not as independent per-cluster
errors.

### 1a. Adopted values (all numbers from `S1_scripts/make_boxes.out`, after the F1 fixes)

| cluster | m_all (chi2/nu) | m_noL (chi2/nu) | Lengen (kind) | **mu0 +- sd** | E(B-V) L-report -> adopted | **E68 +- sd** | mu606 centre | box implied mu0 | box E68 | grid rectangle (3 sigma) mu606 / E68 | +-4 sigma rectangle |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M15 | 15.082 +- 0.024 (30.8/7) | 15.156 +- 0.028 (3.1/6) | 14.8746 +- 0.046 (host) | **15.119 +- 0.072** (sf 0.028, sys 0.05, half 0.037) | 0.095 +- 0.010 -> 0.095 +- 0.010 | **0.1007 +- 0.0123** | 15.389 +- 0.079 | 14.904-15.335 | 0.0637-0.1377 | 15.07-15.71 / 0.060-0.140 | 14.96-15.81 / 0.050-0.150 |
| 47Tuc | 13.260 +- 0.022 (1.3/5) | 13.266 +- 0.023 (0.4/4) | 13.1916 +- 0.076 (anchor) | **13.263 +- 0.051** (sf 0.023, sys 0.04, half 0.003) | 0.028 +- 0.007 -> 0.028 +- 0.010 | **0.0297 +- 0.0118** | 13.343 +- 0.060 | 13.111-13.415 | 0.0000-0.0650 | 13.11-13.59 / 0.000-0.070 | 13.06-13.68 / 0.000-0.080 |
| M30 | 14.548 +- 0.032 (24.6/8) | 14.653 +- 0.040 (6.0/7) | 14.3722 +- 0.052 (anchor) | **14.601 +- 0.085** (sf 0.040, sys 0.05, half 0.052) | 0.045 +- 0.010 -> 0.045 +- 0.010 | **0.0477 +- 0.0112** | 14.728 +- 0.090 | 14.345-14.856 | 0.0142-0.0812 | 14.38-15.08 / 0.010-0.085 | 14.26-15.19 / 0.000-0.095 |
| M55 | 13.509 +- 0.031 (5.1/6) | 13.553 +- 0.038 (1.3/5) | 13.4272 +- 0.052 (anchor) | **13.531 +- 0.071** (sf 0.038, sys 0.05, half 0.022) | 0.113 +- 0.012 -> 0.113 +- 0.012 | **0.1198 +- 0.0136** | 13.852 +- 0.079 | 13.319-13.742 | 0.0788-0.1607 | 13.53-14.18 / 0.075-0.165 | 13.42-14.29 / 0.065-0.175 |
| NGC4147 | 16.265 +- 0.033 (8.3/5) | 16.319 +- 0.043 (4.3/4) | 16.1847 +- 0.052 (host) | **16.292 +- 0.075** (sf 0.044, sys 0.05, half 0.027) | 0.021 +- 0.005 -> 0.021 +- 0.010 | **0.0223 +- 0.0118** | 16.351 +- 0.081 | 16.067-16.516 | 0.0000-0.0575 | 16.06-16.68 / 0.000-0.060 | 15.99-16.78 / 0.000-0.070 |
| NGC5053 | 16.068 +- 0.035 (16.5/3) | 16.195 +- 0.049 (3.0/2) | 15.9405 +- 0.049 (host) | **16.131 +- 0.103** (sf 0.060, sys 0.05, half 0.064) | 0.015 +- 0.004 -> 0.015 +- 0.010 | **0.0159 +- 0.0108** | 16.174 +- 0.107 | 15.823-16.440 | 0.0000-0.0483 | 15.82-16.57 / 0.000-0.050 | 15.71-16.71 / 0.000-0.060 |
| NGC5466 | 15.883 +- 0.034 (13.2/4) | 16.008 +- 0.049 (0.9/3) | 15.7655 +- 0.048 (host) | **15.945 +- 0.096** (sf 0.049, sys 0.05, half 0.062) | 0.015 +- 0.005 -> 0.015 +- 0.010 | **0.0159 +- 0.0108** | 15.988 +- 0.100 | 15.658-16.233 | 0.0000-0.0483 | 15.65-16.37 / 0.000-0.050 | 15.56-16.49 / 0.000-0.060 |
| NGC6362 | 14.436 +- 0.025 (10.9/7) | 14.487 +- 0.030 (1.3/6) | 14.3166 +- 0.046 (anchor) | **14.461 +- 0.067** (sf 0.030, sys 0.05, half 0.026) | 0.068 +- 0.010 -> 0.068 +- 0.010 | **0.0721 +- 0.0111** | 14.655 +- 0.074 | 14.259-14.664 | 0.0387-0.1055 | 14.36-14.95 / 0.035-0.110 | 14.26-15.05 / 0.025-0.120 |

Lengen column: mu_fit (VizieR) with sigma = e_mufit (+) 0.04 zero point. 47 Tuc sys is 0.04, not 0.05: its distance is EBs +
SMC-referenced Gaia parallax + kinematics, set by the EB Teff scale (L8 sect. 6).

Family inputs (mu0, sigma) as used, transcribed from the L reports (each value read in the original by the L agent unless
that report marks it otherwise), after the F1 reddening moves and sigma inflation (`S1_scripts/make_boxes.py`):
- **M15** (L7_M15.md A8 (Lengen host tablee3 recno 53, e_mufit 0.0226)): Bhardwaj2021 RRL NIR 15.196 +- 0.047; Bhardwaj2021 T2Cep Ks 15.180 +- 0.057; HST kinematic (BV21) 15.080 +- 0.090; Gaia cluster parallax (VB21/CR24) 15.150 +- 0.240; Li2023 Gaia DR3 RRL 15.180 +- 0.080; Muraveva2025 RRL 15.080 +- 0.080; Cerny2020 HB/omega Cen DEB 15.083 +- 0.100; Lengen 2026 14.8746 +- 0.046. E(B-V) sources: SF11 0.094, Harris 0.10, VdB24 0.101, DB2000 FIR 0.11 x 0.86 (L7 B2/D).
- **47Tuc** (L8_47Tuc.md sect. 6 composites (Lengen anchor tablee2 recno 1, 1 RRab)): EBs (Thompson2020, Brogaard2017) 13.270 +- 0.045; Gaia parallax SMC-referenced (Maiz Apellaniz2021, Chen2018) 13.270 +- 0.035; kinematic (BV21, Baumgardt2019, Watkins2015) 13.260 +- 0.060; white dwarfs 13.300 +- 0.100; BV21 Gaia EDR3 subdwarfs (Dotter10 DSEP E(6-8) dereddening) 13.220 +- 0.087; Lengen 2026 13.1916 +- 0.076. E(B-V) sources: SF11 0.028, SFD x 0.86-0.88 0.028, Gratton2003 spectroscopic 0.024, Na D 0.020, Harris 0.04 (L8 5e).
- **M30** (L4_M30.md A5 (Lengen anchor tablee2 recno 37)): Gaia parallax (VB21-0.007, CR24, G24) 14.450 +- 0.190; BV21 Gaia kinematic 14.690 +- 0.120; BV21 Gaia EDR3 subdwarfs (Dotter10 DSEP E(6-8) dereddening) 14.680 +- 0.084; HST-FGS/TGAS subdwarfs (Chaboyer2017, O'Malley2017) 14.790 +- 0.120; Hipparcos subdwarfs (Carretta2000, Sandquist1999) 14.750 +- 0.100; RRL Fourier + SX Phe (Kains2013) 14.555 +- 0.110; Cerny2020 HB/omega Cen DEB 14.511 +- 0.110; SkyMapper giants (Huang2019; calibrated on GC fiducials at compiled distances) 14.650 +- 0.130; Lengen 2026 14.3722 +- 0.052. E(B-V) sources: SF11 0.044, SFD 0.051, DB2000 0.05, Sandquist1999 0.052, Cerny2020 0.04 (L4 B2/D).
- **M55** (L3_M55.md A5 (Lengen anchor tablee2 recno 36)): Gaia EDR3 parallax (VB21/BV21/CR24/G23) 13.450 +- 0.110; Gaia EDR3 kinematic (BV21) 13.580 +- 0.100; EB V54 Kaluzny2014 13.590 +- 0.086; BV21 Gaia EDR3 subdwarfs (Dotter10 DSEP E(6-8) dereddening) 13.580 +- 0.087; VdB&D2018 Gaia DR2 subdwarfs 13.540 +- 0.080; Cerny2020 HB/omega Cen DEB 13.543 +- 0.108; Lengen 2026 13.4272 +- 0.052. E(B-V) sources: SF11 0.117, Alves2014 NIR 0.097, Olech1999 RRab 0.11, Richter1999 Stromgren 0.11, Cerny2020 0.12 (L3 B3).
- **NGC4147** (L1_NGC4147.md A7 (Lengen host tablee3 recno 6)): AF2018 RRc Fourier 16.400 +- 0.073; Cerny2020 HB/omega Cen DEB 16.368 +- 0.116; BV21 Gaia EDR3 subdwarfs (Dotter10 DSEP E(6-8) dereddening) 16.270 +- 0.083; Hernitschek2019 PS1 RRab 16.340 +- 0.120; AF2004 RRL (via BV21) 16.130 +- 0.120; Lengen 2026 16.1847 +- 0.052. E(B-V) sources: SF11 0.022 (ACS field), SFD 0.026, VdB24 0.024, Harris 0.02 (L1 B4).
- **NGC5053** (L5_NGC5053.md sect. 5 (Lengen host tablee3 recno 9)): RR Lyrae PL/Fourier (9 values) 16.120 +- 0.070; subdwarf MS fitting (BV21 (Dotter10 E(6-8)), Chaboyer17, O'Malley17) 16.310 +- 0.084; Cerny2020 HB/omega Cen DEB 16.181 +- 0.120; Lengen 2026 15.9405 +- 0.049. E(B-V) sources: SF11 0.0149 (ACS field), Harris 0.01, VdB24 0.016, Nemec 0.018 (L5 sect. 4).
- **NGC5466** (L6_NGC5466.md sect. 5 (Lengen host tablee3 recno 11)): RR Lyrae PL/Fourier (8 values, at E 0.015) 15.977 +- 0.070; subdwarf MS fitting (BV21 (Dotter10 E(6-8)), Chaboyer17, O'Malley17) 16.070 +- 0.087; Cerny2020 HB/omega Cen DEB 15.971 +- 0.120; Gaia DR3 parallax (CR24) 16.110 +- 0.390; Lengen 2026 15.7655 +- 0.048. E(B-V) sources: SF11 0.0149 (ACS field), VdB24 0.016, SFD 0.017-0.02, Planck 0.02, Lallement 0.01 (L6 sect. 4).
- **NGC6362** (L2_NGC6362.md A9 (RR Lyrae at the Fourier/LMC scale, L2's '14.49 +- 0.05' variant; Lengen anchor tablee2 recno 26)): EB Kaluzny2015 14.529 +- 0.064; Gaia DR3 parallax (Cruz Reyes2024) 14.418 +- 0.170; Gaia+HST kinematic (BV21) 14.440 +- 0.100; RR Lyrae Fourier/LMC scale (AF2018, AF2024, Olech2001) 14.496 +- 0.050; Cerny2020 HB/omega Cen DEB 14.492 +- 0.108; SX Phe (AF2018) 14.518 +- 0.150; subdwarfs (BV21 (Dotter10 E(6-8)), O'Malley2017) 14.440 +- 0.076; Lengen 2026 14.3166 +- 0.046. E(B-V) sources: SF11 0.064, AF2018 RRab 0.063, KW2001 0.073, Olech2001 0.080, VdB24 maps 0.069 (L2 B4).

**Isochrone-fit cross-checks (not centres), new in F1: CARMA V** (arXiv:2608.27611, accepted A&A; BaSTI fits to HST ACS
F606W/F814W; Table `tab:results` l.122-165 read in the original by CRITIC W10): NGC 4147 DM 16.43 +- 0.01, E(B-V) 0.00 +- 0.01
(+0.14 mag beyond our mu0 16.29 and 2 sigma below our E(B-V) 0.021); NGC 5053 16.15 +0.02/-0.01, 0.01 +- 0.01 (our 16.13,
0.015); NGC 5466 16.00 +0.01/-0.02, 0.00 +- 0.01 (our 15.95, 0.015); M15 15.08 +- 0.01, 0.08 +- 0.00 (our 15.12, 0.095). DM is a
true modulus as in CARMA II (L4). Like the other isochrone fits, CARMA V sits at or beyond the long-distance side of the
isochrone-independent centres for NGC 4147/5053/5466 and below them for M15.

## 2. Preview log (raw output of the F1 rerun, `S1_scripts/F1_preview_<fit>.out`; the S1 log is in `F1_scripts/before/BOXES.md`)

Script `S1_scripts/preview.py` (adapted copy of `audit/A3_scripts/distance_prior_test_v2.py`), frozen `posterior.weigh`.
'REPRODUCES' = age mean, sd, rows and runs equal the production posterior_summary.csv. Variants: prod, box, prior, pr_noL /
pr_all (prior centred on m_noL / m_all), pr_Ecl (sd(E68) (+) 0.02), pr_pcl (production cell x prior).
```
== M15_DSEP4: m15_final_mc_refined; rows 879416 -> 879380 below age limits; cut 0.0154; production file posterior_strict_yingbox: {'age': 14.210702105318529, 'sd': 0.1767884901938259, 'runs': 12, 'rows': 12}
   prod  : age  14.21 +- 0.18 (   12 rows,   12 runs) mu 15.552 E 0.0929 mu0 15.304; minKS 0.0141; trunc-edges 0.057 {'mu_top': 0.057}; grid-edges {'mu_top': 0.057}; box-edges {'mu0_high': 0.12}; age-ceiling 0.000 | REPRODUCES
   box   : age  14.14 +- 0.19 (   25 rows,   25 runs) mu 15.530 E 0.0830 mu0 15.308; minKS 0.0141; trunc-edges 0.029 {'mu_top': 0.029}; grid-edges {'mu_top': 0.029}; box-edges {'mu0_high': 0.161}; age-ceiling 0.000
   prior : age  14.19 +- 0.18 (   67 rows,   43 runs) mu 15.544 E 0.0949 mu0 15.289; minKS 0.0135; trunc-edges 0.022 {'mu_top': 0.022}; grid-edges {'mu_top': 0.022}; box-edges {'mu0_high': 0.033, 'E_low': 0.009}; age-ceiling 0.000
   pr_noL: age  14.19 +- 0.18 (   67 rows,   43 runs) mu 15.546 E 0.0945 mu0 15.293; minKS 0.0135; trunc-edges 0.029 {'mu_top': 0.029}; grid-edges {'mu_top': 0.029}; box-edges {'mu0_high': 0.043, 'E_low': 0.008}; age-ceiling 0.000
   pr_all: age  14.18 +- 0.17 (   67 rows,   43 runs) mu 15.542 E 0.0954 mu0 15.287; minKS 0.0135; trunc-edges 0.017 {'mu_top': 0.017}; grid-edges {'mu_top': 0.017}; box-edges {'mu0_high': 0.024, 'E_low': 0.01}; age-ceiling 0.000
   pr_Ecl: age  13.92 +- 0.41 (   67 rows,   43 runs) mu 15.502 E 0.0800 mu0 15.288; minKS 0.0135; trunc-edges 0.011 {'mu_top': 0.011}; grid-edges {'mu_top': 0.011}; box-edges {'mu0_high': 0.042, 'E_low': 0.295}; age-ceiling 0.000
   pr_pcl: age  14.19 +- 0.18 (   67 rows,   43 runs) mu 15.545 E 0.0950 mu0 15.290; minKS 0.0134; trunc-edges 0.022 {'mu_top': 0.022}; grid-edges {'mu_top': 0.022}; box-edges {'mu0_high': 0.032, 'E_low': 0.009}; age-ceiling 0.000
== M15_W: m15_final_W14v7_1000_refined; rows 1513758 -> 1513758 below age limits; cut 0.0155; production file posterior_strict_yingbox: {'age': 15.833944213205704, 'sd': 0.1361571479000055, 'runs': 5, 'rows': 10}
   prod  : age  15.83 +- 0.14 (   10 rows,    5 runs) mu 15.319 E 0.0820 mu0 15.099; minKS 0.0136; trunc-edges 0.000 {}; grid-edges {}; box-edges {}; age-ceiling 0.264 | REPRODUCES
   box   : age  15.70 +- 0.24 (  357 rows,   82 runs) mu 15.285 E 0.0688 mu0 15.101; minKS 0.0107; trunc-edges 0.000 {}; grid-edges {}; box-edges {'E_low': 0.17}; age-ceiling 0.163
   prior : age  15.71 +- 0.25 ( 4753 rows,  571 runs) mu 15.296 E 0.0717 mu0 15.103; minKS 0.0102; trunc-edges 0.000 {'mu_bottom': 0.0}; grid-edges {'mu_bottom': 0.0, 'E_bottom': 0.0}; box-edges {'E_low': 0.148}; age-ceiling 0.184
   pr_noL: age  15.70 +- 0.25 ( 4753 rows,  571 runs) mu 15.301 E 0.0717 mu0 15.108; minKS 0.0102; trunc-edges 0.000 {'mu_bottom': 0.0}; grid-edges {'mu_bottom': 0.0, 'E_bottom': 0.0}; box-edges {'E_low': 0.145}; age-ceiling 0.179
   pr_all: age  15.72 +- 0.24 ( 4753 rows,  571 runs) mu 15.290 E 0.0717 mu0 15.098; minKS 0.0102; trunc-edges 0.000 {'mu_bottom': 0.0}; grid-edges {'mu_bottom': 0.0, 'E_bottom': 0.0}; box-edges {'E_low': 0.153}; age-ceiling 0.190
   pr_Ecl: age  15.66 +- 0.32 ( 4753 rows,  571 runs) mu 15.261 E 0.0579 mu0 15.106; minKS 0.0102; trunc-edges 0.002 {'mu_bottom': 0.002}; grid-edges {'mu_bottom': 0.002, 'E_bottom': 0.0}; box-edges {'E_low': 0.691}; age-ceiling 0.175
   pr_pcl: age  15.71 +- 0.25 ( 4753 rows,  571 runs) mu 15.295 E 0.0717 mu0 15.103; minKS 0.0102; trunc-edges 0.000 {'mu_bottom': 0.0}; grid-edges {'mu_bottom': 0.0, 'E_bottom': 0.0}; box-edges {'E_low': 0.149}; age-ceiling 0.183
== M15_yingiso: m15_final_yingiso_refined; rows 633329 -> 633329 below age limits; cut 0.0155; production file posterior_strict: {'age': 12.573623501519451, 'sd': 0.7784683704834523, 'runs': 175, 'rows': 1695}
   prod  : age  12.57 +- 0.78 ( 1695 rows,  175 runs) mu 15.472 E 0.0726 mu0 15.277; minKS 0.0078; trunc-edges 0.065 {'mu_bottom': 0.026, 'mu_top': 0.039}; grid-edges {'mu_bottom': 0.026, 'mu_top': 0.039}; box-edges {'mu0_high': 0.177, 'E_low': 0.298}; age-ceiling 0.000 | REPRODUCES
   box   : age  12.36 +- 0.55 ( 1042 rows,  139 runs) mu 15.497 E 0.0814 mu0 15.279; minKS 0.0079; trunc-edges 0.019 {'mu_top': 0.019}; grid-edges {'mu_top': 0.019}; box-edges {'mu0_high': 0.113, 'E_low': 0.021}; age-ceiling 0.000
   prior : age  12.50 +- 0.49 ( 1695 rows,  175 runs) mu 15.487 E 0.0873 mu0 15.253; minKS 0.0078; trunc-edges 0.008 {'mu_bottom': 0.001, 'mu_top': 0.007}; grid-edges {'mu_bottom': 0.001, 'mu_top': 0.007}; box-edges {'mu0_high': 0.019, 'E_low': 0.007}; age-ceiling 0.000
   pr_noL: age  12.41 +- 0.50 ( 1695 rows,  175 runs) mu 15.498 E 0.0880 mu0 15.262; minKS 0.0078; trunc-edges 0.013 {'mu_bottom': 0.0, 'mu_top': 0.013}; grid-edges {'mu_bottom': 0.0, 'mu_top': 0.013}; box-edges {'mu0_high': 0.036, 'E_low': 0.005}; age-ceiling 0.000
   pr_all: age  12.58 +- 0.49 ( 1695 rows,  175 runs) mu 15.476 E 0.0864 mu0 15.245; minKS 0.0078; trunc-edges 0.005 {'mu_bottom': 0.001, 'mu_top': 0.004}; grid-edges {'mu_bottom': 0.001, 'mu_top': 0.004}; box-edges {'mu0_high': 0.009, 'E_low': 0.011}; age-ceiling 0.000
   pr_Ecl: age  12.83 +- 0.65 ( 1695 rows,  175 runs) mu 15.442 E 0.0769 mu0 15.236; minKS 0.0078; trunc-edges 0.032 {'mu_bottom': 0.029, 'mu_top': 0.003}; grid-edges {'mu_bottom': 0.029, 'mu_top': 0.003}; box-edges {'mu0_high': 0.011, 'E_low': 0.186}; age-ceiling 0.000
   pr_pcl: age  12.51 +- 0.49 ( 1695 rows,  175 runs) mu 15.491 E 0.0873 mu0 15.257; minKS 0.0078; trunc-edges 0.015 {'mu_bottom': 0.001, 'mu_top': 0.014}; grid-edges {'mu_bottom': 0.001, 'mu_top': 0.014}; box-edges {'mu0_high': 0.026, 'E_low': 0.008}; age-ceiling 0.000
== 47Tuc_DSEP4: tuc_final_mc_refined; rows 1235746 -> 1232950 below age limits; cut 0.0106; production file posterior_strict_D17: {'age': 11.722841152230302, 'sd': 0.6561282889636924, 'runs': 17, 'rows': 120}
   prod  : age  11.72 +- 0.66 (  120 rows,   17 runs) mu 13.390 E 0.0202 mu0 13.335; minKS 0.0091; trunc-edges 0.000 {}; grid-edges {}; box-edges {}; age-ceiling 0.000 | REPRODUCES
   box   : age  11.23 +- 0.84 (  189 rows,   29 runs) mu 13.431 E 0.0285 mu0 13.355; minKS 0.0089; trunc-edges 0.030 {'E_top': 0.03}; grid-edges {'E_top': 0.03}; box-edges {'mu0_high': 0.07}; age-ceiling 0.000
   prior : age  11.64 +- 0.70 (  196 rows,   30 runs) mu 13.399 E 0.0244 mu0 13.334; minKS 0.0089; trunc-edges 0.002 {'mu_top': 0.0, 'E_top': 0.002}; grid-edges {'mu_top': 0.0, 'E_top': 0.002}; box-edges {'mu0_high': 0.003}; age-ceiling 0.000
   pr_noL: age  11.62 +- 0.70 (  196 rows,   30 runs) mu 13.401 E 0.0246 mu0 13.335; minKS 0.0089; trunc-edges 0.002 {'mu_top': 0.0, 'E_top': 0.002}; grid-edges {'mu_top': 0.0, 'E_top': 0.002}; box-edges {'mu0_high': 0.003}; age-ceiling 0.000
   pr_all: age  11.67 +- 0.70 (  196 rows,   30 runs) mu 13.398 E 0.0242 mu0 13.333; minKS 0.0089; trunc-edges 0.002 {'mu_top': 0.0, 'E_top': 0.002}; grid-edges {'mu_top': 0.0, 'E_top': 0.002}; box-edges {'mu0_high': 0.003}; age-ceiling 0.000
   pr_Ecl: age  11.85 +- 0.76 (  196 rows,   30 runs) mu 13.382 E 0.0206 mu0 13.327; minKS 0.0089; trunc-edges 0.004 {'mu_top': 0.0, 'E_top': 0.004}; grid-edges {'mu_top': 0.0, 'E_top': 0.004}; box-edges {'mu0_high': 0.003}; age-ceiling 0.000
   pr_pcl: age  11.65 +- 0.70 (  196 rows,   30 runs) mu 13.399 E 0.0243 mu0 13.334; minKS 0.0089; trunc-edges 0.002 {'mu_top': 0.0, 'E_top': 0.002}; grid-edges {'mu_top': 0.0, 'E_top': 0.002}; box-edges {'mu0_high': 0.005}; age-ceiling 0.000
== 47Tuc_W: tuc_final_W14v7_refined; rows 850504 -> 850504 below age limits; cut 0.0107; production file posterior_strict_D17: {'age': 11.87066511781206, 'sd': 0.6112750989050708, 'runs': 36, 'rows': 323}
   prod  : age  11.87 +- 0.61 (  323 rows,   36 runs) mu 13.383 E 0.0244 mu0 13.318; minKS 0.0079; trunc-edges 0.000 {}; grid-edges {'E_bottom': 0.003}; box-edges {}; age-ceiling 0.000 | REPRODUCES
   box   : age  11.64 +- 0.73 (  414 rows,   42 runs) mu 13.403 E 0.0282 mu0 13.328; minKS 0.0079; trunc-edges 0.016 {'E_top': 0.016}; grid-edges {'E_bottom': 0.002, 'E_top': 0.016}; box-edges {}; age-ceiling 0.000
   prior : age  11.88 +- 0.55 (  414 rows,   42 runs) mu 13.383 E 0.0259 mu0 13.314; minKS 0.0079; trunc-edges 0.002 {'E_top': 0.002}; grid-edges {'E_bottom': 0.0, 'E_top': 0.002}; box-edges {}; age-ceiling 0.000
   pr_noL: age  11.87 +- 0.55 (  414 rows,   42 runs) mu 13.384 E 0.0261 mu0 13.315; minKS 0.0079; trunc-edges 0.002 {'E_top': 0.002}; grid-edges {'E_bottom': 0.0, 'E_top': 0.002}; box-edges {}; age-ceiling 0.000
   pr_all: age  11.90 +- 0.55 (  414 rows,   42 runs) mu 13.382 E 0.0257 mu0 13.313; minKS 0.0079; trunc-edges 0.002 {'E_top': 0.002}; grid-edges {'E_bottom': 0.0, 'E_top': 0.002}; box-edges {}; age-ceiling 0.000
   pr_Ecl: age  11.99 +- 0.63 (  414 rows,   42 runs) mu 13.373 E 0.0239 mu0 13.309; minKS 0.0079; trunc-edges 0.004 {'E_top': 0.004}; grid-edges {'E_bottom': 0.002, 'E_top': 0.004}; box-edges {}; age-ceiling 0.000
   pr_pcl: age  11.90 +- 0.55 (  414 rows,   42 runs) mu 13.384 E 0.0258 mu0 13.315; minKS 0.0079; trunc-edges 0.002 {'E_top': 0.002}; grid-edges {'E_bottom': 0.0, 'E_top': 0.002}; box-edges {}; age-ceiling 0.000
== M30_W: ying8_W14v7/fits/M30_refined; rows 2013487 -> 2013487 below age limits; cut 0.0228; production file posterior_strict: {'age': 16.357085798839552, 'sd': 0.393252229675475, 'runs': 159, 'rows': 867}
   prod  : age  16.36 +- 0.39 (  867 rows,  159 runs) mu 14.610 E 0.0100 mu0 14.583; minKS 0.0157; trunc-edges 0.587 {'mu_bottom': 0.587}; grid-edges {'mu_bottom': 0.587, 'E_bottom': 0.049}; box-edges {'E_low': 0.79}; age-ceiling 0.044 | REPRODUCES
   box   : age  16.43 +- 0.36 (  297 rows,   68 runs) mu 14.620 E 0.0194 mu0 14.568; minKS 0.0177; trunc-edges 0.322 {'mu_bottom': 0.322}; grid-edges {'mu_bottom': 0.322}; box-edges {'E_low': 0.166}; age-ceiling 0.046
   prior : age  16.46 +- 0.34 (  867 rows,  159 runs) mu 14.625 E 0.0223 mu0 14.566; minKS 0.0157; trunc-edges 0.256 {'mu_bottom': 0.256}; grid-edges {'mu_bottom': 0.256, 'E_bottom': 0.0}; box-edges {'E_low': 0.159}; age-ceiling 0.045
   pr_noL: age  16.44 +- 0.35 (  867 rows,  159 runs) mu 14.628 E 0.0219 mu0 14.569; minKS 0.0157; trunc-edges 0.207 {'mu_bottom': 0.207}; grid-edges {'mu_bottom': 0.207, 'E_bottom': 0.0}; box-edges {'E_low': 0.175}; age-ceiling 0.042
   pr_all: age  16.48 +- 0.33 (  867 rows,  159 runs) mu 14.623 E 0.0227 mu0 14.562; minKS 0.0157; trunc-edges 0.299 {'mu_bottom': 0.299}; grid-edges {'mu_bottom': 0.299, 'E_bottom': 0.0}; box-edges {'E_low': 0.143}; age-ceiling 0.048
   pr_Ecl: age  16.38 +- 0.37 (  867 rows,  159 runs) mu 14.614 E 0.0131 mu0 14.579; minKS 0.0157; trunc-edges 0.483 {'mu_bottom': 0.483}; grid-edges {'mu_bottom': 0.483, 'E_bottom': 0.021}; box-edges {'E_low': 0.644}; age-ceiling 0.044
   pr_pcl: age  16.46 +- 0.34 (  867 rows,  159 runs) mu 14.625 E 0.0223 mu0 14.565; minKS 0.0157; trunc-edges 0.269 {'mu_bottom': 0.269}; grid-edges {'mu_bottom': 0.269, 'E_bottom': 0.0}; box-edges {'E_low': 0.158}; age-ceiling 0.045
== M55_W: ying8_W14v7/fits/M55_refined; rows 1913628 -> 1913628 below age limits; cut 0.0260; production file posterior_strict: {'age': 15.474428238680632, 'sd': 1.1996398969877018, 'runs': 452, 'rows': 4501}
   prod  : age  15.47 +- 1.20 ( 4501 rows,  452 runs) mu 13.850 E 0.0876 mu0 13.615; minKS 0.0141; trunc-edges 0.329 {'mu_bottom': 0.255, 'mu_top': 0.008, 'E_bottom': 0.107}; grid-edges {'mu_bottom': 0.255, 'mu_top': 0.008, 'E_bottom': 0.107}; box-edges {'mu0_high': 0.07}; age-ceiling 0.023 | REPRODUCES
   box   : age  15.69 +- 0.88 ( 4148 rows,  423 runs) mu 13.837 E 0.0874 mu0 13.603; minKS 0.0141; trunc-edges 0.337 {'mu_bottom': 0.271, 'E_bottom': 0.11}; grid-edges {'mu_bottom': 0.271, 'E_bottom': 0.11}; box-edges {'mu0_high': 0.01}; age-ceiling 0.024
   prior : age  16.05 +- 0.70 ( 4501 rows,  452 runs) mu 13.834 E 0.0955 mu0 13.578; minKS 0.0141; trunc-edges 0.219 {'mu_bottom': 0.214, 'mu_top': 0.0, 'E_bottom': 0.013}; grid-edges {'mu_bottom': 0.214, 'mu_top': 0.0, 'E_bottom': 0.013}; box-edges {'mu0_high': 0.0}; age-ceiling 0.038
   pr_noL: age  16.00 +- 0.74 ( 4501 rows,  452 runs) mu 13.838 E 0.0953 mu0 13.582; minKS 0.0141; trunc-edges 0.191 {'mu_bottom': 0.184, 'mu_top': 0.0, 'E_bottom': 0.014}; grid-edges {'mu_bottom': 0.184, 'mu_top': 0.0, 'E_bottom': 0.014}; box-edges {'mu0_high': 0.001}; age-ceiling 0.035
   pr_all: age  16.09 +- 0.67 ( 4501 rows,  452 runs) mu 13.831 E 0.0958 mu0 13.574; minKS 0.0141; trunc-edges 0.246 {'mu_bottom': 0.242, 'mu_top': 0.0, 'E_bottom': 0.012}; grid-edges {'mu_bottom': 0.242, 'mu_top': 0.0, 'E_bottom': 0.012}; box-edges {'mu0_high': 0.0}; age-ceiling 0.042
   pr_Ecl: age  15.95 +- 0.70 ( 4501 rows,  452 runs) mu 13.825 E 0.0901 mu0 13.583; minKS 0.0141; trunc-edges 0.362 {'mu_bottom': 0.339, 'mu_top': 0.0, 'E_bottom': 0.058}; grid-edges {'mu_bottom': 0.339, 'mu_top': 0.0, 'E_bottom': 0.058}; box-edges {'mu0_high': 0.0}; age-ceiling 0.032
   pr_pcl: age  16.06 +- 0.69 ( 4501 rows,  452 runs) mu 13.836 E 0.0955 mu0 13.580; minKS 0.0141; trunc-edges 0.208 {'mu_bottom': 0.202, 'mu_top': 0.0, 'E_bottom': 0.014}; grid-edges {'mu_bottom': 0.202, 'mu_top': 0.0, 'E_bottom': 0.014}; box-edges {'mu0_high': 0.0}; age-ceiling 0.039
== NGC4147_W: ying8_W14v7/fits/NGC4147_refined; rows 1717662 -> 1717662 below age limits; cut 0.0314; production file posterior_strict: {'age': 13.893825155186269, 'sd': 1.5928222934537009, 'runs': 554, 'rows': 7839}
   prod  : age  13.89 +- 1.59 ( 7839 rows,  554 runs) mu 16.392 E 0.0080 mu0 16.371; minKS 0.0126; trunc-edges 0.154 {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_top': 0.006}; grid-edges {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_bottom': 0.152, 'E_top': 0.006}; box-edges {}; age-ceiling 0.015 | REPRODUCES
   box   : age  13.89 +- 1.59 ( 7839 rows,  554 runs) mu 16.392 E 0.0080 mu0 16.371; minKS 0.0126; trunc-edges 0.154 {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_top': 0.006}; grid-edges {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_bottom': 0.152, 'E_top': 0.006}; box-edges {}; age-ceiling 0.015
   prior : age  14.52 +- 1.46 ( 7839 rows,  554 runs) mu 16.360 E 0.0112 mu0 16.330; minKS 0.0130; trunc-edges 0.034 {'mu_bottom': 0.002, 'mu_top': 0.026, 'E_top': 0.008}; grid-edges {'mu_bottom': 0.002, 'mu_top': 0.026, 'E_bottom': 0.065, 'E_top': 0.008}; box-edges {}; age-ceiling 0.020
   pr_noL: age  14.14 +- 1.45 ( 7839 rows,  554 runs) mu 16.382 E 0.0118 mu0 16.350; minKS 0.0128; trunc-edges 0.057 {'mu_bottom': 0.001, 'mu_top': 0.048, 'E_top': 0.01}; grid-edges {'mu_bottom': 0.001, 'mu_top': 0.048, 'E_bottom': 0.059, 'E_top': 0.01}; box-edges {}; age-ceiling 0.013
   pr_all: age  14.88 +- 1.42 ( 7839 rows,  554 runs) mu 16.339 E 0.0106 mu0 16.311; minKS 0.0135; trunc-edges 0.022 {'mu_bottom': 0.003, 'mu_top': 0.013, 'E_top': 0.007}; grid-edges {'mu_bottom': 0.003, 'mu_top': 0.013, 'E_bottom': 0.07, 'E_top': 0.007}; box-edges {}; age-ceiling 0.029
   pr_Ecl: age  14.71 +- 1.39 ( 7839 rows,  554 runs) mu 16.346 E 0.0081 mu0 16.324; minKS 0.0130; trunc-edges 0.023 {'mu_bottom': 0.002, 'mu_top': 0.017, 'E_top': 0.005}; grid-edges {'mu_bottom': 0.002, 'mu_top': 0.017, 'E_bottom': 0.143, 'E_top': 0.005}; box-edges {}; age-ceiling 0.021
   pr_pcl: age  14.54 +- 1.45 ( 7839 rows,  554 runs) mu 16.360 E 0.0111 mu0 16.331; minKS 0.0126; trunc-edges 0.051 {'mu_bottom': 0.003, 'mu_top': 0.042, 'E_top': 0.008}; grid-edges {'mu_bottom': 0.003, 'mu_top': 0.042, 'E_bottom': 0.068, 'E_top': 0.008}; box-edges {}; age-ceiling 0.020
== NGC4147_yingiso: ying8_W14v7/fits/NGC4147_yingiso_refined; rows 793604 -> 793604 below age limits; cut 0.0315; production file posterior_strict: {'age': 12.54990460502951, 'sd': 0.7851330497242511, 'runs': 323, 'rows': 2451}
   prod  : age  12.55 +- 0.79 ( 2451 rows,  323 runs) mu 16.469 E 0.0100 mu0 16.442; minKS 0.0095; trunc-edges 0.425 {'mu_top': 0.423, 'E_top': 0.008}; grid-edges {'mu_top': 0.423, 'E_bottom': 0.107, 'E_top': 0.008}; box-edges {}; age-ceiling 0.000 | REPRODUCES
   box   : age  12.55 +- 0.79 ( 2451 rows,  323 runs) mu 16.469 E 0.0100 mu0 16.442; minKS 0.0095; trunc-edges 0.425 {'mu_top': 0.423, 'E_top': 0.008}; grid-edges {'mu_top': 0.423, 'E_bottom': 0.107, 'E_top': 0.008}; box-edges {}; age-ceiling 0.000
   prior : age  12.90 +- 0.89 ( 2451 rows,  323 runs) mu 16.440 E 0.0142 mu0 16.402; minKS 0.0110; trunc-edges 0.153 {'mu_top': 0.145, 'E_top': 0.017}; grid-edges {'mu_top': 0.145, 'E_bottom': 0.035, 'E_top': 0.017}; box-edges {}; age-ceiling 0.000
   pr_noL: age  12.76 +- 0.83 ( 2451 rows,  323 runs) mu 16.451 E 0.0146 mu0 16.412; minKS 0.0110; trunc-edges 0.194 {'mu_top': 0.187, 'E_top': 0.017}; grid-edges {'mu_top': 0.187, 'E_bottom': 0.031, 'E_top': 0.017}; box-edges {}; age-ceiling 0.000
   pr_all: age  13.07 +- 0.96 ( 2451 rows,  323 runs) mu 16.428 E 0.0137 mu0 16.391; minKS 0.0110; trunc-edges 0.108 {'mu_top': 0.1, 'E_top': 0.015}; grid-edges {'mu_top': 0.1, 'E_bottom': 0.041, 'E_top': 0.015}; box-edges {}; age-ceiling 0.000
   pr_Ecl: age  13.07 +- 0.96 ( 2451 rows,  323 runs) mu 16.426 E 0.0111 mu0 16.396; minKS 0.0110; trunc-edges 0.112 {'mu_top': 0.106, 'E_top': 0.013}; grid-edges {'mu_top': 0.106, 'E_bottom': 0.094, 'E_top': 0.013}; box-edges {}; age-ceiling 0.000
   pr_pcl: age  12.93 +- 0.90 ( 2451 rows,  323 runs) mu 16.445 E 0.0143 mu0 16.406; minKS 0.0095; trunc-edges 0.262 {'mu_top': 0.257, 'E_top': 0.017}; grid-edges {'mu_top': 0.257, 'E_bottom': 0.036, 'E_top': 0.017}; box-edges {}; age-ceiling 0.000
== NGC5053_W: ying8_W14v7/fits/NGC5053_refined; rows 1824694 -> 1824694 below age limits; cut 0.0450; production file posterior_strict: {'age': 13.271985168686504, 'sd': 1.680395633718328, 'runs': 549, 'rows': 4495}
   prod  : age  13.27 +- 1.68 ( 4495 rows,  549 runs) mu 16.258 E 0.0069 mu0 16.240; minKS 0.0276; trunc-edges 0.158 {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_top': 0.007}; grid-edges {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_bottom': 0.173, 'E_top': 0.007}; box-edges {}; age-ceiling 0.003 | REPRODUCES
   box   : age  13.27 +- 1.68 ( 4495 rows,  549 runs) mu 16.258 E 0.0069 mu0 16.240; minKS 0.0276; trunc-edges 0.158 {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_top': 0.007}; grid-edges {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_bottom': 0.173, 'E_top': 0.007}; box-edges {}; age-ceiling 0.003
   prior : age  14.14 +- 1.55 ( 4495 rows,  549 runs) mu 16.199 E 0.0068 mu0 16.180; minKS 0.0276; trunc-edges 0.086 {'mu_bottom': 0.068, 'mu_top': 0.015, 'E_top': 0.003}; grid-edges {'mu_bottom': 0.068, 'mu_top': 0.015, 'E_bottom': 0.124, 'E_top': 0.003}; box-edges {}; age-ceiling 0.006
   pr_noL: age  13.43 +- 1.59 ( 4495 rows,  549 runs) mu 16.243 E 0.0081 mu0 16.222; minKS 0.0276; trunc-edges 0.080 {'mu_bottom': 0.033, 'mu_top': 0.044, 'E_top': 0.004}; grid-edges {'mu_bottom': 0.033, 'mu_top': 0.044, 'E_bottom': 0.102, 'E_top': 0.004}; box-edges {}; age-ceiling 0.003
   pr_all: age  14.68 +- 1.36 ( 4495 rows,  549 runs) mu 16.166 E 0.0059 mu0 16.150; minKS 0.0276; trunc-edges 0.125 {'mu_bottom': 0.119, 'mu_top': 0.004, 'E_top': 0.001}; grid-edges {'mu_bottom': 0.119, 'mu_top': 0.004, 'E_bottom': 0.137, 'E_top': 0.001}; box-edges {}; age-ceiling 0.009
   pr_Ecl: age  14.28 +- 1.49 ( 4495 rows,  549 runs) mu 16.189 E 0.0055 mu0 16.175; minKS 0.0276; trunc-edges 0.093 {'mu_bottom': 0.079, 'mu_top': 0.012, 'E_top': 0.003}; grid-edges {'mu_bottom': 0.079, 'mu_top': 0.012, 'E_bottom': 0.195, 'E_top': 0.003}; box-edges {}; age-ceiling 0.006
   pr_pcl: age  14.15 +- 1.54 ( 4495 rows,  549 runs) mu 16.199 E 0.0067 mu0 16.181; minKS 0.0276; trunc-edges 0.100 {'mu_bottom': 0.076, 'mu_top': 0.022, 'E_top': 0.003}; grid-edges {'mu_bottom': 0.076, 'mu_top': 0.022, 'E_bottom': 0.132, 'E_top': 0.003}; box-edges {}; age-ceiling 0.006
== NGC5466_W: ying8_W14v7/fits/NGC5466_refined; rows 1788602 -> 1788602 below age limits; cut 0.0356; production file posterior_strict: {'age': 11.355472167118744, 'sd': 0.8296340554836437, 'runs': 222, 'rows': 2137}
   prod  : age  11.36 +- 0.83 ( 2137 rows,  222 runs) mu 16.165 E 0.0130 mu0 16.130; minKS 0.0189; trunc-edges 0.141 {'mu_bottom': 0.008, 'mu_top': 0.113, 'E_top': 0.028}; grid-edges {'mu_bottom': 0.008, 'mu_top': 0.113, 'E_bottom': 0.069, 'E_top': 0.028}; box-edges {'mu0_high': 0.049}; age-ceiling 0.000 | REPRODUCES
   box   : age  11.37 +- 0.83 ( 2118 rows,  219 runs) mu 16.164 E 0.0132 mu0 16.129; minKS 0.0189; trunc-edges 0.122 {'mu_bottom': 0.008, 'mu_top': 0.094, 'E_top': 0.028}; grid-edges {'mu_bottom': 0.008, 'mu_top': 0.094, 'E_bottom': 0.065, 'E_top': 0.028}; box-edges {'mu0_high': 0.033}; age-ceiling 0.000
   prior : age  11.93 +- 0.96 ( 2137 rows,  222 runs) mu 16.099 E 0.0125 mu0 16.066; minKS 0.0194; trunc-edges 0.041 {'mu_bottom': 0.023, 'mu_top': 0.009, 'E_top': 0.01}; grid-edges {'mu_bottom': 0.023, 'mu_top': 0.009, 'E_bottom': 0.04, 'E_top': 0.01}; box-edges {'mu0_high': 0.001}; age-ceiling 0.000
   pr_noL: age  11.66 +- 0.80 ( 2137 rows,  222 runs) mu 16.128 E 0.0135 mu0 16.092; minKS 0.0189; trunc-edges 0.040 {'mu_bottom': 0.007, 'mu_top': 0.022, 'E_top': 0.013}; grid-edges {'mu_bottom': 0.007, 'mu_top': 0.022, 'E_bottom': 0.032, 'E_top': 0.013}; box-edges {'mu0_high': 0.003}; age-ceiling 0.000
   pr_all: age  12.26 +- 1.15 ( 2137 rows,  222 runs) mu 16.069 E 0.0114 mu0 16.038; minKS 0.0198; trunc-edges 0.068 {'mu_bottom': 0.058, 'mu_top': 0.003, 'E_top': 0.007}; grid-edges {'mu_bottom': 0.058, 'mu_top': 0.003, 'E_bottom': 0.051, 'E_top': 0.007}; box-edges {'mu0_high': 0.0}; age-ceiling 0.000
   pr_Ecl: age  12.00 +- 1.02 ( 2137 rows,  222 runs) mu 16.094 E 0.0114 mu0 16.063; minKS 0.0194; trunc-edges 0.054 {'mu_bottom': 0.031, 'mu_top': 0.009, 'E_top': 0.015}; grid-edges {'mu_bottom': 0.031, 'mu_top': 0.009, 'E_bottom': 0.077, 'E_top': 0.015}; box-edges {'mu0_high': 0.001}; age-ceiling 0.000
   pr_pcl: age  11.95 +- 0.96 ( 2137 rows,  222 runs) mu 16.101 E 0.0125 mu0 16.068; minKS 0.0189; trunc-edges 0.051 {'mu_bottom': 0.027, 'mu_top': 0.015, 'E_top': 0.011}; grid-edges {'mu_bottom': 0.027, 'mu_top': 0.015, 'E_bottom': 0.043, 'E_top': 0.011}; box-edges {'mu0_high': 0.002}; age-ceiling 0.000
== NGC6362_W: ying8_W14v7/fits/NGC6362_refined; rows 1855048 -> 1855048 below age limits; cut 0.0255; production file posterior_strict: {'age': 12.46962037043495, 'sd': 1.309323632367316, 'runs': 716, 'rows': 19828}
   prod  : age  12.47 +- 1.31 (19828 rows,  716 runs) mu 14.641 E 0.0713 mu0 14.450; minKS 0.0131; trunc-edges 0.095 {'mu_bottom': 0.003, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012}; grid-edges {'mu_bottom': 0.003, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012}; box-edges {'mu0_low': 0.006, 'mu0_high': 0.003}; age-ceiling 0.000 | REPRODUCES
   box   : age  12.47 +- 1.30 (19756 rows,  711 runs) mu 14.641 E 0.0713 mu0 14.450; minKS 0.0131; trunc-edges 0.094 {'mu_bottom': 0.002, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012}; grid-edges {'mu_bottom': 0.002, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012}; box-edges {'mu0_low': 0.005, 'mu0_high': 0.003}; age-ceiling 0.000
   prior : age  12.35 +- 0.88 (19828 rows,  716 runs) mu 14.647 E 0.0719 mu0 14.454; minKS 0.0131; trunc-edges 0.013 {'mu_bottom': 0.0, 'mu_top': 0.006, 'E_bottom': 0.006, 'E_top': 0.001}; grid-edges {'mu_bottom': 0.0, 'mu_top': 0.006, 'E_bottom': 0.006, 'E_top': 0.001}; box-edges {'mu0_low': 0.0, 'mu0_high': 0.0}; age-ceiling 0.000
   pr_noL: age  12.14 +- 0.87 (19828 rows,  716 runs) mu 14.664 E 0.0724 mu0 14.470; minKS 0.0131; trunc-edges 0.019 {'mu_bottom': 0.0, 'mu_top': 0.013, 'E_bottom': 0.006, 'E_top': 0.001}; grid-edges {'mu_bottom': 0.0, 'mu_top': 0.013, 'E_bottom': 0.006, 'E_top': 0.001}; box-edges {'mu0_low': 0.0, 'mu0_high': 0.0}; age-ceiling 0.000
   pr_all: age  12.55 +- 0.89 (19828 rows,  716 runs) mu 14.630 E 0.0714 mu0 14.439; minKS 0.0131; trunc-edges 0.010 {'mu_bottom': 0.0, 'mu_top': 0.003, 'E_bottom': 0.007, 'E_top': 0.001}; grid-edges {'mu_bottom': 0.0, 'mu_top': 0.003, 'E_bottom': 0.007, 'E_top': 0.001}; box-edges {'mu0_low': 0.0, 'mu0_high': 0.0}; age-ceiling 0.000
   pr_Ecl: age  12.33 +- 0.93 (19828 rows,  716 runs) mu 14.650 E 0.0726 mu0 14.455; minKS 0.0131; trunc-edges 0.039 {'mu_bottom': 0.0, 'mu_top': 0.011, 'E_bottom': 0.02, 'E_top': 0.008}; grid-edges {'mu_bottom': 0.0, 'mu_top': 0.011, 'E_bottom': 0.02, 'E_top': 0.008}; box-edges {'mu0_low': 0.0, 'mu0_high': 0.0}; age-ceiling 0.000
   pr_pcl: age  12.34 +- 0.87 (19828 rows,  716 runs) mu 14.646 E 0.0720 mu0 14.454; minKS 0.0131; trunc-edges 0.017 {'mu_bottom': 0.0, 'mu_top': 0.01, 'E_bottom': 0.007, 'E_top': 0.001}; grid-edges {'mu_bottom': 0.0, 'mu_top': 0.01, 'E_bottom': 0.007, 'E_top': 0.001}; box-edges {'mu0_low': 0.0, 'mu0_high': 0.0}; age-ceiling 0.000
```

NGC 6791 (`S1_scripts/ngc6791_box.py` -> `ngc6791_box.out`; unchanged by F1: no Lengen ladder, no Cerny/Kaluzny/BV21 inputs):
```
paper run grid in file: DM 13.23 13.5 E 0.1 0.2
   production (whole grid): age 8.370 +- 0.701 (9272 rows, 3404 sets) DM 13.297 E 0.178 mu0_code 12.809; grid edges {'DM_bottom': 0.11947795627536914, 'DM_top': 0.005396179560045672, 'E_bottom': 0.02587410911440292, 'E_top': 0.30230190789989786}; box edges {'mu0_low': 0.8026675256726898, 'mu0_high': 0.0}
   new box  intersect grid: age 7.640 +- 0.617 (3446 rows, 1704 sets) DM 13.354 E 0.147 mu0_code 12.951; grid edges {'DM_bottom': 0.06347867270568065, 'DM_top': 0.024521428419670033, 'E_bottom': 0.1175776505417461, 'E_top': 0.10934327927013693}; box edges {'mu0_low': 0.10124208972168977, 'mu0_high': 0.0}
   Gaussian prior (grid): age 7.246 +- 0.563 (9272 rows, 3404 sets) DM 13.401 E 0.140 mu0_code 13.017; grid edges {'DM_bottom': 0.01242540220682627, 'DM_top': 0.05588811272399124, 'E_bottom': 0.044662838401287826, 'E_top': 0.0017029170103432345}; box edges {'mu0_low': 0.0112044149085893, 'mu0_high': 0.0}
```

## 3. Coverage of the new boxes by the existing grids, and the grid additions (Slurm runs: the user's decision; nothing submitted)

Coverage = area fraction of the +-3 sigma parallelogram (and of its +-2 sigma core) inside the existing refined grid, and the Gaussian prior's mass inside it (Monte Carlo, `make_boxes.py`). Additions are given as `setup.json` entries (`[start, stop, step]`, np.arange semantics as in the existing files; dm step 0.01; E at the fit's stage-1 step, refined later in 0.001 steps), for the 3-sigma flat box and for a +-4 sigma grid (needed for the prior). The grids stay rectangles (the pipeline has no sheared grid), so part of each new rectangle lies outside the parallelogram.

| fit | existing grid mu606 / E68 | cover box 3s | cover core 2s | prior mass in grid | 3-sigma: dm_grid / ebv_grid | new cells (3 sigma) | +-4 sigma: dm_grid / ebv_grid | cells per age old -> 3s / 4s |
|---|---|---|---|---|---|---|---|---|
| M15_DSEP4 | 15.30-15.60 / 0.000-0.120 | 0.48 | 0.70 | 0.81 | `[15.07, 15.715, 0.01]` / `[0.0, 0.1425, 0.005]` | dm 15.07-15.29 x E 0.000-0.140; dm 15.61-15.71 x E 0.000-0.140; dm 15.30-15.60 x E 0.125-0.140 | `[14.96, 15.815, 0.01]` / `[0.0, 0.1525, 0.005]` | 775 -> 1885 / 2666 |
| M15_W | 15.15-15.60 / 0.000-0.120 | 0.71 | 0.89 | 0.94 | `[15.07, 15.715, 0.01]` / `[0.0, 0.145, 0.01]` | dm 15.07-15.14 x E 0.000-0.140; dm 15.61-15.71 x E 0.000-0.140; dm 15.15-15.60 x E 0.130-0.140 | `[14.96, 15.815, 0.01]` / `[0.0, 0.155, 0.01]` | 598 -> 975 / 1376 |
| M15_yingiso | 15.30-15.60 / 0.000-0.120 | 0.48 | 0.70 | 0.81 | `[15.07, 15.715, 0.01]` / `[0.0, 0.1425, 0.005]` | dm 15.07-15.29 x E 0.000-0.140; dm 15.61-15.71 x E 0.000-0.140; dm 15.30-15.60 x E 0.125-0.140 | `[14.96, 15.815, 0.01]` / `[0.0, 0.1525, 0.005]` | 775 -> 1885 / 2666 |
| 47Tuc_DSEP4 | 13.15-13.55 / 0.000-0.050 | 0.75 | 0.93 | 0.96 | `[13.11, 13.595, 0.01]` / `[0.0, 0.0725, 0.005]` | dm 13.11-13.14 x E 0.000-0.070; dm 13.56-13.59 x E 0.000-0.070; dm 13.15-13.55 x E 0.055-0.070 | `[13.06, 13.685, 0.01]` / `[0.0, 0.0825, 0.005]` | 451 -> 735 / 1071 |
| 47Tuc_W | 13.15-13.55 / 0.000-0.050 | 0.75 | 0.93 | 0.96 | `[13.11, 13.595, 0.01]` / `[0.0, 0.0725, 0.005]` | dm 13.11-13.14 x E 0.000-0.070; dm 13.56-13.59 x E 0.000-0.070; dm 13.15-13.55 x E 0.055-0.070 | `[13.06, 13.685, 0.01]` / `[0.0, 0.0825, 0.005]` | 451 -> 735 / 1071 |
| M30_W | 14.60-14.90 / 0.000-0.100 | 0.59 | 0.83 | 0.89 | `[14.38, 15.085, 0.01]` / `[0.0, 0.105, 0.01]` | dm 14.38-14.59 x E 0.000-0.100; dm 14.91-15.08 x E 0.000-0.100 | `[14.26, 15.195, 0.01]` / `[0.0, 0.105, 0.01]` | 341 -> 781 / 1034 |
| M55_W | 13.80-14.10 / 0.080-0.150 | 0.50 | 0.68 | 0.73 | `[13.53, 14.185, 0.01]` / `[0.07, 0.175, 0.01]` | dm 13.53-13.79 x E 0.070-0.170; dm 14.11-14.18 x E 0.070-0.170; dm 13.80-14.10 x E 0.070-0.070; dm 13.80-14.10 x E 0.160-0.170 | `[13.42, 14.295, 0.01]` / `[0.06, 0.185, 0.01]` | 248 -> 726 / 1144 |
| NGC4147_W | 16.20-16.50 / 0.000-0.030 | 0.35 | 0.60 | 0.70 | `[16.06, 16.685, 0.01]` / `[0.0, 0.065, 0.01]` | dm 16.06-16.19 x E 0.000-0.060; dm 16.51-16.68 x E 0.000-0.060; dm 16.20-16.50 x E 0.040-0.060 | `[15.99, 16.785, 0.01]` / `[0.0, 0.075, 0.01]` | 124 -> 441 / 640 |
| NGC4147_yingiso | 16.20-16.50 / 0.000-0.030 | 0.35 | 0.60 | 0.70 | `[16.06, 16.685, 0.01]` / `[0.0, 0.065, 0.01]` | dm 16.06-16.19 x E 0.000-0.060; dm 16.51-16.68 x E 0.000-0.060; dm 16.20-16.50 x E 0.040-0.060 | `[15.99, 16.785, 0.01]` / `[0.0, 0.075, 0.01]` | 124 -> 441 / 640 |
| NGC5053_W | 16.10-16.40 / 0.000-0.030 | 0.30 | 0.54 | 0.66 | `[15.82, 16.575, 0.01]` / `[0.0, 0.055, 0.01]` | dm 15.82-16.09 x E 0.000-0.050; dm 16.41-16.57 x E 0.000-0.050; dm 16.10-16.40 x E 0.040-0.050 | `[15.71, 16.715, 0.01]` / `[0.0, 0.065, 0.01]` | 124 -> 456 / 707 |
| NGC5466_W | 15.95-16.25 / 0.000-0.030 | 0.32 | 0.47 | 0.58 | `[15.65, 16.375, 0.01]` / `[0.0, 0.055, 0.01]` | dm 15.65-15.94 x E 0.000-0.050; dm 16.26-16.37 x E 0.000-0.050; dm 15.95-16.25 x E 0.040-0.050 | `[15.56, 16.495, 0.01]` / `[0.0, 0.065, 0.01]` | 124 -> 438 / 658 |
| NGC6362_W | 14.40-14.80 / 0.050-0.100 | 0.63 | 0.96 | 0.95 | `[14.36, 14.955, 0.01]` / `[0.03, 0.115, 0.01]` | dm 14.36-14.39 x E 0.030-0.110; dm 14.81-14.95 x E 0.030-0.110; dm 14.40-14.80 x E 0.030-0.040; dm 14.40-14.80 x E 0.110-0.110 | `[14.26, 15.055, 0.01]` / `[0.02, 0.125, 0.01]` | 246 -> 540 / 880 |

## 4. Per cluster: centre, sigma, box, prior, preview

Preview columns: age mean +- sd (weighted (run, age) rows), runs with weight, weighted mean mu606 / E68 / implied mu0, weight on existing-grid edges that cut into the new box (truncation), weight on the new box's own edges and at the age ceiling. Flags (same rule for every row, production included): TRUNCATED = >= 2 % weight on a truncating grid edge (not a final number); age-ceiling = >= 5 % at the run's age ceiling; box-edge = >= 5 % on the new box's own edges (box rows). Rows (ii-a)/(ii-b) bracket the prior with the two distance ladders (one common systematic for all clusters).

### M15

- mu0 = **15.119 +- 0.072** (m_all 15.082, m_noL 15.156; sf 0.028, sys 0.05, half-split 0.037, R term 0.0101, zp 0.02; literature-only sd 0.068). E(B-V) = **0.095 +- 0.010** (L report sd 0.010; SF11 0.094, Harris 0.10, VdB24 0.101, DB2000 FIR 0.11 x 0.86 (L7 B2/D)) -> E68 = **0.1007 +- 0.0123** (DR term 0.005); mu606 centre 15.389 +- 0.079.
- Box: implied mu0 14.904-15.335, E68 0.0637-0.1377; grid rectangle mu606 15.07-15.71, E68 0.060-0.140; +-4 sigma 14.96-15.81 / 0.050-0.150. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 15.3-15.6, E 0.08-0.15.
- Prior: N(mu606 - 2.68 E68; 15.119, 0.072) x N(E68; 0.1007, 0.0123), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| M15_DSEP4 | (iii) production (yingbox E>=0.08) REPRODUCES file | 14.21 +- 0.18 | 12 | 15.552 / 0.0929 / 15.304 | 0.057 {'mu_top': 0.057} | {'mu0_high': 0.12}; ceiling 0.000 | TRUNCATED |
| M15_DSEP4 | (i) new box x grid | 14.14 +- 0.19 | 25 | 15.530 / 0.0830 / 15.308 | 0.029 {'mu_top': 0.029} | {'mu0_high': 0.161}; ceiling 0.000 | TRUNCATED box-edge |
| M15_DSEP4 | (ii) Gaussian prior | 14.19 +- 0.18 | 43 | 15.544 / 0.0949 / 15.289 | 0.022 {'mu_top': 0.022} | {'mu0_high': 0.033, 'E_low': 0.009}; ceiling 0.000 | TRUNCATED |
| M15_DSEP4 | (ii-a) prior centred on m_noL 15.156 | 14.19 +- 0.18 | 43 | 15.546 / 0.0945 / 15.293 | 0.029 {'mu_top': 0.029} | {'mu0_high': 0.043, 'E_low': 0.008}; ceiling 0.000 | TRUNCATED |
| M15_DSEP4 | (ii-b) prior centred on m_all 15.082 | 14.18 +- 0.17 | 43 | 15.542 / 0.0954 / 15.287 | 0.017 {'mu_top': 0.017} | {'mu0_high': 0.024, 'E_low': 0.01}; ceiling 0.000 |  |
| M15_DSEP4 | (ii-c) prior, sd(E68) (+) 0.02 colour term | 13.92 +- 0.41 | 43 | 15.502 / 0.0800 / 15.288 | 0.011 {'mu_top': 0.011} | {'mu0_high': 0.042, 'E_low': 0.295}; ceiling 0.000 |  |
| M15_DSEP4 | (ii-d) production cell x prior | 14.19 +- 0.18 | 43 | 15.545 / 0.0950 / 15.290 | 0.022 {'mu_top': 0.022} | {'mu0_high': 0.032, 'E_low': 0.009}; ceiling 0.000 | TRUNCATED |
| M15_W | (iii) production (yingbox mu>=15.3, E>=0.08) REPRODUCES file | 15.83 +- 0.14 | 5 | 15.319 / 0.0820 / 15.099 | 0.000  | -; ceiling 0.264 | age-ceiling |
| M15_W | (i) new box x grid | 15.70 +- 0.24 | 82 | 15.285 / 0.0688 / 15.101 | 0.000  | {'E_low': 0.17}; ceiling 0.163 | age-ceiling box-edge |
| M15_W | (ii) Gaussian prior | 15.71 +- 0.25 | 571 | 15.296 / 0.0717 / 15.103 | 0.000  | {'E_low': 0.148}; ceiling 0.184 | age-ceiling |
| M15_W | (ii-a) prior centred on m_noL 15.156 | 15.70 +- 0.25 | 571 | 15.301 / 0.0717 / 15.108 | 0.000  | {'E_low': 0.145}; ceiling 0.179 | age-ceiling |
| M15_W | (ii-b) prior centred on m_all 15.082 | 15.72 +- 0.24 | 571 | 15.290 / 0.0717 / 15.098 | 0.000  | {'E_low': 0.153}; ceiling 0.190 | age-ceiling |
| M15_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 15.66 +- 0.32 | 571 | 15.261 / 0.0579 / 15.106 | 0.002 {'mu_bottom': 0.002} | {'E_low': 0.691}; ceiling 0.175 | age-ceiling |
| M15_W | (ii-d) production cell x prior | 15.71 +- 0.25 | 571 | 15.295 / 0.0717 / 15.103 | 0.000  | {'E_low': 0.149}; ceiling 0.183 | age-ceiling |
| M15_yingiso | (iii) production (whole grid) REPRODUCES file | 12.57 +- 0.78 | 175 | 15.472 / 0.0726 / 15.277 | 0.065 {'mu_bottom': 0.026, 'mu_top': 0.039} | {'mu0_high': 0.177, 'E_low': 0.298}; ceiling 0.000 | TRUNCATED |
| M15_yingiso | (i) new box x grid | 12.36 +- 0.55 | 139 | 15.497 / 0.0814 / 15.279 | 0.019 {'mu_top': 0.019} | {'mu0_high': 0.113, 'E_low': 0.021}; ceiling 0.000 | box-edge |
| M15_yingiso | (ii) Gaussian prior | 12.50 +- 0.49 | 175 | 15.487 / 0.0873 / 15.253 | 0.008 {'mu_bottom': 0.001, 'mu_top': 0.007} | {'mu0_high': 0.019, 'E_low': 0.007}; ceiling 0.000 |  |
| M15_yingiso | (ii-a) prior centred on m_noL 15.156 | 12.41 +- 0.50 | 175 | 15.498 / 0.0880 / 15.262 | 0.013 {'mu_top': 0.013} | {'mu0_high': 0.036, 'E_low': 0.005}; ceiling 0.000 |  |
| M15_yingiso | (ii-b) prior centred on m_all 15.082 | 12.58 +- 0.49 | 175 | 15.476 / 0.0864 / 15.245 | 0.005 {'mu_bottom': 0.001, 'mu_top': 0.004} | {'mu0_high': 0.009, 'E_low': 0.011}; ceiling 0.000 |  |
| M15_yingiso | (ii-c) prior, sd(E68) (+) 0.02 colour term | 12.83 +- 0.65 | 175 | 15.442 / 0.0769 / 15.236 | 0.032 {'mu_bottom': 0.029, 'mu_top': 0.003} | {'mu0_high': 0.011, 'E_low': 0.186}; ceiling 0.000 | TRUNCATED |
| M15_yingiso | (ii-d) production cell x prior | 12.51 +- 0.49 | 175 | 15.491 / 0.0873 / 15.257 | 0.015 {'mu_bottom': 0.001, 'mu_top': 0.014} | {'mu0_high': 0.026, 'E_low': 0.008}; ceiling 0.000 |  |

### 47Tuc

- mu0 = **13.263 +- 0.051** (m_all 13.260, m_noL 13.266; sf 0.023, sys 0.04, half-split 0.003, R term 0.0030, zp 0.02; literature-only sd 0.046). E(B-V) = **0.028 +- 0.010** (L report sd 0.007; SF11 0.028, SFD x 0.86-0.88 0.028, Gratton2003 spectroscopic 0.024, Na D 0.020, Harris 0.04 (L8 5e)) -> E68 = **0.0297 +- 0.0118** (DR term 0.005); mu606 centre 13.343 +- 0.060.
- Box: implied mu0 13.111-13.415, E68 0.0000-0.0650; grid rectangle mu606 13.11-13.59, E68 0.000-0.070; +-4 sigma 13.06-13.68 / 0.000-0.080. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 13.15-13.45, E 0.0-0.05.
- Prior: N(mu606 - 2.68 E68; 13.263, 0.051) x N(E68; 0.0297, 0.0118), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| 47Tuc_DSEP4 | (iii) production (D17 mu<=13.45) REPRODUCES file | 11.72 +- 0.66 | 17 | 13.390 / 0.0202 / 13.335 | 0.000  | -; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (i) new box x grid | 11.23 +- 0.84 | 29 | 13.431 / 0.0285 / 13.355 | 0.030 {'E_top': 0.03} | {'mu0_high': 0.07}; ceiling 0.000 | TRUNCATED box-edge |
| 47Tuc_DSEP4 | (ii) Gaussian prior | 11.64 +- 0.70 | 30 | 13.399 / 0.0244 / 13.334 | 0.002 {'E_top': 0.002} | {'mu0_high': 0.003}; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (ii-a) prior centred on m_noL 13.266 | 11.62 +- 0.70 | 30 | 13.401 / 0.0246 / 13.335 | 0.002 {'E_top': 0.002} | {'mu0_high': 0.003}; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (ii-b) prior centred on m_all 13.260 | 11.67 +- 0.70 | 30 | 13.398 / 0.0242 / 13.333 | 0.002 {'E_top': 0.002} | {'mu0_high': 0.003}; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (ii-c) prior, sd(E68) (+) 0.02 colour term | 11.85 +- 0.76 | 30 | 13.382 / 0.0206 / 13.327 | 0.004 {'E_top': 0.004} | {'mu0_high': 0.003}; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (ii-d) production cell x prior | 11.65 +- 0.70 | 30 | 13.399 / 0.0243 / 13.334 | 0.002 {'E_top': 0.002} | {'mu0_high': 0.005}; ceiling 0.000 |  |
| 47Tuc_W | (iii) production (D17 mu<=13.45) REPRODUCES file | 11.87 +- 0.61 | 36 | 13.383 / 0.0244 / 13.318 | 0.000  | -; ceiling 0.000 |  |
| 47Tuc_W | (i) new box x grid | 11.64 +- 0.73 | 42 | 13.403 / 0.0282 / 13.328 | 0.016 {'E_top': 0.016} | -; ceiling 0.000 |  |
| 47Tuc_W | (ii) Gaussian prior | 11.88 +- 0.55 | 42 | 13.383 / 0.0259 / 13.314 | 0.002 {'E_top': 0.002} | -; ceiling 0.000 |  |
| 47Tuc_W | (ii-a) prior centred on m_noL 13.266 | 11.87 +- 0.55 | 42 | 13.384 / 0.0261 / 13.315 | 0.002 {'E_top': 0.002} | -; ceiling 0.000 |  |
| 47Tuc_W | (ii-b) prior centred on m_all 13.260 | 11.90 +- 0.55 | 42 | 13.382 / 0.0257 / 13.313 | 0.002 {'E_top': 0.002} | -; ceiling 0.000 |  |
| 47Tuc_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 11.99 +- 0.63 | 42 | 13.373 / 0.0239 / 13.309 | 0.004 {'E_top': 0.004} | -; ceiling 0.000 |  |
| 47Tuc_W | (ii-d) production cell x prior | 11.90 +- 0.55 | 42 | 13.384 / 0.0258 / 13.315 | 0.002 {'E_top': 0.002} | -; ceiling 0.000 |  |

### M30

- mu0 = **14.601 +- 0.085** (m_all 14.548, m_noL 14.653; sf 0.040, sys 0.05, half-split 0.052, R term 0.0048, zp 0.02; literature-only sd 0.083). E(B-V) = **0.045 +- 0.010** (L report sd 0.010; SF11 0.044, SFD 0.051, DB2000 0.05, Sandquist1999 0.052, Cerny2020 0.04 (L4 B2/D)) -> E68 = **0.0477 +- 0.0112** (DR term 0.003); mu606 centre 14.728 +- 0.090.
- Box: implied mu0 14.345-14.856, E68 0.0142-0.0812; grid rectangle mu606 14.38-15.08, E68 0.010-0.085; +-4 sigma 14.26-15.19 / 0.000-0.095. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 14.6-14.9, E 0.0-0.1.
- Prior: N(mu606 - 2.68 E68; 14.601, 0.085) x N(E68; 0.0477, 0.0112), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| M30_W | (iii) production (whole grid) REPRODUCES file | 16.36 +- 0.39 | 159 | 14.610 / 0.0100 / 14.583 | 0.587 {'mu_bottom': 0.587} | {'E_low': 0.79}; ceiling 0.044 | TRUNCATED |
| M30_W | (i) new box x grid | 16.43 +- 0.36 | 68 | 14.620 / 0.0194 / 14.568 | 0.322 {'mu_bottom': 0.322} | {'E_low': 0.166}; ceiling 0.046 | TRUNCATED box-edge |
| M30_W | (ii) Gaussian prior | 16.46 +- 0.34 | 159 | 14.625 / 0.0223 / 14.566 | 0.256 {'mu_bottom': 0.256} | {'E_low': 0.159}; ceiling 0.045 | TRUNCATED |
| M30_W | (ii-a) prior centred on m_noL 14.653 | 16.44 +- 0.35 | 159 | 14.628 / 0.0219 / 14.569 | 0.207 {'mu_bottom': 0.207} | {'E_low': 0.175}; ceiling 0.042 | TRUNCATED |
| M30_W | (ii-b) prior centred on m_all 14.548 | 16.48 +- 0.33 | 159 | 14.623 / 0.0227 / 14.562 | 0.299 {'mu_bottom': 0.299} | {'E_low': 0.143}; ceiling 0.048 | TRUNCATED |
| M30_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 16.38 +- 0.37 | 159 | 14.614 / 0.0131 / 14.579 | 0.483 {'mu_bottom': 0.483} | {'E_low': 0.644}; ceiling 0.044 | TRUNCATED |
| M30_W | (ii-d) production cell x prior | 16.46 +- 0.34 | 159 | 14.625 / 0.0223 / 14.565 | 0.269 {'mu_bottom': 0.269} | {'E_low': 0.158}; ceiling 0.045 | TRUNCATED |

### M55

- mu0 = **13.531 +- 0.071** (m_all 13.509, m_noL 13.553; sf 0.038, sys 0.05, half-split 0.022, R term 0.0120, zp 0.02; literature-only sd 0.067). E(B-V) = **0.113 +- 0.012** (L report sd 0.012; SF11 0.117, Alves2014 NIR 0.097, Olech1999 RRab 0.11, Richter1999 Stromgren 0.11, Cerny2020 0.12 (L3 B3)) -> E68 = **0.1198 +- 0.0136** (DR term 0.002); mu606 centre 13.852 +- 0.079.
- Box: implied mu0 13.319-13.742, E68 0.0788-0.1607; grid rectangle mu606 13.53-14.18, E68 0.075-0.165; +-4 sigma 13.42-14.29 / 0.065-0.175. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 13.8-14.1, E 0.08-0.15.
- Prior: N(mu606 - 2.68 E68; 13.531, 0.071) x N(E68; 0.1198, 0.0136), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| M55_W | (iii) production (whole grid) REPRODUCES file | 15.47 +- 1.20 | 452 | 13.850 / 0.0876 / 13.615 | 0.329 {'mu_bottom': 0.255, 'mu_top': 0.008, 'E_bottom': 0.107} | {'mu0_high': 0.07}; ceiling 0.023 | TRUNCATED |
| M55_W | (i) new box x grid | 15.69 +- 0.88 | 423 | 13.837 / 0.0874 / 13.603 | 0.337 {'mu_bottom': 0.271, 'E_bottom': 0.11} | {'mu0_high': 0.01}; ceiling 0.024 | TRUNCATED |
| M55_W | (ii) Gaussian prior | 16.05 +- 0.70 | 452 | 13.834 / 0.0955 / 13.578 | 0.219 {'mu_bottom': 0.214, 'E_bottom': 0.013} | -; ceiling 0.038 | TRUNCATED |
| M55_W | (ii-a) prior centred on m_noL 13.553 | 16.00 +- 0.74 | 452 | 13.838 / 0.0953 / 13.582 | 0.191 {'mu_bottom': 0.184, 'E_bottom': 0.014} | {'mu0_high': 0.001}; ceiling 0.035 | TRUNCATED |
| M55_W | (ii-b) prior centred on m_all 13.509 | 16.09 +- 0.67 | 452 | 13.831 / 0.0958 / 13.574 | 0.246 {'mu_bottom': 0.242, 'E_bottom': 0.012} | -; ceiling 0.042 | TRUNCATED |
| M55_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 15.95 +- 0.70 | 452 | 13.825 / 0.0901 / 13.583 | 0.362 {'mu_bottom': 0.339, 'E_bottom': 0.058} | -; ceiling 0.032 | TRUNCATED |
| M55_W | (ii-d) production cell x prior | 16.06 +- 0.69 | 452 | 13.836 / 0.0955 / 13.580 | 0.208 {'mu_bottom': 0.202, 'E_bottom': 0.014} | -; ceiling 0.039 | TRUNCATED |

### NGC4147

- mu0 = **16.292 +- 0.075** (m_all 16.265, m_noL 16.319; sf 0.044, sys 0.05, half-split 0.027, R term 0.0022, zp 0.02; literature-only sd 0.072). E(B-V) = **0.021 +- 0.010** (L report sd 0.005; SF11 0.022 (ACS field), SFD 0.026, VdB24 0.024, Harris 0.02 (L1 B4)) -> E68 = **0.0223 +- 0.0118** (DR term 0.005); mu606 centre 16.351 +- 0.081.
- Box: implied mu0 16.067-16.516, E68 0.0000-0.0575; grid rectangle mu606 16.06-16.68, E68 0.000-0.060; +-4 sigma 15.99-16.78 / 0.000-0.070. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 16.2-16.5, E 0.0-0.03.
- Prior: N(mu606 - 2.68 E68; 16.292, 0.075) x N(E68; 0.0223, 0.0118), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC4147_W | (iii) production (whole grid) REPRODUCES file | 13.89 +- 1.59 | 554 | 16.392 / 0.0080 / 16.371 | 0.154 {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_top': 0.006} | -; ceiling 0.015 | TRUNCATED |
| NGC4147_W | (i) new box x grid | 13.89 +- 1.59 | 554 | 16.392 / 0.0080 / 16.371 | 0.154 {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_top': 0.006} | -; ceiling 0.015 | TRUNCATED |
| NGC4147_W | (ii) Gaussian prior | 14.52 +- 1.46 | 554 | 16.360 / 0.0112 / 16.330 | 0.034 {'mu_bottom': 0.002, 'mu_top': 0.026, 'E_top': 0.008} | -; ceiling 0.020 | TRUNCATED |
| NGC4147_W | (ii-a) prior centred on m_noL 16.319 | 14.14 +- 1.45 | 554 | 16.382 / 0.0118 / 16.350 | 0.057 {'mu_bottom': 0.001, 'mu_top': 0.048, 'E_top': 0.01} | -; ceiling 0.013 | TRUNCATED |
| NGC4147_W | (ii-b) prior centred on m_all 16.265 | 14.88 +- 1.42 | 554 | 16.339 / 0.0106 / 16.311 | 0.022 {'mu_bottom': 0.003, 'mu_top': 0.013, 'E_top': 0.007} | -; ceiling 0.029 | TRUNCATED |
| NGC4147_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 14.71 +- 1.39 | 554 | 16.346 / 0.0081 / 16.324 | 0.023 {'mu_bottom': 0.002, 'mu_top': 0.017, 'E_top': 0.005} | -; ceiling 0.021 | TRUNCATED |
| NGC4147_W | (ii-d) production cell x prior | 14.54 +- 1.45 | 554 | 16.360 / 0.0111 / 16.331 | 0.051 {'mu_bottom': 0.003, 'mu_top': 0.042, 'E_top': 0.008} | -; ceiling 0.020 | TRUNCATED |
| NGC4147_yingiso | (iii) production (whole grid) REPRODUCES file | 12.55 +- 0.79 | 323 | 16.469 / 0.0100 / 16.442 | 0.425 {'mu_top': 0.423, 'E_top': 0.008} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (i) new box x grid | 12.55 +- 0.79 | 323 | 16.469 / 0.0100 / 16.442 | 0.425 {'mu_top': 0.423, 'E_top': 0.008} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii) Gaussian prior | 12.90 +- 0.89 | 323 | 16.440 / 0.0142 / 16.402 | 0.153 {'mu_top': 0.145, 'E_top': 0.017} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii-a) prior centred on m_noL 16.319 | 12.76 +- 0.83 | 323 | 16.451 / 0.0146 / 16.412 | 0.194 {'mu_top': 0.187, 'E_top': 0.017} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii-b) prior centred on m_all 16.265 | 13.07 +- 0.96 | 323 | 16.428 / 0.0137 / 16.391 | 0.108 {'mu_top': 0.1, 'E_top': 0.015} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii-c) prior, sd(E68) (+) 0.02 colour term | 13.07 +- 0.96 | 323 | 16.426 / 0.0111 / 16.396 | 0.112 {'mu_top': 0.106, 'E_top': 0.013} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii-d) production cell x prior | 12.93 +- 0.90 | 323 | 16.445 / 0.0143 / 16.406 | 0.262 {'mu_top': 0.257, 'E_top': 0.017} | -; ceiling 0.000 | TRUNCATED |

### NGC5053

- mu0 = **16.131 +- 0.103** (m_all 16.068, m_noL 16.195; sf 0.060, sys 0.05, half-split 0.064, R term 0.0016, zp 0.02; literature-only sd 0.101). E(B-V) = **0.015 +- 0.010** (L report sd 0.004; SF11 0.0149 (ACS field), Harris 0.01, VdB24 0.016, Nemec 0.018 (L5 sect. 4)) -> E68 = **0.0159 +- 0.0108** (DR term 0.002); mu606 centre 16.174 +- 0.107.
- Box: implied mu0 15.823-16.440, E68 0.0000-0.0483; grid rectangle mu606 15.82-16.57, E68 0.000-0.050; +-4 sigma 15.71-16.71 / 0.000-0.060. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 16.1-16.4, E 0.0-0.03.
- Prior: N(mu606 - 2.68 E68; 16.131, 0.103) x N(E68; 0.0159, 0.0108), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC5053_W | (iii) production (whole grid) REPRODUCES file | 13.27 +- 1.68 | 549 | 16.258 / 0.0069 / 16.240 | 0.158 {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_top': 0.007} | -; ceiling 0.003 | TRUNCATED |
| NGC5053_W | (i) new box x grid | 13.27 +- 1.68 | 549 | 16.258 / 0.0069 / 16.240 | 0.158 {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_top': 0.007} | -; ceiling 0.003 | TRUNCATED |
| NGC5053_W | (ii) Gaussian prior | 14.14 +- 1.55 | 549 | 16.199 / 0.0068 / 16.180 | 0.086 {'mu_bottom': 0.068, 'mu_top': 0.015, 'E_top': 0.003} | -; ceiling 0.006 | TRUNCATED |
| NGC5053_W | (ii-a) prior centred on m_noL 16.195 | 13.43 +- 1.59 | 549 | 16.243 / 0.0081 / 16.222 | 0.080 {'mu_bottom': 0.033, 'mu_top': 0.044, 'E_top': 0.004} | -; ceiling 0.003 | TRUNCATED |
| NGC5053_W | (ii-b) prior centred on m_all 16.068 | 14.68 +- 1.36 | 549 | 16.166 / 0.0059 / 16.150 | 0.125 {'mu_bottom': 0.119, 'mu_top': 0.004, 'E_top': 0.001} | -; ceiling 0.009 | TRUNCATED |
| NGC5053_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 14.28 +- 1.49 | 549 | 16.189 / 0.0055 / 16.175 | 0.093 {'mu_bottom': 0.079, 'mu_top': 0.012, 'E_top': 0.003} | -; ceiling 0.006 | TRUNCATED |
| NGC5053_W | (ii-d) production cell x prior | 14.15 +- 1.54 | 549 | 16.199 / 0.0067 / 16.181 | 0.100 {'mu_bottom': 0.076, 'mu_top': 0.022, 'E_top': 0.003} | -; ceiling 0.006 | TRUNCATED |

### NGC5466

- mu0 = **15.945 +- 0.096** (m_all 15.883, m_noL 16.008; sf 0.049, sys 0.05, half-split 0.062, R term 0.0016, zp 0.02; literature-only sd 0.094). E(B-V) = **0.015 +- 0.010** (L report sd 0.005; SF11 0.0149 (ACS field), VdB24 0.016, SFD 0.017-0.02, Planck 0.02, Lallement 0.01 (L6 sect. 4)) -> E68 = **0.0159 +- 0.0108** (DR term 0.002); mu606 centre 15.988 +- 0.100.
- Box: implied mu0 15.658-16.233, E68 0.0000-0.0483; grid rectangle mu606 15.65-16.37, E68 0.000-0.050; +-4 sigma 15.56-16.49 / 0.000-0.060. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 15.95-16.25, E 0.0-0.03.
- Prior: N(mu606 - 2.68 E68; 15.945, 0.096) x N(E68; 0.0159, 0.0108), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC5466_W | (iii) production (whole grid) REPRODUCES file | 11.36 +- 0.83 | 222 | 16.165 / 0.0130 / 16.130 | 0.141 {'mu_bottom': 0.008, 'mu_top': 0.113, 'E_top': 0.028} | {'mu0_high': 0.049}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (i) new box x grid | 11.37 +- 0.83 | 219 | 16.164 / 0.0132 / 16.129 | 0.122 {'mu_bottom': 0.008, 'mu_top': 0.094, 'E_top': 0.028} | {'mu0_high': 0.033}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii) Gaussian prior | 11.93 +- 0.96 | 222 | 16.099 / 0.0125 / 16.066 | 0.041 {'mu_bottom': 0.023, 'mu_top': 0.009, 'E_top': 0.01} | {'mu0_high': 0.001}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii-a) prior centred on m_noL 16.008 | 11.66 +- 0.80 | 222 | 16.128 / 0.0135 / 16.092 | 0.040 {'mu_bottom': 0.007, 'mu_top': 0.022, 'E_top': 0.013} | {'mu0_high': 0.003}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii-b) prior centred on m_all 15.883 | 12.26 +- 1.15 | 222 | 16.069 / 0.0114 / 16.038 | 0.068 {'mu_bottom': 0.058, 'mu_top': 0.003, 'E_top': 0.007} | -; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 12.00 +- 1.02 | 222 | 16.094 / 0.0114 / 16.063 | 0.054 {'mu_bottom': 0.031, 'mu_top': 0.009, 'E_top': 0.015} | {'mu0_high': 0.001}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii-d) production cell x prior | 11.95 +- 0.96 | 222 | 16.101 / 0.0125 / 16.068 | 0.051 {'mu_bottom': 0.027, 'mu_top': 0.015, 'E_top': 0.011} | {'mu0_high': 0.002}; ceiling 0.000 | TRUNCATED |

### NGC6362

- mu0 = **14.461 +- 0.067** (m_all 14.436, m_noL 14.487; sf 0.030, sys 0.05, half-split 0.026, R term 0.0072, zp 0.02; literature-only sd 0.064). E(B-V) = **0.068 +- 0.010** (L report sd 0.010; SF11 0.064, AF2018 RRab 0.063, KW2001 0.073, Olech2001 0.080, VdB24 maps 0.069 (L2 B4)) -> E68 = **0.0721 +- 0.0111** (DR term 0.002); mu606 centre 14.655 +- 0.074.
- Box: implied mu0 14.259-14.664, E68 0.0387-0.1055; grid rectangle mu606 14.36-14.95, E68 0.035-0.110; +-4 sigma 14.26-15.05 / 0.025-0.120. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 14.4-14.8, E 0.05-0.1.
- Prior: N(mu606 - 2.68 E68; 14.461, 0.067) x N(E68; 0.0721, 0.0111), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC6362_W | (iii) production (whole grid) REPRODUCES file | 12.47 +- 1.31 | 716 | 14.641 / 0.0713 / 14.450 | 0.095 {'mu_bottom': 0.003, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012} | {'mu0_low': 0.006, 'mu0_high': 0.003}; ceiling 0.000 | TRUNCATED |
| NGC6362_W | (i) new box x grid | 12.47 +- 1.30 | 711 | 14.641 / 0.0713 / 14.450 | 0.094 {'mu_bottom': 0.002, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012} | {'mu0_low': 0.005, 'mu0_high': 0.003}; ceiling 0.000 | TRUNCATED |
| NGC6362_W | (ii) Gaussian prior | 12.35 +- 0.88 | 716 | 14.647 / 0.0719 / 14.454 | 0.013 {'mu_top': 0.006, 'E_bottom': 0.006, 'E_top': 0.001} | -; ceiling 0.000 |  |
| NGC6362_W | (ii-a) prior centred on m_noL 14.487 | 12.14 +- 0.87 | 716 | 14.664 / 0.0724 / 14.470 | 0.019 {'mu_top': 0.013, 'E_bottom': 0.006, 'E_top': 0.001} | -; ceiling 0.000 |  |
| NGC6362_W | (ii-b) prior centred on m_all 14.436 | 12.55 +- 0.89 | 716 | 14.630 / 0.0714 / 14.439 | 0.010 {'mu_top': 0.003, 'E_bottom': 0.007, 'E_top': 0.001} | -; ceiling 0.000 |  |
| NGC6362_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 12.33 +- 0.93 | 716 | 14.650 / 0.0726 / 14.455 | 0.039 {'mu_top': 0.011, 'E_bottom': 0.02, 'E_top': 0.008} | -; ceiling 0.000 | TRUNCATED |
| NGC6362_W | (ii-d) production cell x prior | 12.34 +- 0.87 | 716 | 14.646 / 0.0720 / 14.454 | 0.017 {'mu_top': 0.01, 'E_bottom': 0.007, 'E_top': 0.001} | -; ceiling 0.000 |  |

### NGC 6791 (own convention; `S1_scripts/ngc6791_box.py` -> `ngc6791_box.out`, `ngc6791_box.json`)

- Literature (L9_NGC6791 Part A5, joint isochrone-independent fit of EB (m-M)_V 13.51 +- 0.06 (Brogaard 2011/2012),
  Gaia DR3 parallax mu0 13.14 +- 0.10, Kepler asteroseismology, and E(B-V) from SFD x 0.88, Bayestar19, spectroscopic Teff,
  Stromgren, Na D): mu0 = 13.086 +- 0.07, nominal E(B-V) = 0.147 +- 0.020 (L9 inflated; rule floor 10 % = 0.015 not binding).
  No Lengen-type ladder (open cluster); sys 0.05 Gaia-ZP/EB-Teff (L9 A5).
- Pipeline units (A3 F10, L0 `gaia_ngc6791`): DM = apparent G modulus, E_code = E(BP-RP)/1.339, code A_G = 2.740 E_code.
  E_code per nominal E(B-V) = 0.99 +- 0.036 (1.30/1.339 = 0.971 for CCM89/O94/CV18/F19, 1.355/1.339 = 1.012 for F99; L0):
  **E_code = 0.145 +- 0.023** (incl. 4 % law/coefficient and differential reddening rms 0.01 (Brogaard 2012 map, L9 B4)).
  Implied code-scale true modulus mu0_code = DM - 2.740 E_code = **13.08 +- 0.074** (L9 D: 13.085 CCM-like / 13.052 F99;
  sd = 0.051 formal (+) 0.05 sys (+) 0.14 x E_code for the A_G/E_code uncertainty (+) 0.005 Gaia G zero point).
  DM_G centre = **13.477** (+- 0.097 marginal).
- Box (+-3 sigma): mu0_code 12.857-13.303, E_code 0.0767-0.2133;
  rectangle **DM_G 13.06-13.89, E_code 0.075-0.215**;
  +-4 sigma DM_G 12.93-14.03, E_code 0.050-0.240.
- Existing grid (`scmd_noco_pipeline/scmd_grid_red_dist_chaboyer_g_err_3err_test_noco.py` l.1053-1054 via audit F33):
  np.arange(13.23, 13.51, 0.01) x np.arange(0.10, 0.21, 0.01), 308 cells per age. Coverage: box 0.35,
  2-sigma core 0.57, prior mass 0.57.
- Grid additions (in the stage scripts, not setup.json): 3 sigma `np.arange(13.06, 13.895, 0.01) x np.arange(0.07, 0.225, 0.01)` (1344 cells per age, 4.4x);
  +-4 sigma `np.arange(12.93, 14.035, 0.01) x np.arange(0.05, 0.245, 0.01)` (2220 cells per age, 7.2x). L9 proposed 13.05-13.75 x 0.05-0.30 (1846 cells);
  the rule gives a slightly wider DM and narrower E range. Keep the mock (13.28, 0.20) inside the grid if the mock test is rerun
  (it is: both rectangles contain it); apply no prior to the mock.
- Preview on the paper's real-data run (OG isochrones, fehm300 BCs; `scmd_ngc6791_real/OG_paper/filtered_ks_scmd.csv`,
  compare_real.py weighting):
  | variant | age (Gyr) | sets | DM / E / mu0_code | grid-edge weight | new-box edge weight | flag |
  |---|---|---|---|---|---|---|
  | production (whole grid) | 8.37 +- 0.70 (= comparison_real.txt 8.370 +- 0.701) | 3404 | 13.297 / 0.178 / 12.809 | {'DM_bottom': 0.119, 'DM_top': 0.005, 'E_bottom': 0.026, 'E_top': 0.302} | {'mu0_low': 0.803} | 80 % of the weight is at or below the new box's mu0 floor |
  | new box x grid | 7.64 +- 0.62 | 1704 | 13.354 / 0.147 / 12.951 | {'DM_bottom': 0.063, 'DM_top': 0.025, 'E_bottom': 0.118, 'E_top': 0.109} | {'mu0_low': 0.101} | TRUNCATED, box-edge |
  | Gaussian prior | 7.25 +- 0.56 | 3404 | 13.401 / 0.140 / 13.017 | {'DM_bottom': 0.012, 'DM_top': 0.056, 'E_bottom': 0.045, 'E_top': 0.002} | {'mu0_low': 0.011} | TRUNCATED |
  The paper fit sits at mu0_code 12.81, 0.27 mag (3.6 sigma) nearer than the literature; imposing the literature box/prior on that
  run makes it 0.7-1.1 Gyr younger (7.2-7.6 Gyr). This is not a result: the run uses the MIST [Fe/H] = -3 BCs (audit F34; L9 D shows
  that the BC offset dG +0.150, d(BP-RP) -0.050 reproduces the 0.25-mag distance offset), the grid truncates it, and the real-data
  New/W14feh legs (`scmd_ngc6791_real/noco`, `W14feh`) have no results yet. Fix the BCs first; then the fit should move to the
  literature point by itself and the box only needs to contain it.


## 5. What the previews show (existing grids; inference marked as such)

* = truncated by the existing grid (>= 2 % weight on a grid edge that cuts into the new box; not a final number);
‡ = >= 5 % at the age ceiling. Same flags for production. 'ladder range' = prior age with the centre at m_noL .. m_all.

| fit | production | (i) new box | (ii) prior | ladder range (m_noL .. m_all) | prior - production | truncation of (ii) |
|---|---|---|---|---|---|---|
| M15_DSEP4 | 14.21 +- 0.18* (12) | 14.14 +- 0.19* (25) | **14.19 +- 0.18*** (43) | 14.19 .. 14.18 | -0.02 | 2.2 % at mu top |
| M15_W | 15.83 +- 0.14‡ (5) | 15.70 +- 0.24‡ (82) | **15.71 +- 0.25‡** (571) | 15.70 .. 15.72 | -0.12 | none; 18 % at the age ceiling |
| M15_yingiso | 12.57 +- 0.78* (175) | 12.36 +- 0.55 (139) | **12.50 +- 0.49** (175) | 12.41 .. 12.58 | -0.08 | 0.7 % at mu top |
| 47Tuc_DSEP4 | 11.72 +- 0.66 (17) | 11.23 +- 0.84* (29) | **11.64 +- 0.70** (30) | 11.62 .. 11.67 | -0.08 | none |
| 47Tuc_W | 11.87 +- 0.61 (36) | 11.64 +- 0.73 (42) | **11.88 +- 0.55** (42) | 11.87 .. 11.90 | +0.01 | none |
| M30_W | 16.36 +- 0.39* (159) | 16.43 +- 0.36* (68) | **16.46 +- 0.34*** (159) | 16.44 .. 16.48 | +0.11 | 25.6 % at mu bottom |
| M55_W | 15.47 +- 1.20* (452) | 15.69 +- 0.88* (423) | **16.05 +- 0.70*** (452) | 16.00 .. 16.09 | +0.58 | 21.4 % at mu bottom, 1.3 % at E bottom |
| NGC4147_W | 13.89 +- 1.59* (554) | 13.89 +- 1.59* (554) | **14.52 +- 1.46*** (554) | 14.14 .. 14.88 | +0.62 | 2.6 % at mu top, 0.8 % at E top |
| NGC4147_yingiso | 12.55 +- 0.79* (323) | 12.55 +- 0.79* (323) | **12.90 +- 0.89*** (323) | 12.76 .. 13.07 | +0.35 | 14.5 % at mu top, 1.7 % at E top |
| NGC5053_W | 13.27 +- 1.68* (549) | 13.27 +- 1.68* (549) | **14.14 +- 1.55*** (549) | 13.43 .. 14.68 | +0.87 | 6.8 % at mu bottom, 1.5 % at mu top |
| NGC5466_W | 11.36 +- 0.83* (222) | 11.37 +- 0.83* (219) | **11.93 +- 0.96*** (222) | 11.66 .. 12.26 | +0.58 | 2.3 % at mu bottom, 0.9 % at mu top, 1.0 % at E top |
| NGC6362_W | 12.47 +- 1.31* (716) | 12.47 +- 1.30* (711) | **12.35 +- 0.88** (716) | 12.14 .. 12.55 | -0.12 | 0.6 % at mu top, 0.6 % at E bottom |
| NGC 6791 (paper real run) | 8.37 +- 0.70* | 7.64 +- 0.62* | 7.25 +- 0.56* | (no ladder) | -1.12 | yes (BC problem first, sect. 4) |

- All 12 GC production posteriors are reproduced exactly (age mean, sd, rows, runs) by `preview.py`; NGC 6791 reproduces
  comparison_real.txt (8.370 +- 0.701, 9272 rows, 3404 sets).
- **The F1 fixes (exact Lengen inputs, consistent reddening moves, BV21-subdwarf sigma) move the adopted-centre prior ages
  by <= 0.06 Gyr** (NGC 5053 +0.06, NGC 6362 -0.05, all others <= 0.02).
- **The +-3 sigma flat boxes are wider than the old (Ying Table 4) boxes in mu606 for every cluster** (old 0.30-0.40 mag;
  new rectangles 0.48-0.75 mag), because the literature distances carry 0.05-0.10 mag total uncertainty and the box is
  +-3 sigma in implied mu0 plus the E68 shear. Inside the existing grids they cut little: for NGC 4147 and 5053 the new box
  contains the whole grid (age = production), for NGC 5466 and 6362 it removes < 2 % of the weight. Where they do cut
  (M15, 47 Tuc, M30, M55) they cut on E68 (and for 47 Tuc remove the D17 cut). A flat box this wide does not constrain the
  age along the KS valley; it only stops the fit leaving the literature range.
- **The Gaussian prior is what moves the ages**: +0.35 to +0.87 Gyr for NGC 4147 (both sets), 5053, 5466 and M55 (their W
  posteriors sit on the long-distance side: implied mu0 16.37/16.44 vs 16.29, 16.24 vs 16.13, 16.13 vs 15.95; M55 goes older
  because the prior raises E68 at fixed mu, as L3 found), ~0 for NGC 6362, 47 Tuc and M15, and it shrinks the sds of the
  broad posteriors (NGC 6362 1.31 -> 0.88, M55 1.20 -> 0.70).
- **The ladder choice is as large as the prior shift itself for the small-N clusters**: NGC 5053 13.43 .. 14.68 (1.26 Gyr),
  NGC 4147 W 14.14 .. 14.88, NGC 5466 11.66 .. 12.26, NGC 6362 12.14 .. 12.55, NGC 4147 Ying-iso 12.76 .. 13.07; <= 0.17 Gyr for
  M15, 47 Tuc, M30, M55. This is one common systematic (all clusters move together).
- **Still truncated by the existing grids** (not final numbers): NGC 4147 (both; mu top), NGC 5053 and 5466 (mu bottom:
  the true ages are older still, by the valley slope), M30 and M55 W (mu bottom; ~4 % already at the age ceiling),
  M15 DSEP4 (mu top, small), NGC 6791. Untruncated: NGC 6362, 47 Tuc (both), M15 W (but 18 % at the 16 Gyr ceiling), M15 Ying iso.
- **Isochrone failures stay failures**: M15 W puts 15 % of the prior-weighted posterior at or below the box's E68 floor
  (0.064; it wants ~0.03) and 18 % at the 16 Gyr ceiling; M30 W 16 % at/below its E68 floor 0.014; M15 DSEP4 sits at the box's
  high-mu0 edge (implied mu0 15.29 vs 15.12 +- 0.07, +2.4 sigma). The prior cannot rescue these (audit F12); it only stops the
  box from being what sets their ages.
- 47 Tuc: the literature prior gives the same ages as the D17 cut (11.64 / 11.88 vs 11.72 / 11.87): the D17 cut was doing,
  crudely, what the prior does. With the D17 cut removed and only the flat box, both go 0.2-0.5 Gyr younger (as the
  whole-grid fits in audit F06), with weight on the box's high-mu0 edge.
- **Cell selection does not matter**: taking the production cell per (run, age) and then multiplying by the prior gives the
  same ages within 0.03 Gyr as choosing the cell by KS-density x prior (variant ii-d in sect. 4).
- **An extra 0.02 isochrone-colour term on the E68 prior** (E68 also absorbs colour zero-point errors of the isochrones)
  changes the ages by <= 0.21 Gyr, except M15 DSEP4 (-0.27) and M15 Ying-iso (+0.33) (variant ii-c). A sensitivity check,
  not the default.
- Our L-report-to-rule changes matter little for the ages (inference from the L reports' own reweightings): L2's 12.40 +- 0.90
  for NGC 6362 vs ours 12.35 +- 0.88; L5's 14.44 (mu0 prior only, centre 16.15, sd 0.08) vs ours 14.14 (centre 16.13, sd 0.10,
  plus E68 prior); L6's 11.80 vs 11.93; L3's 15.80 vs 16.05.

## 6. Recommendation for production

**Use the Gaussian prior (implied mu0 x E68, as in section 1) multiplied into the null-KDE weights, inside a grid that
covers at least +-4 sigma of it** (the `prior4s` dm_grid / ebv_grid of section 3); report the flat +-3 sigma box only as a
sensitivity check, and report the m_noL / m_all ladder bracket with every age as a common systematic. Reasons:
1. The KS valley runs along age-distance (-10 to -19 Gyr/mag; audit F05/F12, L5/L6), and along it the KS barely changes
   (e.g. NGC 6362 min KS 0.0131 in the box, at BV21 and at Ying's distance, F05). So for the small-N clusters whatever
   constrains mu sets the age. A flat box gives a 3-sigma distance the same weight as the literature centre: the age then
   follows the KS weight wherever it drifts inside a 0.5-0.75 mag wide box (or piles on an edge), and it is the box width,
   not the literature, that bounds it. The prior transfers the literature distance and its uncertainty into the age
   (expected sd(age) ~ slope x sd(mu0) ~ 15 x 0.07-0.10 ~ 1.0-1.5 Gyr for the small-N clusters, which is what the
   untruncated previews show).
2. With a +-4 sigma grid the prior mass outside the grid is < 1e-4 per axis, so no posterior can pile on a grid edge, and
   edge-weight diagnostics become meaningful again; with the existing grids 7 of 12 GC prior previews are still truncated.
3. The prior in (implied mu0, E68) respects the mu606-E68 correlation through E(B-V): it penalises E68 drifting to 0 or to
   the model's preferred colour offset (M15/M30 W) without double-counting reddening in the distance.
4. Boxes must not be tuned to the fits: the rule uses only isochrone-independent inputs, one formula for every cluster, and
   keeps all isochrone fits (Ying's included) as cross-checks.
Practical points: (a) in the posterior, choose the best cell per (run, age) by the product KS-density x prior (as done
here). This is a change to the production rule, but it does not matter: the production cell then x prior agrees within
0.03 Gyr (sect. 5); (b) stage-2 refinement keeps 12 cells per age near the stage-1
minima, so cells near the literature centre may never be scored (L3/L4: M55/M30 E68 ~0.05-0.12 regions sparse): with a
prior, keep the stage-1 E step at 0.01 over the whole +-4 sigma range and consider ranking the stage-2 keep list by the
prior-weighted KS; (c) the +-4 sigma grids cost 2.3-5.7x the current cells per age (section 3); the 3-sigma rectangles
1.6-3.7x; (d) NGC 6791: fix the BC table (F34) before any box change; then the +-4 sigma grid of section 4, no prior on the
mock.

All grid additions need new Slurm runs: that is the user's decision; nothing was submitted.

## 7. Caveats and unverified items
- The family values are transcribed from the L reports (their section numbers above); I did not re-read the original papers.
  The L reports mark which entries they verified in the original (`verified_in_original` in L*_*.json).
- The 0.05 ladder systematic, the 0.02 ACS zero point (taken from L8/Brogaard 2017 for 47 Tuc and applied to all), the
  NGC 4147 differential-reddening upper limit used as an sd, and the 0.14 A_G/E_code uncertainty for NGC 6791 are my
  choices, stated in the rule; they change sd(mu0) by <= 0.02.
- Including the Lengen mu_fit for anchor clusters (M30, M55, NGC 6362, 47 Tuc) slightly double-counts their own Gaia
  parallax, which is one input of mu_fit (weight ~3-4 % of the fitted parallax for M30, from the 2.0 vs 10.7 muas errors).
- The previews use only cells the existing runs scored (stage-2 keep-12); prior/box results in regions far from the old
  minima are sparsely sampled. Truncated previews are lower/upper limits, not final ages.
- F1: the BV21-subdwarf reddening term uses an estimated MS-fit slope (5 mag per mag of E68, CRITIC W3), not a published
  number; the Cerny slope -1.8 and the Kaluzny -3.1 E relation ignore the partial compensation through the EB Teff / HB colour
  (L3's estimate for the M55 EB: d mu0/dE ~ 0). All of these move centres by <= 0.01 mag.
- F1: mu0 and E68 are still treated as independent. Reddening-dependent families (EBs, subdwarfs) imply a modest positive
  mu0-E68 correlation; its size was not computed (CRITIC optional, not done).
- No git commit was made (CONTEXT: the driver backs up code at the end).
