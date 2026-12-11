# BOXES: literature-based distance / reddening boxes for every fit (S1_boxes, started 2026-12-10)

Agent S1_boxes. Rules: CONTEXT.md. Inputs: L0_conversions, L1-L9 reports, audit A3 and F05/F06/F12/F33.
No Slurm; login-node only. Results are appended as they are obtained.

## 1. The rule (one rule for all clusters; script `S1_scripts/make_boxes.py`, output `S1_scripts/make_boxes.out`, `S1_scripts/boxes_core.json`)

Parameters of our fits (CONTEXT, audit A3 F1/F2): mu = mu606 = apparent F606W modulus, E = E68 = E(F606W-F814W).
Coefficients (L0_conversions.json, `coefficients.acs`, own synthetic photometry, F99 R_V 3.1, read in the L0 output):
A606 = 2.84 E(B-V), E68 = 1.06 +- 0.04 E(B-V) (Johnson / SF11-true scale), R = A606/E68 = 2.68 +- 0.10, so
**mu606 = mu0 + 2.68 E68 and implied mu0 = mu606 - 2.68 E68.** (The audit's 2.885/1.025/2.815 moves centres by <= 0.005
and implied mu0 by <= 0.016, L0.)

**Centres.**
- mu0: only isochrone-independent distances (EB, Gaia parallax, Gaia/HST kinematics, subdwarf MS fitting, RR Lyrae /
  SX Phe / T2Cep with empirical zero points, empirical HB alignment to the omega Cen DEB, white dwarfs), grouped in method
  families as in the L reports (each family sigma = stat (+) its zero-point systematic, as tabulated there).
  The one unresolved scale question that affects every cluster is the Gaia-parallax-anchored Leavitt-law ladder of
  Lengen et al. 2026 (A&A 706, A87, arXiv:2509.16331; VizieR J/A+A/706/A87 tablee2 anchors / tablee3 hosts, read in
  the original by L1-L8), which is 0.15-0.19 mag shorter than BV21 globally. **Rule: m_all = weighted mean of all
  families including the Lengen value (sigma = its stat (+) 0.04 zero point, for anchors and hosts alike);
  m_noL = the same without it; mu0 = (m_all + m_noL)/2.** (Changes vs the L reports: L3/L4/L8 left the anchor Lengen
  value out and L2 merged it into an RR Lyrae input; L5-L7 used a Lengen sigma of 0.08-0.10 instead of stat (+) 0.04.
  Relative to the L reports' adopted values the centres move by -0.048 (M30), -0.031 (M55), -0.028 (M15), -0.025
  (NGC 5466), -0.012 (NGC 5053), -0.008 (NGC 4147), -0.007 (47 Tuc), -0.005 (NGC 6362).)
  BV21's mean distance (half isochrone/ZAHB fits, formal errors) and all isochrone fits (incl. Ying 2025 Table 7) are
  cross-checks only.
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

### 1a. Adopted values (all numbers from `S1_scripts/make_boxes.out`)

| cluster | m_all (chi2/nu) | m_noL (chi2/nu) | Lengen (kind) | **mu0 +- sd** | E(B-V) L-report -> adopted | **E68 +- sd** | mu606 centre | box implied mu0 | box E68 | grid rectangle (3 sigma) mu606 / E68 | +-4 sigma rectangle |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M15 | 15.086 +- 0.024 (29.7/7) | 15.158 +- 0.028 (2.8/6) | 14.875 +- 0.047 (host) | **15.122 +- 0.071** (sf 0.028, sys 0.05, half 0.036) | 0.095 +- 0.010 -> 0.095 +- 0.010 | **0.1007 +- 0.0123** | 15.392 +- 0.078 | 14.909-15.336 | 0.0637-0.1377 | 15.07-15.71 / 0.060-0.140 | 14.97-15.81 / 0.050-0.150 |
| 47Tuc | 13.260 +- 0.022 (1.3/5) | 13.266 +- 0.023 (0.5/4) | 13.192 +- 0.076 (anchor) | **13.263 +- 0.051** (sf 0.023, sys 0.04, half 0.003) | 0.028 +- 0.007 -> 0.028 +- 0.010 | **0.0297 +- 0.0118** | 13.342 +- 0.060 | 13.111-13.415 | 0.0000-0.0650 | 13.11-13.59 / 0.000-0.070 | 13.06-13.68 / 0.000-0.080 |
| M30 | 14.550 +- 0.031 (24.9/8) | 14.653 +- 0.039 (6.1/7) | 14.372 +- 0.052 (anchor) | **14.602 +- 0.084** (sf 0.039, sys 0.05, half 0.052) | 0.045 +- 0.010 -> 0.045 +- 0.010 | **0.0477 +- 0.0112** | 14.730 +- 0.090 | 14.348-14.855 | 0.0142-0.0812 | 14.38-15.08 / 0.010-0.085 | 14.27-15.19 / 0.000-0.095 |
| M55 | 13.508 +- 0.030 (4.9/6) | 13.550 +- 0.037 (1.2/5) | 13.427 +- 0.052 (anchor) | **13.529 +- 0.070** (sf 0.037, sys 0.05, half 0.021) | 0.113 +- 0.012 -> 0.113 +- 0.012 | **0.1198 +- 0.0136** | 13.850 +- 0.079 | 13.319-13.739 | 0.0788-0.1607 | 13.53-14.17 / 0.075-0.165 | 13.42-14.28 / 0.065-0.175 |
| NGC4147 | 16.265 +- 0.033 (8.3/5) | 16.318 +- 0.042 (4.3/4) | 16.185 +- 0.052 (host) | **16.292 +- 0.075** (sf 0.044, sys 0.05, half 0.027) | 0.021 +- 0.005 -> 0.021 +- 0.010 | **0.0223 +- 0.0118** | 16.351 +- 0.081 | 16.068-16.515 | 0.0000-0.0575 | 16.06-16.67 / 0.000-0.060 | 15.99-16.78 / 0.000-0.070 |
| NGC5053 | 16.075 +- 0.035 (17.3/3) | 16.200 +- 0.048 (3.2/2) | 15.940 +- 0.050 (host) | **16.138 +- 0.103** (sf 0.061, sys 0.05, half 0.063) | 0.015 +- 0.004 -> 0.015 +- 0.010 | **0.0159 +- 0.0108** | 16.180 +- 0.107 | 15.829-16.446 | 0.0000-0.0483 | 15.82-16.58 / 0.000-0.050 | 15.72-16.71 / 0.000-0.060 |
| NGC5466 | 15.897 +- 0.035 (13.2/4) | 16.013 +- 0.048 (0.9/3) | 15.770 +- 0.050 (host) | **15.955 +- 0.093** (sf 0.048, sys 0.05, half 0.058) | 0.015 +- 0.005 -> 0.015 +- 0.010 | **0.0159 +- 0.0108** | 15.997 +- 0.097 | 15.677-16.232 | 0.0000-0.0483 | 15.67-16.37 / 0.000-0.050 | 15.58-16.49 / 0.000-0.060 |
| NGC6362 | 14.431 +- 0.025 (9.7/7) | 14.480 +- 0.030 (0.9/6) | 14.317 +- 0.046 (anchor) | **14.455 +- 0.067** (sf 0.030, sys 0.05, half 0.025) | 0.068 +- 0.010 -> 0.068 +- 0.010 | **0.0721 +- 0.0111** | 14.649 +- 0.073 | 14.254-14.656 | 0.0387-0.1055 | 14.35-14.94 / 0.035-0.110 | 14.26-15.04 / 0.025-0.120 |

Family inputs (mu0, sigma), transcribed from the L reports (each value read in the original by the L agent unless that
report marks it otherwise; see the cited section):
- **M15** (L7_M15.md A8 (Lengen host tablee3 recno 53; stat 0.025 = sqrt(0.103^2-0.10^2))): Bhardwaj2021 RRL NIR 15.196 +- 0.047; Bhardwaj2021 T2Cep Ks 15.180 +- 0.057; HST kinematic (BV21) 15.080 +- 0.090; Gaia cluster parallax (VB21/CR24) 15.150 +- 0.240; Li2023 Gaia DR3 RRL 15.180 +- 0.080; Muraveva2025 RRL 15.080 +- 0.080; Cerny2020 HB/omega Cen DEB 15.110 +- 0.100; Lengen 2026 14.875 +- 0.047. E(B-V) sources: SF11 0.094, Harris 0.10, VdB24 0.101, DB2000 FIR 0.11 x 0.86 (L7 B2/D).
- **47Tuc** (L8_47Tuc.md sect. 6 composites (Lengen anchor tablee2 l.51, 1 RRab)): EBs (Thompson2020, Brogaard2017) 13.270 +- 0.045; Gaia parallax SMC-referenced (Maiz Apellaniz2021, Chen2018) 13.270 +- 0.035; kinematic (BV21, Baumgardt2019, Watkins2015) 13.260 +- 0.060; white dwarfs 13.300 +- 0.100; BV21 Gaia EDR3 subdwarfs 13.220 +- 0.080; Lengen 2026 13.192 +- 0.076. E(B-V) sources: SF11 0.028, SFD x 0.86-0.88 0.028, Gratton2003 spectroscopic 0.024, Na D 0.020, Harris 0.04 (L8 5e).
- **M30** (L4_M30.md A5 (Lengen anchor tablee2 recno 37)): Gaia parallax (VB21-0.007, CR24, G24) 14.450 +- 0.190; BV21 Gaia kinematic 14.690 +- 0.120; BV21 Gaia EDR3 subdwarfs 14.680 +- 0.080; HST-FGS/TGAS subdwarfs (Chaboyer2017, O'Malley2017) 14.790 +- 0.120; Hipparcos subdwarfs (Carretta2000, Sandquist1999) 14.750 +- 0.100; RRL Fourier + SX Phe (Kains2013) 14.555 +- 0.110; Cerny2020 HB/omega Cen DEB 14.510 +- 0.110; SkyMapper giants (Huang2019) 14.650 +- 0.130; Lengen 2026 14.372 +- 0.052. E(B-V) sources: SF11 0.044, SFD 0.051, DB2000 0.05, Sandquist1999 0.052, Cerny2020 0.04 (L4 B2/D).
- **M55** (L3_M55.md A5 (Lengen anchor tablee2 row 36)): Gaia EDR3 parallax (VB21/BV21/CR24/G23) 13.450 +- 0.110; Gaia EDR3 kinematic (BV21) 13.580 +- 0.100; EB V54 Kaluzny2014 13.580 +- 0.086; BV21 Gaia EDR3 subdwarfs 13.580 +- 0.080; VdB&D2018 Gaia DR2 subdwarfs 13.540 +- 0.080; Cerny2020 HB/omega Cen DEB 13.530 +- 0.108; Lengen 2026 13.427 +- 0.052. E(B-V) sources: SF11 0.117, Alves2014 NIR 0.097, Olech1999 RRab 0.11, Richter1999 Stromgren 0.11, Cerny2020 0.12 (L3 B3).
- **NGC4147** (L1_NGC4147.md A7): AF2018 RRc Fourier 16.400 +- 0.073; Cerny2020 HB/omega Cen DEB 16.370 +- 0.116; BV21 Gaia EDR3 subdwarfs 16.270 +- 0.080; Hernitschek2019 PS1 RRab 16.340 +- 0.120; AF2004 RRL (via BV21) 16.130 +- 0.120; Lengen 2026 16.185 +- 0.052. E(B-V) sources: SF11 0.022 (ACS field), SFD 0.026, VdB24 0.024, Harris 0.02 (L1 B4).
- **NGC5053** (L5_NGC5053.md sect. 5 (Lengen host tablee3 row 9)): RR Lyrae PL/Fourier (9 values) 16.120 +- 0.070; subdwarf MS fitting (BV21, Chaboyer17, O'Malley17) 16.310 +- 0.080; Cerny2020 HB/omega Cen DEB 16.190 +- 0.120; Lengen 2026 15.940 +- 0.050. E(B-V) sources: SF11 0.0149 (ACS field), Harris 0.01, VdB24 0.016, Nemec 0.018 (L5 sect. 4).
- **NGC5466** (L6_NGC5466.md sect. 5 (Lengen host tablee3 row 11)): RR Lyrae PL/Fourier (8 values, at E 0.015) 15.977 +- 0.070; subdwarf MS fitting (BV21, Chaboyer17, O'Malley17) 16.070 +- 0.080; Cerny2020 HB/omega Cen DEB 15.980 +- 0.120; Gaia DR3 parallax (CR24) 16.110 +- 0.390; Lengen 2026 15.770 +- 0.050. E(B-V) sources: SF11 0.0149 (ACS field), VdB24 0.016, SFD 0.017-0.02, Planck 0.02, Lallement 0.01 (L6 sect. 4).
- **NGC6362** (L2_NGC6362.md A9 (RR Lyrae at the Fourier/LMC scale, L2's '14.49 +- 0.05' variant; Lengen anchor row tablee2 l.76)): EB Kaluzny2015 14.511 +- 0.064; Gaia DR3 parallax (Cruz Reyes2024) 14.418 +- 0.170; Gaia+HST kinematic (BV21) 14.440 +- 0.100; RR Lyrae Fourier/LMC scale (AF2018, AF2024, Olech2001) 14.490 +- 0.050; Cerny2020 HB/omega Cen DEB 14.486 +- 0.108; SX Phe (AF2018) 14.512 +- 0.150; subdwarfs (BV21, O'Malley2017) 14.440 +- 0.075; Lengen 2026 14.317 +- 0.046. E(B-V) sources: SF11 0.064, AF2018 RRab 0.063, KW2001 0.073, Olech2001 0.080, VdB24 maps 0.069 (L2 B4).

## 2. Preview log (raw output as obtained; organised per cluster in section 4)

Script `S1_scripts/preview.py` (adapted copy of `audit/A3_scripts/distance_prior_test_v2.py`, copied unchanged to `S1_scripts/distance_prior_test_v2_copy.py`), frozen `posterior.weigh`. 'REPRODUCES' = age mean, sd, rows and runs equal the production posterior_summary.csv.
```
== NGC6362_W: ying8_W14v7/fits/NGC6362_refined; rows 1855048 -> 1855048 below age limits; cut 0.0255; production file posterior_strict: {'age': 12.46962037043495, 'sd': 1.309323632367316, 'runs': 716, 'rows': 19828}
   prod  : age  12.47 +- 1.31 (19828 rows,  716 runs) mu 14.641 E 0.0713 mu0 14.450; minKS 0.0131; trunc-edges 0.095 {'mu_bottom': 0.003, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012}; grid-edges {'mu_bottom': 0.003, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012}; box-edges {'mu0_low': 0.004, 'mu0_high': 0.005}; age-ceiling 0.000 | REPRODUCES
   box   : age  12.47 +- 1.30 (19761 rows,  707 runs) mu 14.641 E 0.0713 mu0 14.450; minKS 0.0131; trunc-edges 0.093 {'mu_bottom': 0.002, 'mu_top': 0.046, 'E_bottom': 0.036, 'E_top': 0.012}; grid-edges {'mu_bottom': 0.002, 'mu_top': 0.046, 'E_bottom': 0.036, 'E_top': 0.012}; box-edges {'mu0_low': 0.003, 'mu0_high': 0.005}; age-ceiling 0.000
   prior : age  12.40 +- 0.88 (19828 rows,  716 runs) mu 14.643 E 0.0718 mu0 14.450; minKS 0.0131; trunc-edges 0.012 {'mu_bottom': 0.0, 'mu_top': 0.005, 'E_bottom': 0.006, 'E_top': 0.001}; grid-edges {'mu_bottom': 0.0, 'mu_top': 0.005, 'E_bottom': 0.006, 'E_top': 0.001}; box-edges {'mu0_low': 0.0, 'mu0_high': 0.0}; age-ceiling 0.000
== M30_W: ying8_W14v7/fits/M30_refined; rows 2013487 -> 2013487 below age limits; cut 0.0228; production file posterior_strict: {'age': 16.357085798839552, 'sd': 0.393252229675475, 'runs': 159, 'rows': 867}
   prod  : age  16.36 +- 0.39 (  867 rows,  159 runs) mu 14.610 E 0.0100 mu0 14.583; minKS 0.0157; trunc-edges 0.587 {'mu_bottom': 0.587}; grid-edges {'mu_bottom': 0.587, 'E_bottom': 0.049}; box-edges {'E_low': 0.79}; age-ceiling 0.044 | REPRODUCES
   box   : age  16.43 +- 0.36 (  297 rows,   68 runs) mu 14.620 E 0.0194 mu0 14.568; minKS 0.0177; trunc-edges 0.322 {'mu_bottom': 0.322}; grid-edges {'mu_bottom': 0.322}; box-edges {'E_low': 0.166}; age-ceiling 0.046
   prior : age  16.46 +- 0.34 (  867 rows,  159 runs) mu 14.625 E 0.0223 mu0 14.566; minKS 0.0157; trunc-edges 0.250 {'mu_bottom': 0.25}; grid-edges {'mu_bottom': 0.25, 'E_bottom': 0.0}; box-edges {'E_low': 0.159}; age-ceiling 0.045
== M55_W: ying8_W14v7/fits/M55_refined; rows 1913628 -> 1913628 below age limits; cut 0.0260; production file posterior_strict: {'age': 15.474428238680632, 'sd': 1.1996398969877018, 'runs': 452, 'rows': 4501}
   prod  : age  15.47 +- 1.20 ( 4501 rows,  452 runs) mu 13.850 E 0.0876 mu0 13.615; minKS 0.0141; trunc-edges 0.329 {'mu_bottom': 0.255, 'mu_top': 0.008, 'E_bottom': 0.107}; grid-edges {'mu_bottom': 0.255, 'mu_top': 0.008, 'E_bottom': 0.107}; box-edges {'mu0_high': 0.072}; age-ceiling 0.023 | REPRODUCES
   box   : age  15.69 +- 0.87 ( 4135 rows,  423 runs) mu 13.837 E 0.0874 mu0 13.602; minKS 0.0141; trunc-edges 0.338 {'mu_bottom': 0.271, 'E_bottom': 0.11}; grid-edges {'mu_bottom': 0.271, 'E_bottom': 0.11}; box-edges {'mu0_high': 0.01}; age-ceiling 0.024
   prior : age  16.06 +- 0.69 ( 4501 rows,  452 runs) mu 13.834 E 0.0955 mu0 13.578; minKS 0.0141; trunc-edges 0.223 {'mu_bottom': 0.218, 'mu_top': 0.0, 'E_bottom': 0.013}; grid-edges {'mu_bottom': 0.218, 'mu_top': 0.0, 'E_bottom': 0.013}; box-edges {'mu0_high': 0.0}; age-ceiling 0.039
```

NGC 6791 (`S1_scripts/ngc6791_box.py` -> `ngc6791_box.out`), paper real-data run, compare_real.py weighting:
```
paper run grid in file: DM 13.23 13.5 E 0.1 0.2
   production (whole grid): age 8.370 +- 0.701 (9272 rows, 3404 sets) DM 13.297 E 0.178 mu0_code 12.809; grid edges {'DM_bottom': 0.11947795627536914, 'DM_top': 0.005396179560045672, 'E_bottom': 0.02587410911440292, 'E_top': 0.30230190789989786}; box edges {'mu0_low': 0.8026675256726898, 'mu0_high': 0.0}
   new box  intersect grid: age 7.640 +- 0.617 (3446 rows, 1704 sets) DM 13.354 E 0.147 mu0_code 12.951; grid edges {'DM_bottom': 0.06347867270568065, 'DM_top': 0.024521428419670033, 'E_bottom': 0.1175776505417461, 'E_top': 0.10934327927013693}; box edges {'mu0_low': 0.10124208972168977, 'mu0_high': 0.0}
   Gaussian prior (grid): age 7.246 +- 0.563 (9272 rows, 3404 sets) DM 13.401 E 0.140 mu0_code 13.017; grid edges {'DM_bottom': 0.01242540220682627, 'DM_top': 0.05588811272399124, 'E_bottom': 0.044662838401287826, 'E_top': 0.0017029170103432345}; box edges {'mu0_low': 0.0112044149085893, 'mu0_high': 0.0}
```
```
== NGC4147_W: ying8_W14v7/fits/NGC4147_refined; rows 1717662 -> 1717662 below age limits; cut 0.0314; production file posterior_strict: {'age': 13.893825155186269, 'sd': 1.5928222934537009, 'runs': 554, 'rows': 7839}
   prod  : age  13.89 +- 1.59 ( 7839 rows,  554 runs) mu 16.392 E 0.0080 mu0 16.371; minKS 0.0126; trunc-edges 0.154 {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_top': 0.006}; grid-edges {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_bottom': 0.152, 'E_top': 0.006}; box-edges {}; age-ceiling 0.015 | REPRODUCES
   box   : age  13.89 +- 1.59 ( 7839 rows,  554 runs) mu 16.392 E 0.0080 mu0 16.371; minKS 0.0126; trunc-edges 0.154 {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_top': 0.006}; grid-edges {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_bottom': 0.152, 'E_top': 0.006}; box-edges {}; age-ceiling 0.015
   prior : age  14.52 +- 1.46 ( 7839 rows,  554 runs) mu 16.360 E 0.0112 mu0 16.330; minKS 0.0130; trunc-edges 0.034 {'mu_bottom': 0.002, 'mu_top': 0.025, 'E_top': 0.008}; grid-edges {'mu_bottom': 0.002, 'mu_top': 0.025, 'E_bottom': 0.065, 'E_top': 0.008}; box-edges {}; age-ceiling 0.020
== NGC4147_yingiso: ying8_W14v7/fits/NGC4147_yingiso_refined; rows 793604 -> 793604 below age limits; cut 0.0315; production file posterior_strict: {'age': 12.54990460502951, 'sd': 0.7851330497242511, 'runs': 323, 'rows': 2451}
   prod  : age  12.55 +- 0.79 ( 2451 rows,  323 runs) mu 16.469 E 0.0100 mu0 16.442; minKS 0.0095; trunc-edges 0.425 {'mu_top': 0.423, 'E_top': 0.008}; grid-edges {'mu_top': 0.423, 'E_bottom': 0.107, 'E_top': 0.008}; box-edges {}; age-ceiling 0.000 | REPRODUCES
   box   : age  12.55 +- 0.79 ( 2451 rows,  323 runs) mu 16.469 E 0.0100 mu0 16.442; minKS 0.0095; trunc-edges 0.425 {'mu_top': 0.423, 'E_top': 0.008}; grid-edges {'mu_top': 0.423, 'E_bottom': 0.107, 'E_top': 0.008}; box-edges {}; age-ceiling 0.000
   prior : age  12.90 +- 0.89 ( 2451 rows,  323 runs) mu 16.440 E 0.0142 mu0 16.402; minKS 0.0110; trunc-edges 0.151 {'mu_top': 0.143, 'E_top': 0.017}; grid-edges {'mu_top': 0.143, 'E_bottom': 0.036, 'E_top': 0.017}; box-edges {}; age-ceiling 0.000
```
```
== NGC5053_W: ying8_W14v7/fits/NGC5053_refined; rows 1824694 -> 1824694 below age limits; cut 0.0450; production file posterior_strict: {'age': 13.271985168686504, 'sd': 1.680395633718328, 'runs': 549, 'rows': 4495}
   prod  : age  13.27 +- 1.68 ( 4495 rows,  549 runs) mu 16.258 E 0.0069 mu0 16.240; minKS 0.0276; trunc-edges 0.158 {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_top': 0.007}; grid-edges {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_bottom': 0.173, 'E_top': 0.007}; box-edges {}; age-ceiling 0.003 | REPRODUCES
   box   : age  13.27 +- 1.68 ( 4495 rows,  549 runs) mu 16.258 E 0.0069 mu0 16.240; minKS 0.0276; trunc-edges 0.158 {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_top': 0.007}; grid-edges {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_bottom': 0.173, 'E_top': 0.007}; box-edges {}; age-ceiling 0.003
   prior : age  14.08 +- 1.56 ( 4495 rows,  549 runs) mu 16.202 E 0.0069 mu0 16.184; minKS 0.0276; trunc-edges 0.084 {'mu_bottom': 0.065, 'mu_top': 0.016, 'E_top': 0.003}; grid-edges {'mu_bottom': 0.065, 'mu_top': 0.016, 'E_bottom': 0.122, 'E_top': 0.003}; box-edges {}; age-ceiling 0.005
== NGC5466_W: ying8_W14v7/fits/NGC5466_refined; rows 1788602 -> 1788602 below age limits; cut 0.0356; production file posterior_strict: {'age': 11.355472167118744, 'sd': 0.8296340554836437, 'runs': 222, 'rows': 2137}
   prod  : age  11.36 +- 0.83 ( 2137 rows,  222 runs) mu 16.165 E 0.0130 mu0 16.130; minKS 0.0189; trunc-edges 0.141 {'mu_bottom': 0.008, 'mu_top': 0.113, 'E_top': 0.028}; grid-edges {'mu_bottom': 0.008, 'mu_top': 0.113, 'E_bottom': 0.069, 'E_top': 0.028}; box-edges {'mu0_high': 0.05}; age-ceiling 0.000 | REPRODUCES
   box   : age  11.37 +- 0.83 ( 2118 rows,  219 runs) mu 16.164 E 0.0132 mu0 16.129; minKS 0.0189; trunc-edges 0.122 {'mu_bottom': 0.008, 'mu_top': 0.094, 'E_top': 0.028}; grid-edges {'mu_bottom': 0.008, 'mu_top': 0.094, 'E_bottom': 0.065, 'E_top': 0.028}; box-edges {'mu0_high': 0.034}; age-ceiling 0.000
   prior : age  11.92 +- 0.94 ( 2137 rows,  222 runs) mu 16.100 E 0.0125 mu0 16.067; minKS 0.0194; trunc-edges 0.039 {'mu_bottom': 0.022, 'mu_top': 0.008, 'E_top': 0.01}; grid-edges {'mu_bottom': 0.022, 'mu_top': 0.008, 'E_bottom': 0.039, 'E_top': 0.01}; box-edges {'mu0_high': 0.001}; age-ceiling 0.000
```
```
== M15_DSEP4: m15_final_mc_refined; rows 879416 -> 879380 below age limits; cut 0.0154; production file posterior_strict_yingbox: {'age': 14.210702105318529, 'sd': 0.1767884901938259, 'runs': 12, 'rows': 12}
   prod  : age  14.21 +- 0.18 (   12 rows,   12 runs) mu 15.552 E 0.0929 mu0 15.304; minKS 0.0141; trunc-edges 0.057 {'mu_top': 0.057}; grid-edges {'mu_top': 0.057}; box-edges {'mu0_high': 0.12}; age-ceiling 0.000 | REPRODUCES
   box   : age  14.14 +- 0.19 (   25 rows,   25 runs) mu 15.530 E 0.0830 mu0 15.308; minKS 0.0141; trunc-edges 0.029 {'mu_top': 0.029}; grid-edges {'mu_top': 0.029}; box-edges {'mu0_high': 0.161}; age-ceiling 0.000
   prior : age  14.19 +- 0.18 (   67 rows,   43 runs) mu 15.544 E 0.0949 mu0 15.289; minKS 0.0135; trunc-edges 0.022 {'mu_top': 0.022}; grid-edges {'mu_top': 0.022}; box-edges {'mu0_high': 0.033, 'E_low': 0.009}; age-ceiling 0.000
== M15_yingiso: m15_final_yingiso_refined; rows 633329 -> 633329 below age limits; cut 0.0155; production file posterior_strict: {'age': 12.573623501519451, 'sd': 0.7784683704834523, 'runs': 175, 'rows': 1695}
   prod  : age  12.57 +- 0.78 ( 1695 rows,  175 runs) mu 15.472 E 0.0726 mu0 15.277; minKS 0.0078; trunc-edges 0.065 {'mu_bottom': 0.026, 'mu_top': 0.039}; grid-edges {'mu_bottom': 0.026, 'mu_top': 0.039}; box-edges {'mu0_high': 0.166, 'E_low': 0.298}; age-ceiling 0.000 | REPRODUCES
   box   : age  12.36 +- 0.55 ( 1047 rows,  140 runs) mu 15.498 E 0.0814 mu0 15.280; minKS 0.0079; trunc-edges 0.021 {'mu_top': 0.021}; grid-edges {'mu_top': 0.021}; box-edges {'mu0_high': 0.101, 'E_low': 0.021}; age-ceiling 0.000
   prior : age  12.50 +- 0.49 ( 1695 rows,  175 runs) mu 15.487 E 0.0873 mu0 15.253; minKS 0.0078; trunc-edges 0.008 {'mu_bottom': 0.001, 'mu_top': 0.007}; grid-edges {'mu_bottom': 0.001, 'mu_top': 0.007}; box-edges {'mu0_high': 0.016, 'E_low': 0.007}; age-ceiling 0.000
```
```
== M15_W: m15_final_W14v7_1000_refined; rows 1513758 -> 1513758 below age limits; cut 0.0155; production file posterior_strict_yingbox: {'age': 15.833944213205704, 'sd': 0.1361571479000055, 'runs': 5, 'rows': 10}
   prod  : age  15.83 +- 0.14 (   10 rows,    5 runs) mu 15.319 E 0.0820 mu0 15.099; minKS 0.0136; trunc-edges 0.000 {}; grid-edges {}; box-edges {}; age-ceiling 0.264 | REPRODUCES
   box   : age  15.70 +- 0.24 (  357 rows,   82 runs) mu 15.285 E 0.0688 mu0 15.101; minKS 0.0107; trunc-edges 0.000 {}; grid-edges {}; box-edges {'E_low': 0.17}; age-ceiling 0.163
   prior : age  15.71 +- 0.25 ( 4753 rows,  571 runs) mu 15.296 E 0.0717 mu0 15.104; minKS 0.0102; trunc-edges 0.000 {'mu_bottom': 0.0}; grid-edges {'mu_bottom': 0.0, 'E_bottom': 0.0}; box-edges {'E_low': 0.148}; age-ceiling 0.184
== 47Tuc_W: tuc_final_W14v7_refined; rows 850504 -> 850504 below age limits; cut 0.0107; production file posterior_strict_D17: {'age': 11.87066511781206, 'sd': 0.6112750989050708, 'runs': 36, 'rows': 323}
   prod  : age  11.87 +- 0.61 (  323 rows,   36 runs) mu 13.383 E 0.0244 mu0 13.318; minKS 0.0079; trunc-edges 0.000 {}; grid-edges {'E_bottom': 0.003}; box-edges {}; age-ceiling 0.000 | REPRODUCES
   box   : age  11.64 +- 0.73 (  414 rows,   42 runs) mu 13.403 E 0.0282 mu0 13.328; minKS 0.0079; trunc-edges 0.016 {'E_top': 0.016}; grid-edges {'E_bottom': 0.002, 'E_top': 0.016}; box-edges {'mu0_high': 0.002}; age-ceiling 0.000
   prior : age  11.89 +- 0.55 (  414 rows,   42 runs) mu 13.383 E 0.0259 mu0 13.313; minKS 0.0079; trunc-edges 0.002 {'E_top': 0.002}; grid-edges {'E_bottom': 0.0, 'E_top': 0.002}; box-edges {'mu0_high': 0.0}; age-ceiling 0.000
```
```
== 47Tuc_DSEP4: tuc_final_mc_refined; rows 1235746 -> 1232950 below age limits; cut 0.0106; production file posterior_strict_D17: {'age': 11.722841152230302, 'sd': 0.6561282889636924, 'runs': 17, 'rows': 120}
   prod  : age  11.72 +- 0.66 (  120 rows,   17 runs) mu 13.390 E 0.0202 mu0 13.335; minKS 0.0091; trunc-edges 0.000 {}; grid-edges {}; box-edges {}; age-ceiling 0.000 | REPRODUCES
   box   : age  11.23 +- 0.84 (  189 rows,   29 runs) mu 13.431 E 0.0285 mu0 13.355; minKS 0.0089; trunc-edges 0.030 {'E_top': 0.03}; grid-edges {'E_top': 0.03}; box-edges {'mu0_high': 0.069}; age-ceiling 0.000
   prior : age  11.65 +- 0.70 (  196 rows,   30 runs) mu 13.399 E 0.0243 mu0 13.334; minKS 0.0089; trunc-edges 0.002 {'mu_top': 0.0, 'E_top': 0.002}; grid-edges {'mu_top': 0.0, 'E_top': 0.002}; box-edges {'mu0_high': 0.003}; age-ceiling 0.000
```

## 3. Coverage of the new boxes by the existing grids, and the grid additions (Slurm runs: the user's decision; nothing submitted)

Coverage = area fraction of the +-3 sigma parallelogram (and of its +-2 sigma core) inside the existing refined grid, and the Gaussian prior's mass inside it (Monte Carlo, `make_boxes.py`). Additions are given as `setup.json` entries (`[start, stop, step]`, np.arange semantics as in the existing files; dm step 0.01; E at the fit's stage-1 step, refined later in 0.001 steps), for the 3-sigma flat box and for a +-4 sigma grid (needed for the prior). The grids stay rectangles (the pipeline has no sheared grid), so part of each new rectangle lies outside the parallelogram.

| fit | existing grid mu606 / E68 | cover box 3s | cover core 2s | prior mass in grid | 3-sigma: dm_grid / ebv_grid | new cells (3 sigma) | +-4 sigma: dm_grid / ebv_grid | cells per age old -> 3s / 4s |
|---|---|---|---|---|---|---|---|---|
| M15_DSEP4 | 15.30-15.60 / 0.000-0.120 | 0.48 | 0.71 | 0.82 | `[15.07, 15.715, 0.01]` / `[0.0, 0.1425, 0.005]` | dm 15.07-15.29 x E 0.000-0.140; dm 15.61-15.71 x E 0.000-0.140; dm 15.30-15.60 x E 0.125-0.140 | `[14.97, 15.815, 0.01]` / `[0.0, 0.1525, 0.005]` | 775 -> 1885 / 2635 |
| M15_W | 15.15-15.60 / 0.000-0.120 | 0.71 | 0.89 | 0.94 | `[15.07, 15.715, 0.01]` / `[0.0, 0.145, 0.01]` | dm 15.07-15.14 x E 0.000-0.140; dm 15.61-15.71 x E 0.000-0.140; dm 15.15-15.60 x E 0.130-0.140 | `[14.97, 15.815, 0.01]` / `[0.0, 0.155, 0.01]` | 598 -> 975 / 1360 |
| M15_yingiso | 15.30-15.60 / 0.000-0.120 | 0.48 | 0.71 | 0.82 | `[15.07, 15.715, 0.01]` / `[0.0, 0.1425, 0.005]` | dm 15.07-15.29 x E 0.000-0.140; dm 15.61-15.71 x E 0.000-0.140; dm 15.30-15.60 x E 0.125-0.140 | `[14.97, 15.815, 0.01]` / `[0.0, 0.1525, 0.005]` | 775 -> 1885 / 2635 |
| 47Tuc_DSEP4 | 13.15-13.55 / 0.000-0.050 | 0.75 | 0.93 | 0.96 | `[13.11, 13.595, 0.01]` / `[0.0, 0.0725, 0.005]` | dm 13.11-13.14 x E 0.000-0.070; dm 13.56-13.59 x E 0.000-0.070; dm 13.15-13.55 x E 0.055-0.070 | `[13.06, 13.685, 0.01]` / `[0.0, 0.0825, 0.005]` | 451 -> 735 / 1071 |
| 47Tuc_W | 13.15-13.55 / 0.000-0.050 | 0.75 | 0.93 | 0.96 | `[13.11, 13.595, 0.01]` / `[0.0, 0.0725, 0.005]` | dm 13.11-13.14 x E 0.000-0.070; dm 13.56-13.59 x E 0.000-0.070; dm 13.15-13.55 x E 0.055-0.070 | `[13.06, 13.685, 0.01]` / `[0.0, 0.0825, 0.005]` | 451 -> 735 / 1071 |
| M30_W | 14.60-14.90 / 0.000-0.100 | 0.59 | 0.84 | 0.90 | `[14.38, 15.085, 0.01]` / `[0.0, 0.105, 0.01]` | dm 14.38-14.59 x E 0.000-0.100; dm 14.91-15.08 x E 0.000-0.100 | `[14.27, 15.195, 0.01]` / `[0.0, 0.105, 0.01]` | 341 -> 781 / 1023 |
| M55_W | 13.80-14.10 / 0.080-0.150 | 0.50 | 0.68 | 0.72 | `[13.53, 14.175, 0.01]` / `[0.07, 0.175, 0.01]` | dm 13.53-13.79 x E 0.070-0.170; dm 14.11-14.17 x E 0.070-0.170; dm 13.80-14.10 x E 0.070-0.070; dm 13.80-14.10 x E 0.160-0.170 | `[13.42, 14.285, 0.01]` / `[0.06, 0.185, 0.01]` | 248 -> 715 / 1131 |
| NGC4147_W | 16.20-16.50 / 0.000-0.030 | 0.35 | 0.61 | 0.70 | `[16.06, 16.675, 0.01]` / `[0.0, 0.065, 0.01]` | dm 16.06-16.19 x E 0.000-0.060; dm 16.51-16.67 x E 0.000-0.060; dm 16.20-16.50 x E 0.040-0.060 | `[15.99, 16.785, 0.01]` / `[0.0, 0.075, 0.01]` | 124 -> 434 / 640 |
| NGC4147_yingiso | 16.20-16.50 / 0.000-0.030 | 0.35 | 0.60 | 0.70 | `[16.06, 16.675, 0.01]` / `[0.0, 0.065, 0.01]` | dm 16.06-16.19 x E 0.000-0.060; dm 16.51-16.67 x E 0.000-0.060; dm 16.20-16.50 x E 0.040-0.060 | `[15.99, 16.785, 0.01]` / `[0.0, 0.075, 0.01]` | 124 -> 434 / 640 |
| NGC5053_W | 16.10-16.40 / 0.000-0.030 | 0.30 | 0.55 | 0.68 | `[15.82, 16.585, 0.01]` / `[0.0, 0.055, 0.01]` | dm 15.82-16.09 x E 0.000-0.050; dm 16.41-16.58 x E 0.000-0.050; dm 16.10-16.40 x E 0.040-0.050 | `[15.72, 16.715, 0.01]` / `[0.0, 0.065, 0.01]` | 124 -> 462 / 700 |
| NGC5466_W | 15.95-16.25 / 0.000-0.030 | 0.33 | 0.50 | 0.61 | `[15.67, 16.375, 0.01]` / `[0.0, 0.055, 0.01]` | dm 15.67-15.94 x E 0.000-0.050; dm 16.26-16.37 x E 0.000-0.050; dm 15.95-16.25 x E 0.040-0.050 | `[15.58, 16.495, 0.01]` / `[0.0, 0.065, 0.01]` | 124 -> 426 / 644 |
| NGC6362_W | 14.40-14.80 / 0.050-0.100 | 0.64 | 0.97 | 0.95 | `[14.35, 14.945, 0.01]` / `[0.03, 0.115, 0.01]` | dm 14.35-14.39 x E 0.030-0.110; dm 14.81-14.94 x E 0.030-0.110; dm 14.40-14.80 x E 0.030-0.040; dm 14.40-14.80 x E 0.110-0.110 | `[14.26, 15.045, 0.01]` / `[0.02, 0.125, 0.01]` | 246 -> 540 / 869 |

## 4. Per cluster: centre, sigma, box, prior, preview

Preview columns: age mean +- sd (weighted (run, age) rows), runs with weight, weighted mean mu606 / E68 / implied mu0, weight on existing-grid edges that cut into the new box (truncation), weight on the new box's own edges (within 0.01 in implied mu0 or 0.001 in E68 of an edge, or beyond it: for the production and prior rows this includes weight outside the new box) and at the age ceiling. Flags: TRUNCATED = >= 2 % weight on a truncating grid edge (not a final number).

### M15

- mu0 = **15.122 +- 0.071** (m_all 15.086, m_noL 15.158; sf 0.028, sys 0.05, half-split 0.036, R term 0.0101, zp 0.02; literature-only sd 0.068). E(B-V) = **0.095 +- 0.010** (L report sd 0.010; SF11 0.094, Harris 0.10, VdB24 0.101, DB2000 FIR 0.11 x 0.86 (L7 B2/D)) -> E68 = **0.1007 +- 0.0123** (DR term 0.005); mu606 centre 15.392 +- 0.078.
- Box: implied mu0 14.909-15.336, E68 0.0637-0.1377; grid rectangle mu606 15.07-15.71, E68 0.060-0.140; +-4 sigma 14.97-15.81 / 0.050-0.150. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 15.3-15.6, E 0.08-0.15.
- Prior: N(mu606 - 2.68 E68; 15.122, 0.071) x N(E68; 0.1007, 0.0123), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| M15_DSEP4 | (iii) production (yingbox E>=0.08) REPRODUCES file | 14.21 +- 0.18 | 12 | 15.552 / 0.0929 / 15.304 | 0.057 {'mu_top': 0.057} | {'mu0_high': 0.12}; ceiling 0.000 |  |
| M15_DSEP4 | (i) new box x grid | 14.14 +- 0.19 | 25 | 15.530 / 0.0830 / 15.308 | 0.029 {'mu_top': 0.029} | {'mu0_high': 0.161}; ceiling 0.000 | TRUNCATED box-edge |
| M15_DSEP4 | (ii) Gaussian prior | 14.19 +- 0.18 | 43 | 15.544 / 0.0949 / 15.289 | 0.022 {'mu_top': 0.022} | {'mu0_high': 0.033, 'E_low': 0.009}; ceiling 0.000 | TRUNCATED |
| M15_W | (iii) production (yingbox mu>=15.3, E>=0.08) REPRODUCES file | 15.83 +- 0.14 | 5 | 15.319 / 0.0820 / 15.099 | 0.000  | -; ceiling 0.264 |  |
| M15_W | (i) new box x grid | 15.70 +- 0.24 | 82 | 15.285 / 0.0688 / 15.101 | 0.000  | {'E_low': 0.17}; ceiling 0.163 | age-ceiling box-edge |
| M15_W | (ii) Gaussian prior | 15.71 +- 0.25 | 571 | 15.296 / 0.0717 / 15.104 | 0.000  | {'E_low': 0.148}; ceiling 0.184 | age-ceiling |
| M15_yingiso | (iii) production (whole grid) REPRODUCES file | 12.57 +- 0.78 | 175 | 15.472 / 0.0726 / 15.277 | 0.065 {'mu_bottom': 0.026, 'mu_top': 0.039} | {'mu0_high': 0.166, 'E_low': 0.298}; ceiling 0.000 |  |
| M15_yingiso | (i) new box x grid | 12.36 +- 0.55 | 140 | 15.498 / 0.0814 / 15.280 | 0.021 {'mu_top': 0.021} | {'mu0_high': 0.101, 'E_low': 0.021}; ceiling 0.000 | TRUNCATED box-edge |
| M15_yingiso | (ii) Gaussian prior | 12.50 +- 0.49 | 175 | 15.487 / 0.0873 / 15.253 | 0.008 {'mu_bottom': 0.001, 'mu_top': 0.007} | {'mu0_high': 0.016, 'E_low': 0.007}; ceiling 0.000 |  |

### 47Tuc

- mu0 = **13.263 +- 0.051** (m_all 13.260, m_noL 13.266; sf 0.023, sys 0.04, half-split 0.003, R term 0.0030, zp 0.02; literature-only sd 0.046). E(B-V) = **0.028 +- 0.010** (L report sd 0.007; SF11 0.028, SFD x 0.86-0.88 0.028, Gratton2003 spectroscopic 0.024, Na D 0.020, Harris 0.04 (L8 5e)) -> E68 = **0.0297 +- 0.0118** (DR term 0.005); mu606 centre 13.342 +- 0.060.
- Box: implied mu0 13.111-13.415, E68 0.0000-0.0650; grid rectangle mu606 13.11-13.59, E68 0.000-0.070; +-4 sigma 13.06-13.68 / 0.000-0.080. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 13.15-13.45, E 0.0-0.05.
- Prior: N(mu606 - 2.68 E68; 13.263, 0.051) x N(E68; 0.0297, 0.0118), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| 47Tuc_DSEP4 | (iii) production (D17 mu<=13.45) REPRODUCES file | 11.72 +- 0.66 | 17 | 13.390 / 0.0202 / 13.335 | 0.000  | -; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (i) new box x grid | 11.23 +- 0.84 | 29 | 13.431 / 0.0285 / 13.355 | 0.030 {'E_top': 0.03} | {'mu0_high': 0.069}; ceiling 0.000 | TRUNCATED box-edge |
| 47Tuc_DSEP4 | (ii) Gaussian prior | 11.65 +- 0.70 | 30 | 13.399 / 0.0243 / 13.334 | 0.002 {'E_top': 0.002} | {'mu0_high': 0.003}; ceiling 0.000 |  |
| 47Tuc_W | (iii) production (D17 mu<=13.45) REPRODUCES file | 11.87 +- 0.61 | 36 | 13.383 / 0.0244 / 13.318 | 0.000  | -; ceiling 0.000 |  |
| 47Tuc_W | (i) new box x grid | 11.64 +- 0.73 | 42 | 13.403 / 0.0282 / 13.328 | 0.016 {'E_top': 0.016} | {'mu0_high': 0.002}; ceiling 0.000 |  |
| 47Tuc_W | (ii) Gaussian prior | 11.89 +- 0.55 | 42 | 13.383 / 0.0259 / 13.313 | 0.002 {'E_top': 0.002} | -; ceiling 0.000 |  |

### M30

- mu0 = **14.602 +- 0.084** (m_all 14.550, m_noL 14.653; sf 0.039, sys 0.05, half-split 0.052, R term 0.0048, zp 0.02; literature-only sd 0.082). E(B-V) = **0.045 +- 0.010** (L report sd 0.010; SF11 0.044, SFD 0.051, DB2000 0.05, Sandquist1999 0.052, Cerny2020 0.04 (L4 B2/D)) -> E68 = **0.0477 +- 0.0112** (DR term 0.003); mu606 centre 14.730 +- 0.090.
- Box: implied mu0 14.348-14.855, E68 0.0142-0.0812; grid rectangle mu606 14.38-15.08, E68 0.010-0.085; +-4 sigma 14.27-15.19 / 0.000-0.095. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 14.6-14.9, E 0.0-0.1.
- Prior: N(mu606 - 2.68 E68; 14.602, 0.084) x N(E68; 0.0477, 0.0112), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| M30_W | (iii) production (whole grid) REPRODUCES file | 16.36 +- 0.39 | 159 | 14.610 / 0.0100 / 14.583 | 0.587 {'mu_bottom': 0.587} | {'E_low': 0.79}; ceiling 0.044 |  |
| M30_W | (i) new box x grid | 16.43 +- 0.36 | 68 | 14.620 / 0.0194 / 14.568 | 0.322 {'mu_bottom': 0.322} | {'E_low': 0.166}; ceiling 0.046 | TRUNCATED box-edge |
| M30_W | (ii) Gaussian prior | 16.46 +- 0.34 | 159 | 14.625 / 0.0223 / 14.566 | 0.250 {'mu_bottom': 0.25} | {'E_low': 0.159}; ceiling 0.045 | TRUNCATED |

### M55

- mu0 = **13.529 +- 0.070** (m_all 13.508, m_noL 13.550; sf 0.037, sys 0.05, half-split 0.021, R term 0.0120, zp 0.02; literature-only sd 0.066). E(B-V) = **0.113 +- 0.012** (L report sd 0.012; SF11 0.117, Alves2014 NIR 0.097, Olech1999 RRab 0.11, Richter1999 Stromgren 0.11, Cerny2020 0.12 (L3 B3)) -> E68 = **0.1198 +- 0.0136** (DR term 0.002); mu606 centre 13.850 +- 0.079.
- Box: implied mu0 13.319-13.739, E68 0.0788-0.1607; grid rectangle mu606 13.53-14.17, E68 0.075-0.165; +-4 sigma 13.42-14.28 / 0.065-0.175. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 13.8-14.1, E 0.08-0.15.
- Prior: N(mu606 - 2.68 E68; 13.529, 0.070) x N(E68; 0.1198, 0.0136), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| M55_W | (iii) production (whole grid) REPRODUCES file | 15.47 +- 1.20 | 452 | 13.850 / 0.0876 / 13.615 | 0.329 {'mu_bottom': 0.255, 'mu_top': 0.008, 'E_bottom': 0.107} | {'mu0_high': 0.072}; ceiling 0.023 |  |
| M55_W | (i) new box x grid | 15.69 +- 0.87 | 423 | 13.837 / 0.0874 / 13.602 | 0.338 {'mu_bottom': 0.271, 'E_bottom': 0.11} | {'mu0_high': 0.01}; ceiling 0.024 | TRUNCATED |
| M55_W | (ii) Gaussian prior | 16.06 +- 0.69 | 452 | 13.834 / 0.0955 / 13.578 | 0.223 {'mu_bottom': 0.218, 'E_bottom': 0.013} | -; ceiling 0.039 | TRUNCATED |

### NGC4147

- mu0 = **16.292 +- 0.075** (m_all 16.265, m_noL 16.318; sf 0.044, sys 0.05, half-split 0.027, R term 0.0022, zp 0.02; literature-only sd 0.072). E(B-V) = **0.021 +- 0.010** (L report sd 0.005; SF11 0.022 (ACS field), SFD 0.026, VdB24 0.024, Harris 0.02 (L1 B4)) -> E68 = **0.0223 +- 0.0118** (DR term 0.005); mu606 centre 16.351 +- 0.081.
- Box: implied mu0 16.068-16.515, E68 0.0000-0.0575; grid rectangle mu606 16.06-16.67, E68 0.000-0.060; +-4 sigma 15.99-16.78 / 0.000-0.070. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 16.2-16.5, E 0.0-0.03.
- Prior: N(mu606 - 2.68 E68; 16.292, 0.075) x N(E68; 0.0223, 0.0118), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC4147_W | (iii) production (whole grid) REPRODUCES file | 13.89 +- 1.59 | 554 | 16.392 / 0.0080 / 16.371 | 0.154 {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_top': 0.006} | -; ceiling 0.015 |  |
| NGC4147_W | (i) new box x grid | 13.89 +- 1.59 | 554 | 16.392 / 0.0080 / 16.371 | 0.154 {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_top': 0.006} | -; ceiling 0.015 | TRUNCATED |
| NGC4147_W | (ii) Gaussian prior | 14.52 +- 1.46 | 554 | 16.360 / 0.0112 / 16.330 | 0.034 {'mu_bottom': 0.002, 'mu_top': 0.025, 'E_top': 0.008} | -; ceiling 0.020 | TRUNCATED |
| NGC4147_yingiso | (iii) production (whole grid) REPRODUCES file | 12.55 +- 0.79 | 323 | 16.469 / 0.0100 / 16.442 | 0.425 {'mu_top': 0.423, 'E_top': 0.008} | -; ceiling 0.000 |  |
| NGC4147_yingiso | (i) new box x grid | 12.55 +- 0.79 | 323 | 16.469 / 0.0100 / 16.442 | 0.425 {'mu_top': 0.423, 'E_top': 0.008} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii) Gaussian prior | 12.90 +- 0.89 | 323 | 16.440 / 0.0142 / 16.402 | 0.151 {'mu_top': 0.143, 'E_top': 0.017} | -; ceiling 0.000 | TRUNCATED |

### NGC5053

- mu0 = **16.138 +- 0.103** (m_all 16.075, m_noL 16.200; sf 0.061, sys 0.05, half-split 0.063, R term 0.0016, zp 0.02; literature-only sd 0.101). E(B-V) = **0.015 +- 0.010** (L report sd 0.004; SF11 0.0149 (ACS field), Harris 0.01, VdB24 0.016, Nemec 0.018 (L5 sect. 4)) -> E68 = **0.0159 +- 0.0108** (DR term 0.002); mu606 centre 16.180 +- 0.107.
- Box: implied mu0 15.829-16.446, E68 0.0000-0.0483; grid rectangle mu606 15.82-16.58, E68 0.000-0.050; +-4 sigma 15.72-16.71 / 0.000-0.060. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 16.1-16.4, E 0.0-0.03.
- Prior: N(mu606 - 2.68 E68; 16.138, 0.103) x N(E68; 0.0159, 0.0108), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC5053_W | (iii) production (whole grid) REPRODUCES file | 13.27 +- 1.68 | 549 | 16.258 / 0.0069 / 16.240 | 0.158 {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_top': 0.007} | -; ceiling 0.003 |  |
| NGC5053_W | (i) new box x grid | 13.27 +- 1.68 | 549 | 16.258 / 0.0069 / 16.240 | 0.158 {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_top': 0.007} | -; ceiling 0.003 | TRUNCATED |
| NGC5053_W | (ii) Gaussian prior | 14.08 +- 1.56 | 549 | 16.202 / 0.0069 / 16.184 | 0.084 {'mu_bottom': 0.065, 'mu_top': 0.016, 'E_top': 0.003} | -; ceiling 0.005 | TRUNCATED |

### NGC5466

- mu0 = **15.955 +- 0.093** (m_all 15.897, m_noL 16.013; sf 0.048, sys 0.05, half-split 0.058, R term 0.0016, zp 0.02; literature-only sd 0.090). E(B-V) = **0.015 +- 0.010** (L report sd 0.005; SF11 0.0149 (ACS field), VdB24 0.016, SFD 0.017-0.02, Planck 0.02, Lallement 0.01 (L6 sect. 4)) -> E68 = **0.0159 +- 0.0108** (DR term 0.002); mu606 centre 15.997 +- 0.097.
- Box: implied mu0 15.677-16.232, E68 0.0000-0.0483; grid rectangle mu606 15.67-16.37, E68 0.000-0.050; +-4 sigma 15.58-16.49 / 0.000-0.060. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 15.95-16.25, E 0.0-0.03.
- Prior: N(mu606 - 2.68 E68; 15.955, 0.093) x N(E68; 0.0159, 0.0108), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC5466_W | (iii) production (whole grid) REPRODUCES file | 11.36 +- 0.83 | 222 | 16.165 / 0.0130 / 16.130 | 0.141 {'mu_bottom': 0.008, 'mu_top': 0.113, 'E_top': 0.028} | {'mu0_high': 0.05}; ceiling 0.000 |  |
| NGC5466_W | (i) new box x grid | 11.37 +- 0.83 | 219 | 16.164 / 0.0132 / 16.129 | 0.122 {'mu_bottom': 0.008, 'mu_top': 0.094, 'E_top': 0.028} | {'mu0_high': 0.034}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii) Gaussian prior | 11.92 +- 0.94 | 222 | 16.100 / 0.0125 / 16.067 | 0.039 {'mu_bottom': 0.022, 'mu_top': 0.008, 'E_top': 0.01} | {'mu0_high': 0.001}; ceiling 0.000 | TRUNCATED |

### NGC6362

- mu0 = **14.455 +- 0.067** (m_all 14.431, m_noL 14.480; sf 0.030, sys 0.05, half-split 0.025, R term 0.0072, zp 0.02; literature-only sd 0.064). E(B-V) = **0.068 +- 0.010** (L report sd 0.010; SF11 0.064, AF2018 RRab 0.063, KW2001 0.073, Olech2001 0.080, VdB24 maps 0.069 (L2 B4)) -> E68 = **0.0721 +- 0.0111** (DR term 0.002); mu606 centre 14.649 +- 0.073.
- Box: implied mu0 14.254-14.656, E68 0.0387-0.1055; grid rectangle mu606 14.35-14.94, E68 0.035-0.110; +-4 sigma 14.26-15.04 / 0.025-0.120. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 14.4-14.8, E 0.05-0.1.
- Prior: N(mu606 - 2.68 E68; 14.455, 0.067) x N(E68; 0.0721, 0.0111), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC6362_W | (iii) production (whole grid) REPRODUCES file | 12.47 +- 1.31 | 716 | 14.641 / 0.0713 / 14.450 | 0.095 {'mu_bottom': 0.003, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012} | {'mu0_low': 0.004, 'mu0_high': 0.005}; ceiling 0.000 |  |
| NGC6362_W | (i) new box x grid | 12.47 +- 1.30 | 707 | 14.641 / 0.0713 / 14.450 | 0.093 {'mu_bottom': 0.002, 'mu_top': 0.046, 'E_bottom': 0.036, 'E_top': 0.012} | {'mu0_low': 0.003, 'mu0_high': 0.005}; ceiling 0.000 | TRUNCATED |
| NGC6362_W | (ii) Gaussian prior | 12.40 +- 0.88 | 716 | 14.643 / 0.0718 / 14.450 | 0.012 {'mu_top': 0.005, 'E_bottom': 0.006, 'E_top': 0.001} | -; ceiling 0.000 |  |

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

| fit | production | (i) new box | (ii) prior | prior - production | truncation of (ii) |
|---|---|---|---|---|---|
| M15 DSEP4 (yingbox) | 14.21 +- 0.18 (12 runs) | 14.14 +- 0.19 (25) | 14.19 +- 0.18 (43) | -0.02 | 2.2 % at mu top 15.60 |
| M15 W (yingbox) | 15.83 +- 0.14 (5) | 15.70 +- 0.24 (82) | 15.71 +- 0.25 (571) | -0.12 | none; 18 % at the 16 Gyr age ceiling |
| M15 Ying iso | 12.57 +- 0.78 (175) | 12.36 +- 0.55 (140) | 12.50 +- 0.49 (175) | -0.07 | none (0.8 %) |
| 47 Tuc DSEP4 (D17) | 11.72 +- 0.66 (17) | 11.23 +- 0.84 (29) | 11.65 +- 0.70 (30) | -0.07 | none |
| 47 Tuc W (D17) | 11.87 +- 0.61 (36) | 11.64 +- 0.73 (42) | 11.89 +- 0.55 (42) | +0.02 | none |
| M30 W | 16.36 +- 0.39 (159) | 16.43 +- 0.36 (68) | 16.46 +- 0.34 (159) | +0.10 | 25 % at mu bottom 14.60 |
| M55 W | 15.47 +- 1.20 (452) | 15.69 +- 0.87 (423) | 16.06 +- 0.69 (452) | +0.59 | 22 % at mu bottom 13.80 |
| NGC 4147 W | 13.89 +- 1.59 (554) | = production | 14.52 +- 1.46 (554) | +0.63 | 2.5 % at mu top 16.50 |
| NGC 4147 Ying iso | 12.55 +- 0.79 (323) | = production | 12.90 +- 0.89 (323) | +0.35 | 14 % at mu top 16.50 |
| NGC 5053 W | 13.27 +- 1.68 (549) | = production | 14.08 +- 1.56 (549) | +0.81 | 6.5 % at mu bottom 16.10 |
| NGC 5466 W | 11.36 +- 0.83 (222) | 11.37 +- 0.83 (219) | 11.92 +- 0.94 (222) | +0.56 | 2.2 % at mu bottom 15.95 |
| NGC 6362 W | 12.47 +- 1.31 (716) | 12.47 +- 1.30 (707) | 12.40 +- 0.88 (716) | -0.07 | none (1.2 %) |
| NGC 6791 (paper real run) | 8.37 +- 0.70 | 7.64 +- 0.62 | 7.25 +- 0.56 | -1.12 | yes (BC problem first, sect. 4) |

- All 12 GC production posteriors are reproduced exactly (age mean, sd, rows, runs) by `preview.py`; NGC 6791 reproduces
  comparison_real.txt (8.370 +- 0.701, 9272 rows, 3404 sets).
- **The +-3 sigma flat boxes are wider than the old (Ying Table 4) boxes in mu606 for every cluster** (the old boxes are
  0.30-0.40 mag wide; the new rectangles 0.48-0.76 mag), because the literature distances carry 0.05-0.10 mag total
  uncertainty and the box is +-3 sigma in implied mu0 plus the E68 shear. Inside the existing grids they therefore cut
  little: for NGC 4147 and 5053 the new box contains the whole grid (age = production), for NGC 5466 and 6362 it removes
  < 2 % of the weight. Where they do cut (M15, 47 Tuc, M30, M55), they cut on E68 (and for 47 Tuc remove the D17 cut).
  A flat box this wide does not constrain the age along the KS valley; it only stops the fit leaving the literature range.
- **The Gaussian prior is what moves the ages**: +0.35 to +0.81 Gyr for NGC 4147 (both sets), 5053, 5466 and M55 (their W
  posteriors sit on the long-distance side: implied mu0 16.37/16.44 vs 16.29, 16.24 vs 16.14, 16.13 vs 15.95, while M55's
  goes older because the prior raises E68 at fixed mu, as L3 found), ~0 for NGC 6362, 47 Tuc and M15, and it shrinks the
  sds of the broad posteriors (NGC 6362 1.31 -> 0.88, M55 1.20 -> 0.69).
- **Still truncated by the existing grids** (not final numbers): NGC 4147 (both; mu top), NGC 5053 and 5466 (mu bottom:
  the true ages are older still, by the valley slope), M30 and M55 W (mu bottom; 4-5 % already at the age ceiling),
  M15 DSEP4 (mu top, small), NGC 6791. Untruncated: NGC 6362, 47 Tuc (both), M15 W, M15 Ying iso.
- **Isochrone failures stay failures**: M15 W puts 15 % of the prior-weighted posterior at or below the box's E68 floor
  (0.064; it wants ~0.03) and 18 % at the 16 Gyr ceiling; M30 W 16 % at/below its E68 floor 0.014; M15 DSEP4 sits at the box's
  high-mu0 edge (implied mu0 15.29-15.31 vs 15.12 +- 0.07, +2.4 sigma). The prior cannot rescue these (audit F12); it only
  stops the box from being what sets their ages.
- 47 Tuc: the literature prior gives the same ages as the D17 cut (11.65 / 11.89 vs 11.72 / 11.87): the D17 cut was doing,
  crudely, what the prior does. With the D17 cut removed and only the flat box, both go 0.2-0.5 Gyr younger (as the
  whole-grid fits in audit F06), with weight on the box's high-mu0 edge.
- Our L-report-to-rule changes matter little for the ages (inference from the L reports' own reweightings): L2's 12.40 +- 0.90
  for NGC 6362 vs ours 12.40 +- 0.88; L5's 14.44 (mu0 prior only, centre 16.15, sd 0.08) vs ours 14.08 (centre 16.14, sd 0.10,
  plus E68 prior); L6's 11.80 vs 11.92; L3's 15.80 vs 16.06.

## 6. Recommendation for production

**Use the Gaussian prior (implied mu0 x E68, as in section 1) multiplied into the null-KDE weights, inside a grid that
covers at least +-4 sigma of it** (the `prior4s` dm_grid / ebv_grid of section 3); report the flat +-3 sigma box only as a
sensitivity check. Reasons:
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
here; production's min-KS choice ignores the prior); (b) stage-2 refinement keeps 12 cells per age near the stage-1
minima, so cells near the literature centre may never be scored (L3/L4: M55/M30 E68 ~0.05-0.12 regions sparse): with a
prior, keep the stage-1 E step at 0.01 over the whole +-4 sigma range and consider ranking the stage-2 keep list by the
prior-weighted KS; (c) the +-4 sigma grids cost 2.3-6.3x the current cells per age (section 3); the 3-sigma rectangles
1.6-4.1x; (d) NGC 6791: fix the BC table (F34) before any box change; then the +-4 sigma grid of section 4, no prior on the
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
- No git commit was made (CONTEXT: the driver backs up code at the end).
END OF REPORT
