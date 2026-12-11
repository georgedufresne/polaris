# Literature distance/reddening boxes and literature ages: final report (2026-12-11)

For George. This covers the literature-box research in `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/`
after the referee pass (`CRITIC.md`) and my fixes (`FIXES.md`). No Slurm jobs were run and no grids or fits were touched.
Every age below comes from re-weighting the existing grids on the login node.

Conventions are those of our fits: mu606 = apparent F606W modulus, E68 = E(F606W-F814W). The implied true modulus is
mu0 = mu606 - 2.68 E68, and E68 = 1.06 E(B-V). Both coefficients come from our own synthetic photometry (Fitzpatrick 1999,
R_V 3.1; `L0_conversions.md`).

## 1. Bottom line

**Recommendation: use the Gaussian prior, not a flat box.** Multiply it into the null-KDE weights, inside a grid that
covers +-4 sigma of the prior. Report every age with the "ladder bracket" in the table below as one systematic shared by
all clusters. Keep the flat +-3 sigma box only as a sensitivity check.

The prior is N(mu606 - 2.68 E68; mu0, sd) x N(E68; E68_c, sd_E), truncated at E68 = 0.

| cluster | mu0 +- sd (true) | E(B-V) | **E68 +- sd** | mu606 centre | 3-sigma grid rectangle mu606 / E68 | +-4 sigma grid (for the prior) mu606 / E68 | Ying 2025 Table 4 box mu / E |
|---|---|---|---|---|---|---|---|
| M15 | **15.119 +- 0.072** | 0.095 +- 0.010 | **0.1007 +- 0.0123** | 15.389 | 15.07-15.71 / 0.060-0.140 | 14.96-15.81 / 0.050-0.150 | 15.30-15.60 / 0.08-0.15 |
| 47 Tuc | **13.263 +- 0.051** | 0.028 +- 0.010 | **0.0297 +- 0.0118** | 13.343 | 13.11-13.59 / 0.000-0.070 | 13.06-13.68 / 0.000-0.080 | 13.15-13.45 / 0.00-0.05 |
| M30 | **14.601 +- 0.085** | 0.045 +- 0.010 | **0.0477 +- 0.0112** | 14.728 | 14.38-15.08 / 0.010-0.085 | 14.26-15.19 / 0.000-0.095 | 14.60-14.90 / 0.00-0.10 |
| M55 | **13.531 +- 0.071** | 0.113 +- 0.012 | **0.1198 +- 0.0136** | 13.852 | 13.53-14.18 / 0.075-0.165 | 13.42-14.29 / 0.065-0.175 | 13.80-14.10 / 0.08-0.15 |
| NGC 4147 | **16.292 +- 0.075** | 0.021 +- 0.010 | **0.0223 +- 0.0118** | 16.351 | 16.06-16.68 / 0.000-0.060 | 15.99-16.78 / 0.000-0.070 | 16.20-16.50 / 0.00-0.03 |
| NGC 5053 | **16.131 +- 0.103** | 0.015 +- 0.010 | **0.0159 +- 0.0108** | 16.174 | 15.82-16.57 / 0.000-0.050 | 15.71-16.71 / 0.000-0.060 | 16.10-16.40 / 0.00-0.03 |
| NGC 5466 | **15.945 +- 0.096** | 0.015 +- 0.010 | **0.0159 +- 0.0108** | 15.988 | 15.65-16.37 / 0.000-0.050 | 15.56-16.49 / 0.000-0.060 | 15.95-16.25 / 0.00-0.03 |
| NGC 6362 | **14.461 +- 0.067** | 0.068 +- 0.010 | **0.0721 +- 0.0111** | 14.655 | 14.36-14.95 / 0.035-0.110 | 14.26-15.05 / 0.025-0.120 | 14.40-14.80 / 0.05-0.10 |

The ladder bracket is the mu0 centre computed without and with the Lengen+2026 Gaia Leavitt-law distances (m_noL / m_all):

| cluster | m_noL | m_all |
|---|---|---|
| M15 | 15.156 | 15.082 |
| 47 Tuc | 13.266 | 13.260 |
| M30 | 14.653 | 14.548 |
| M55 | 13.553 | 13.509 |
| NGC 4147 | 16.319 | 16.265 |
| NGC 5053 | 16.195 | 16.068 |
| NGC 5466 | 16.008 | 15.883 |
| NGC 6362 | 14.487 | 14.436 |

All numbers come from `S1_scripts/make_boxes.out` / `S1_scripts/boxes_core.json`. Ying's Table 4 boxes were read in the
original (Ying et al. 2025, ApJ 987, 52, arXiv:2505.02969, main.tex l.150-212; CRITIC W4). His "mu" and "E(V-I)" are our
mu606 and E68.

NGC 6791 has its own units: apparent G modulus and the code's E. The values are true mu0 13.086 +- 0.07 and E(B-V)
0.147 +- 0.020, giving E_code 0.145 +- 0.023, DM_G centre 13.48, a 3-sigma grid of DM_G 13.06-13.89 x E 0.075-0.215, and
a 4-sigma grid of 12.93-14.03 x 0.050-0.240 (`BOXES.md` sect. 4). F1 left it unchanged. Fix the BC table first (audit F34).

**How this differs from Ying's Table 4 boxes:**
- The new +-3 sigma boxes are wider in mu606 for every cluster: 0.48-0.75 mag against his 0.30-0.40 mag.
- They are tilted, because the box is in implied mu0, not in mu606.
- The literature centre is near the bottom of his mu box for M55 (13.85 vs 13.80-14.10) and NGC 5466 (15.99 vs
  15.95-16.25), and below the middle of it for NGC 4147 and NGC 5053.
- His E floors (M15 and M55 E >= 0.08) are replaced by E68 priors centred at 0.101 and 0.120.

**For production:** use the prior with the +-4 sigma grids (section 3). A flat box this wide does not constrain the age
along the KS age-distance valley. The prior passes the literature distance and its uncertainty into the age and avoids
edge pile-ups.

## 2. Why, per cluster

The rule is the same for every cluster (`BOXES.md` sect. 1):
- **mu0** is the mean of the weighted family means with and without Lengen+2026. Only isochrone-independent families are
  used: eclipsing binaries, Gaia parallax, Gaia/HST kinematics, subdwarf main-sequence fits, RR Lyrae / T2Cep / SX Phe
  with empirical zero points, HB alignment to the omega Cen eclipsing binary (Cerny+2020), and white dwarfs.
- **sd(mu0)** combines in quadrature: the formal error, 0.05 for the distance ladder (0.04 for 47 Tuc), half the
  Lengen split, 0.10 E68 for R, and 0.02 for the ACS zero point.
- **E(B-V)** is the isochrone-independent consensus on the SF11 scale: SF11 maps checked against IRSA, RR Lyrae colours,
  spectroscopy and Stromgren photometry. Its sd is at least max(0.01, 10 %).
- **Not centres:** BV21 mean distances and all isochrone fits (Ying, Dotter, VandenBerg, Gontcharov, CARMA, Valcin) are
  cross-checks only.

Lengen et al. 2026 (A&A 706, A87, arXiv:2509.16331; VizieR J/A+A/706/A87, read in the original) is shorter than BV21 by
0.15 mag (anchors) and 0.17 mag (hosts) on average (main.tex l.552), and by 0.08-0.28 mag for our eight clusters.

- **M15.** The main families are:
  - Bhardwaj+2021 NIR RR Lyrae 15.196 +- 0.047 and T2Cep 15.18 (ApJ 922, 20);
  - HST kinematics (BV21) 15.08;
  - Li+2023 15.18 and Muraveva+2025 15.08 (Gaia RR Lyrae);
  - Cerny+2020 15.083 at our E(B-V);
  - Lengen 14.8746 +- 0.0226.

  E(B-V) 0.095 comes from SF11 0.094 (IRSA, CRITIC W2), VandenBerg+2024 0.101 and Harris 0.10. The literature puts M15
  nearer than Ying's fit does: his mu606 15.49 at E 0.08 implies mu0 15.28.
- **47 Tuc.** Eclipsing binaries (Thompson+2020, 4.55 kpc = 13.29; Brogaard+2017) 13.27, SMC-referenced Gaia parallax
  13.27, kinematics 13.26, white dwarfs 13.30. E(B-V) 0.028 comes from SF11 and spectroscopy. The families agree; the
  Lengen split is only 0.006 mag.
- **M30.** Gaia parallax 14.45, BV21 kinematics 14.69, three subdwarf families 14.68-14.79, Kains+2013 RR Lyrae/SX Phe
  14.555, Cerny 14.51, Lengen 14.372. The spread is large (chi2 24.6/8 with Lengen), so the sd is 0.085. E(B-V) 0.045
  comes from SF11 0.044 and Sandquist 1999.
- **M55.** Kaluzny+2014 eclipsing binary V54 13.590 at our E(B-V) ((m-M)_V 13.94, AcA 64, 11), Gaia parallax 13.45,
  kinematics 13.58, two subdwarf families 13.54-13.58, Cerny 13.54, Lengen 13.427. E(B-V) 0.113 comes from SF11 0.117,
  Alves 2014 NIR 0.097, RR Lyrae 0.11 and Stromgren 0.11.
- **NGC 4147.** Arellano Ferro 2018 RRc Fourier 16.40, Cerny 16.37, BV21 subdwarfs 16.27, Hernitschek 2019 16.34,
  Lengen 16.185. There is no eclipsing binary, and the Gaia parallax has S/N ~2. E(B-V) 0.021 is SF11 over the ACS field.
- **NGC 5053.** RR Lyrae (9 values) 16.12, subdwarfs (BV21, Chaboyer17, O'Malley17) 16.31, Cerny 16.18,
  Lengen 15.9405. This is the largest ladder split (0.127 mag), hence sd 0.103. E(B-V) 0.015.
- **NGC 5466.** RR Lyrae (8 values) 15.977, subdwarfs 16.07, Cerny 15.97, Gaia parallax 16.11 +- 0.39,
  Lengen 15.7655 +- 0.0265. E(B-V) 0.015.
- **NGC 6362.** Kaluzny+2015 eclipsing binaries 14.529 at our E(B-V) ((m-M)_V 14.74, AJ 150, 155), Gaia parallax 14.418,
  kinematics 14.44, RR Lyrae (Fourier/LMC scale) 14.496, Cerny 14.492, SX Phe, subdwarfs 14.44, Lengen 14.3166. E(B-V)
  0.068 comes from SF11 0.064 and RR Lyrae colours 0.063.

Per-family values and their L-report sections are listed in `BOXES.md` sect. 1a.

**What F1 changed in the boxes** (all mu0 shifts <= 0.010 mag; `FIXES.md`):
- Lengen inputs are now the exact VizieR values.
- Every reddening-dependent distance is moved to the adopted E(B-V). This applies to Cerny for all seven clusters and to
  the Kaluzny eclipsing binaries.
- The BV21 subdwarf distances are flagged as not strictly isochrone-free. They were dereddened with the DSEP-fit E(6-8)
  of Dotter+2010 (BV21 paper.tex l.299-308), so their sigma now includes 5 |dE68|.

## 3. What changes for the ages

The previews use the existing grids and the frozen production rule. All 12 production posteriors are reproduced exactly.
The data are in `S1_scripts/preview_<fit>.json` and `BOXES.md` sect. 4-5. Flags:
- **\*** = at least 2 % of the weight sits on an existing-grid edge that cuts into the new box. The posterior is
  truncated, so the age is a limit, not a result.
- **‡** = at least 5 % of the weight sits at the age ceiling.

| fit | production | new +-3 sigma box | **Gaussian prior** | prior with centre m_noL .. m_all |
|---|---|---|---|---|
| M15 DSEP4 (Ying box) | 14.21 +- 0.18* | 14.14 +- 0.19* | **14.19 +- 0.18*** | 14.19 .. 14.18 |
| M15 W | 15.83 +- 0.14‡ | 15.70 +- 0.24‡ | **15.71 +- 0.25‡** | 15.70 .. 15.72 |
| M15 Ying isochrones | 12.57 +- 0.78* | 12.36 +- 0.55 | **12.50 +- 0.49** | 12.41 .. 12.58 |
| 47 Tuc DSEP4 (D17) | 11.72 +- 0.66 | 11.23 +- 0.84* | **11.64 +- 0.70** | 11.62 .. 11.67 |
| 47 Tuc W (D17) | 11.87 +- 0.61 | 11.64 +- 0.73 | **11.88 +- 0.55** | 11.87 .. 11.90 |
| M30 W | 16.36 +- 0.39* | 16.43 +- 0.36* | **16.46 +- 0.34*** | 16.44 .. 16.48 |
| M55 W | 15.47 +- 1.20* | 15.69 +- 0.88* | **16.05 +- 0.70*** | 16.00 .. 16.09 |
| NGC 4147 W | 13.89 +- 1.59* | 13.89 +- 1.59* | **14.52 +- 1.46*** | 14.14 .. 14.88 |
| NGC 4147 Ying isochrones | 12.55 +- 0.79* | 12.55 +- 0.79* | **12.90 +- 0.89*** | 12.76 .. 13.07 |
| NGC 5053 W | 13.27 +- 1.68* | 13.27 +- 1.68* | **14.14 +- 1.55*** | 13.43 .. 14.68 |
| NGC 5466 W | 11.36 +- 0.83* | 11.37 +- 0.83* | **11.93 +- 0.96*** | 11.66 .. 12.26 |
| NGC 6362 W | 12.47 +- 1.31* | 12.47 +- 1.30* | **12.35 +- 0.88** | 12.14 .. 12.55 |
| NGC 6791 (paper real-data run) | 8.37 +- 0.70* | 7.64 +- 0.62* | **7.25 +- 0.56*** | no ladder |

- **Untruncated prior ages (usable now):** NGC 6362 W 12.35 +- 0.88, 47 Tuc 11.64 / 11.88, M15 Ying isochrones 12.50,
  and M15 W, which is still at the 16 Gyr ceiling (18 %).
- **Truncated prior ages:** NGC 4147 (mu top), NGC 5053 and 5466 (mu bottom), M30 and M55 (mu bottom), M15 DSEP4
  (mu top, 2 %) and NGC 6791. Once the grid is extended, the true prior ages lie further along the KS age-distance valley.
- **The prior moves the small-N clusters older**, by +0.35 to +0.87 Gyr (NGC 4147, 5053, 5466, M55). Their W fits sit
  at longer distances than the literature. For 47 Tuc, M15 and NGC 6362 the change is ~0. The 47 Tuc D17 cut was doing
  roughly what the prior does.
- **The ladder choice is as large as that shift.** The bracket spans 1.26 Gyr for NGC 5053, 0.74 for NGC 4147, 0.60 for
  NGC 5466 and 0.41 for NGC 6362. All clusters move together, so do not average it down when combining clusters.
- **Isochrone failures stay failures.** M15 W wants E68 ~0.03 against 0.101 +- 0.012. M30 W puts 16 % of the weight at
  or below the box's E68 floor. M15 DSEP4 sits at implied mu0 15.29, +2.4 sigma from the literature. No literature box
  rescues these three.
- **Checks.**
  - Choosing the production cell first and then applying the prior gives the same ages within 0.03 Gyr.
  - An extra 0.02 colour term on the E68 prior moves ages by <= 0.21 Gyr, except M15 DSEP4 (-0.27) and M15 Ying (+0.33).

**Grid additions per fit.** These are new Slurm runs, so they are your call; nothing was submitted. The +-4 sigma
`setup.json` ranges below are `[start, stop, step]` with np.arange semantics. The fit's stage-1 E step is kept, and the
cost is the number of cells per age, old -> new. The 3-sigma ranges and the slab lists are in `BOXES.md` sect. 3 and
`BOXES.json`.

| fit | dm_grid | ebv_grid | cells per age |
|---|---|---|---|
| M15 DSEP4 | `[14.96, 15.815, 0.01]` | `[0.0, 0.1525, 0.005]` | 775 -> 2666 |
| M15 Ying isochrones | `[14.96, 15.815, 0.01]` | `[0.0, 0.1525, 0.005]` | 775 -> 2666 |
| M15 W | `[14.96, 15.815, 0.01]` | `[0.0, 0.155, 0.01]` | 598 -> 1376 |
| 47 Tuc (both fits) | `[13.06, 13.685, 0.01]` | `[0.0, 0.0825, 0.005]` | 451 -> 1071 |
| M30 | `[14.26, 15.195, 0.01]` | `[0.0, 0.105, 0.01]` | 341 -> 1034 |
| M55 | `[13.42, 14.295, 0.01]` | `[0.06, 0.185, 0.01]` | 248 -> 1144 |
| NGC 4147 (both fits) | `[15.99, 16.785, 0.01]` | `[0.0, 0.075, 0.01]` | 124 -> 640 |
| NGC 5053 | `[15.71, 16.715, 0.01]` | `[0.0, 0.065, 0.01]` | 124 -> 707 |
| NGC 5466 | `[15.56, 16.495, 0.01]` | `[0.0, 0.065, 0.01]` | 124 -> 658 |
| NGC 6362 | `[14.26, 15.055, 0.01]` | `[0.02, 0.125, 0.01]` | 246 -> 880 |
| NGC 6791 | `np.arange(12.93, 14.035, 0.01)` | `np.arange(0.05, 0.245, 0.01)` | 308 -> 2220 |

That is 2.3-5.7x the current cells per age.

Stage 2 keeps only 12 cells per age near the stage-1 minima. With a prior, keep the stage-1 E step over the whole range,
and consider ranking the stage-2 keep list by the prior-weighted KS. Otherwise cells near the literature centre may never
be scored.

## 4. Literature age table

The PNGs, in the style of `../age_table.png` with Ying 2025 Table 7 first:
- `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/lit_ages_table_1.png` (M15, M30)
- `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/lit_ages_table_2.png` (M55, NGC 4147)
- `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/lit_ages_table_3.png` (NGC 5053, NGC 5466)
- `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/lit_ages_table_4.png` (47 Tuc, NGC 6362)
- `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/lit_ages_table_ngc6791.png`
- `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/lit_ages_refs.png` (90 references)

The data are in `lit_ages.csv` / `.json` / `.md`: 217 rows, each with its source, line and whether it was verified in the
original. The statistics below use `S2_scripts/lit_stats.py` on the absolute, independent literature ages.

- **Ying's ages are at or below the literature median in 6 of 8 clusters** (M30, M55, NGC 4147, NGC 5466, 47 Tuc,
  NGC 6362). He is above the median only for M15 (13.39 vs median 13.10) and NGC 5053 (13.14 vs 12.62). The audit
  flags both rows: M15 cannot be reproduced from his files (F25), and the NGC 5053 row comes from his fiducial-line file
  rather than his 2D-KS file, which gives ~11.9 (F03).
- His M55 age (12.22) is held young by his E >= 0.08 floor; his own wide-box run gives 14.1 (F06).
- **CARMA V (Aguado-Agelet+2026, arXiv:2608.27611) was added in F1.** It fits BaSTI isochrones to the same ACS data:
  - NGC 4147 13.06 +0.13/-0.30
  - NGC 5053 13.18 +0.26/-0.28
  - M15 13.34 +0.36/-0.27
  - NGC 5466 13.17 +0.10/-0.28

  For NGC 5466 that is 1.3-1.8 Gyr older than both Ying (11.82) and our W (11.36). Its distance prior is centred on
  BV21, so its moduli are not independent.
- **Our W ages are above every literature value for M15 (15.83), M30 (16.36) and M55 (15.47).** These are the corner /
  age-ceiling fits. W is also high for NGC 4147 (13.89; 8 of 9 lower), upper-middle for NGC 5053 (13.27), at the young
  end for NGC 5466 (11.36; 1 of 13 lower), and central for 47 Tuc (11.87) and NGC 6362 (12.47).
- Our DSEP4 M15 age (14.21) is older than all 14 literature ages. DSEP4 47 Tuc (11.72) is central.
- 47 Tuc ages largely independent of isochrone fitting agree with both our fits and Ying's: eclipsing binaries
  (Thompson+2020 12.0 +- 0.5, Brogaard+2017 11.8) and white dwarfs (Salaris+2025 11.8 +- 0.5).
- **NGC 6791:** Dufresne+2026 (8.37-8.46) agrees with the eclipsing-binary and asteroseismic ages (Brogaard 8.3 +- 0.3,
  McKeever 8.2 +- 0.3).

## 5. Open issues and what could not be verified

- **The distance ladder is unresolved.** The Gaia-parallax Leavitt-law scale (Lengen+2026) is 0.08-0.28 mag shorter than
  the eclipsing-binary / BV21 scale for our clusters. The 50/50 centre is a choice, not a measurement. It is the largest
  single systematic on the small-N ages (up to 1.26 Gyr) and should be quoted as a common term.
- **The BV21 subdwarf reddening term uses an estimated slope** (5 mag per mag of E68; CRITIC W3), not a published value.
  The Cerny (-1.8) and Kaluzny (-3.1) reddening moves ignore partial compensation through Teff and HB colour. L3 estimated
  d mu0/dE ~ 0 for the M55 eclipsing binary. All of these shift centres by <= 0.01 mag.
- **mu0 and E68 are treated as independent.** The positive correlation from reddening-dependent families was not
  modelled, and no reddening-free-only cross-check centre was computed.
- **The E68 prior also constrains the isochrone colour zero point.** The fitted E68 absorbs colour errors in the
  isochrones, which is why M15 W and M30 W pile up at the E68 floor. The 0.02 colour-term variant is the sensitivity check.
- **The previews use only cells the existing runs scored** (stage-2 keep-12). The truncated previews are limits, not ages.
- **NGC 6791:** the box preview is not a result until the BC table is fixed (audit F34). The real-data New/W14feh legs
  have no results yet.
- **What has not been re-checked against the originals:**
  - Family values were transcribed from the L reports. The L agents read them in the original, per
    `verified_in_original` in `L*.json`. CRITIC re-verified Lengen (8), SF11 (8), BV21 (13), Dotter E(6-8) (8),
    Cerny (7), the Kaluzny 2014/2015 eclipsing binaries, Thompson 2020, Ying Table 4/7, Dotter ages and CARMA II/III/V.
  - Not re-checked by CRITIC or me: Bhardwaj+2021 beyond its abstract, Li+2023, Muraveva+2025, Arellano Ferro 2018,
    Hernitschek 2019, the VandenBerg & Denissenkov 2018 subdwarfs, and the 47 Tuc composites.
  - Unverified bibliographic details: CARMA V's acceptance (taken from the arXiv comment only), Valcin+2025's journal,
    Wagner-Kaiser+2017b's journal, and the volume of Gontcharov+2023b (marked in the reference list).
- Rows marked "u" in the age table were not read in the original (secondary compilations).

## 6. Files

All under `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/`:

- **Boxes:**
  - `BOXES.md`: rule, inputs, previews, coverage, grid additions.
  - `BOXES.json`, `boxes.csv`.
  - `boxes_table.png` (made by `boxes_table.py`).
- **Ages:**
  - `lit_ages.csv`, `lit_ages.json`, `lit_ages.md`.
  - `lit_ages_table_1.png` to `_4.png`, `lit_ages_table_ngc6791.png`, `lit_ages_refs.png` (made by `lit_ages_table.py`).
- **Review and fixes:**
  - `CRITIC.md`: referee report.
  - `FIXES.md`: every change and why.
  - `F1_scripts/`: `summarize_previews.py`, `rebuild_boxes_md.py`, `make_boxes_json.py`, `add_carma5.py`, the pre-fix
    script copies, and `before/` (pre-fix BOXES / lit_ages / L-report / preview files).
- **Scripts edited in place:** `S1_scripts/make_boxes.py`, `S1_scripts/preview.py`, `S1_scripts/write_sections.py`,
  `boxes_table.py`, `lit_ages_table.py`, `S2_scripts/build_rows.py`. Preview logs: `S1_scripts/F1_preview_<fit>.out`.
- **Per-cluster research:** `L0_conversions.md`, `L1_NGC4147.md` ... `L9_NGC6791.md` (and `.json`). L1, L5, L6, L7 and
  L8 have F1 addenda.
- **Downloads:** `dl/` (untrusted data; not synced to polaris).
- **Git:** no commit was made. The driver backs up the code at the end, per `CONTEXT.md`.

END OF REPORT
