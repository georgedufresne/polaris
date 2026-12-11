# L0: extinction coefficients for converting literature distances/reddenings to (mu606, E68) and Gaia NGC 6791

Started 2026-12-10. Agent L0 (conversions). Results appended as obtained; every number with its source and whether read in the original.

## 1. Published coefficients read in the original

### 1a. Casagrande & VandenBerg 2014, MNRAS 444, 392 (arXiv:1407.6095), read in the arXiv LaTeX (`cv_rev.tex`, Table `tab:tabler`, l.2216-2300) and checked against the PDF text
- Method (l.1006, l.2178-2190): MARCS fluxes reddened with **O'Donnell 1994** in 3030-9090 A and CCM89 elsewhere, **R_V = 3.1**;
  R_zeta = [BC(E=0) - BC(E=0.10)] / 0.10 per **nominal** E(B-V); log g 4.1, 5250 <= Teff <= 7000 K, -2.0 <= [Fe/H] <= +0.25,
  [alpha/Fe] -0.4..+0.4 pooled (alpha dependence "sufficiently weak"). Fit R = a0 + T4 (a1 + a2 T4) + a3 [Fe/H], T4 = Teff/1e4.
- Table entries (ACS): **F606W <R> = 2.876, a0 2.5200, a1 0.8308, a2 -0.4074, a3 -0.0018; F814W <R> = 1.884, a0 1.7763,
  a1 0.2522, a2 -0.1227, a3 ---**. ubvri12: B 3.3504/1.8900/-1.2437/-0.0143 (<R> 4.046), V 2.9364/0.4604/-0.2568/-0.0022
  (<R> 3.122), I_C 1.8662/0.0657/-0.0098/--- (<R> 1.902). Fit residuals: max ~1.6 % (B-like filters), rms ~1/3 of that.
- Text example (l.2136-2160): [Fe/H] -0.8, [a/Fe] +0.4, Teff 5950, log g 4.2, nominal E(B-V) 0.6 -> the star's own
  E(B-V) = 0.55 (ratio 0.91), R_V(own) = 3.40, R_V(nominal) = 3.12. "the E(B-V) value produced by a given amount of dust
  will be significantly less for a 5950 K turnoff star than for early O- and B-type stars"; literature E(B-V) are usually
  on the nominal (early-type) convention.
- Evaluated (`L0_scripts/cv14_eval.py` -> `cv14_eval.out`), per nominal E(B-V):

| Teff | [Fe/H] | A606/E | A814/E | E68/E | R=A606/E68 | E(B-V)_own/E | E(V-I)/E | E68/E(V-I) | E68/E(B-V)_own |
|---|---|---|---|---|---|---|---|---|---|
| 5500 | -2.0 | 2.857 | 1.878 | 0.979 | 2.917 | 0.926 | 1.217 | 0.805 | 1.058 |
| 6000 | -2.0 | 2.875 | 1.883 | 0.992 | 2.899 | 0.941 | 1.222 | 0.811 | 1.055 |
| 6500 | -2.0 | 2.891 | 1.888 | 1.003 | 2.883 | 0.950 | 1.227 | 0.818 | 1.055 |
| 6000 | -1.0 | 2.874 | 1.883 | 0.990 | 2.902 | 0.929 | 1.220 | 0.811 | 1.066 |
| 6000 | -0.7 | 2.873 | 1.883 | 0.990 | 2.903 | 0.925 | 1.220 | 0.811 | 1.070 |
| 6250 | -1.5 | 2.883 | 1.886 | 0.997 | 2.892 | 0.940 | 1.224 | 0.815 | 1.060 |
| 7000 | -2.0 | 2.906 | 1.893 | 1.013 | 2.869 | 0.955 | 1.230 | 0.824 | 1.060 |

  So CV14 (O94): A606 2.87-2.89, E68 0.98-1.00, **R = 2.89-2.92** at GC turnoffs; [Fe/H] dependence negligible
  (a3 = -0.0018 in F606W, none in F814W).

### 1b. Sirianni et al. 2005, PASP 117, 1049, Table 14 (read in the LaTeX `tab_14.tex`, audit download), CCM89 R_V 3.1, SYNPHOT, "normalized to the photometric measurement of E(B-V)=A(V)/3.1" (text l.2334-2336)
| SED | A606/E | A814/E | E68/E | R |
|---|---|---|---|---|
| O5 | 2.936 | 1.864 | 1.072 | 2.739 |
| G2 (BPGS G2V) | 2.809 | 1.825 | 0.984 | 2.855 |
| M0 | 2.716 | 1.796 | 0.920 | 2.952 |
- No metal-poor SED, no Teff grid; G2V (~5800 K, solar) is the nearest to a GC turnoff. A606 2.809 is ~2.5 % below MIST/CV14
  at 5750 K; whether "A(V)" in the normalization is the star's own A_V or 3.1 E is not stated beyond the quoted sentence.

### 1c. Schlafly & Finkbeiner 2011, ApJ 737, 103 (arXiv:1012.4804), Table 6 (read in the LaTeX `specdust.tex` l.492-545, audit download)
- A_b / E(B-V)_SFD, F99 law, normalization N = 0.78 applied at 1 um to SFD's O'Donnell R_V=3.1 prediction (l.470), Munari
  2005 source spectrum Teff 7000 K, log Z = -1, log g 4.5 (l.474), small-E limit (l.472). Columns R_V = 2.1, 3.1, 4.1, 5.1.
- ACS F606W 2.555 / **2.471** / 2.431 / 2.409; ACS F814W 1.432 / **1.526** / 1.569 / 1.594; Landolt B 4.355 / **3.626** /
  3.290 / 3.096; V 2.953 / **2.742** / 2.645 / 2.589; I 1.410 / **1.505** / 1.548 / 1.573 (R_V = 2.1/3.1/4.1/5.1).
- At R_V 3.1 per SFD unit: E68 = 0.945, R = 2.615, Landolt E(B-V) of the 7000 K star = 0.884, E(V-I) = 1.237,
  E68/E(V-I) = 0.764. Per the 7000 K star's own E(B-V): A606 2.795, E68 1.069.
- Because the normalization is fixed at 1 um, the R_V columns are not "same E(B-V), different R_V" (E(B-V)_Landolt changes:
  1.402/0.884/0.645/0.507 per SFD unit); they cannot be used directly for the R_V 2.9-3.3 question.
- Text (l.443): "when E(B-V)_SFD <~ 0.2, the best-fit normalization is about 15 % higher than when E(B-V) >~ 0.2".
  Abstract/l.52: E(B-V) = 0.86 E(B-V)_SFD (from S10, confirmed). F99 preferred over O94 and CCM89 (l.307, 445, 464).

### 1d. Casagrande & VandenBerg 2018 (arXiv:1806.01953, MNRAS Letters; journal ref not in the arXiv record, MNRAS 479, L102 from memory, unverified), Table `tab:tabler` (read in the LaTeX `letter.tex` l.470-512 and the PDF text l.313)
- Gaia DR2 G, BP, RP: **<R_G> = 2.740, <R_BP> = 3.374, <R_RP> = 2.035**; fit a0/a1/a2/a3: G 1.4013/3.1406/-1.5626/-0.0101,
  BP 1.7895/4.2355/-2.7071/-0.0253, RP 1.8593/0.3985/-0.1771/+0.0026. Per **nominal** E(B-V), from BC(E=0.10)-BC(0),
  log g 4.1, [Fe/H] -2.0..+0.25, [a/Fe] -0.4/0/+0.4, "linear fit valid for 5250 <= Teff <= 7000 K". Law: the text says "in all
  cases we have adopted the ccm89 parametrization of the extinction law" (l.310-312; CV14 l.1006 says O94 in 3030-9090 A, so
  "ccm89 parametrization" probably means the a(x)+b(x)/R_V form; not resolved). R_V 3.1 (CV14). The BCs exist for three
  realisations (Gaia-pro = DR2 processing passbands, Gaia-rev = Evans et al. 2018 revised, Gaia-DR2 = revised curves with
  DR2 zero points); the table does not say which one; text figures use "Gaia-DR2".
- **The NGC 6791 code's 2.740 / 3.374 / 2.035 are exactly CV18's mean <R_zeta>** (all three digits match), i.e. averages over
  5250-7000 K and [Fe/H] -2..+0.25 per nominal E(B-V), not values for a metal-rich 5600-6000 K turnoff, and not "Gaia
  Collaboration 2018" / "Gaia DR3" as the code comment and Dufresne et al. 2026 say.
- CV18 fit evaluated (`L0_scripts/cv18_eval.py` -> `cv18_eval.out`), per nominal E(B-V):

| Teff | [Fe/H] | R_G | R_BP | R_RP | E(BP-RP)/E |
|---|---|---|---|---|---|
| 5600 | +0.30 (extrap., fit range <= +0.25) | 2.667 | 3.305 | 2.028 | 1.277 |
| 5800 | +0.30 | 2.694 | 3.328 | 2.032 | 1.296 |
| 6000 | +0.30 | 2.720 | 3.349 | 2.035 | 1.313 |
| 6000 | +0.25 | 2.721 | 3.350 | 2.035 | 1.315 |
| 6000 | -2.00 | 2.743 | 3.407 | 2.029 | 1.377 |
| mean | | 2.740 | 3.374 | 2.035 | 1.339 |

- **Correction to audit A3 F10**: the A3 MIST Gaia numbers (A_G 2.89-2.90, E(BP-RP) 1.40-1.42) are per the star's *own*
  E(B-V) (the `*` columns of `mist_ext_ratios.txt`: `ag/ebv_s`), whereas CV18 and the code are per *nominal* E(B-V). Converted
  to nominal (x EBVstar/Ebv = 0.913-0.936 at [Fe/H] +0.25, 5500-6000 K, same file) MIST gives E(BP-RP)/E_nom = 1.278-1.325
  and A_G/E_nom = 2.64-2.71, i.e. the same as CV18 at the turnoff and ~3 % *below* the code's 1.339, not 5 % above it.

### 1e. Babusiaux et al. 2018 (Gaia Collaboration, A&A 616, A10, arXiv:1804.09378), Table `tab:extcoefs` + Eq. `eq:extcoefs` (read in the LaTeX `DR2HRD.tex` l.162-190)
- k_X = A_X/A_0 = c1 + c2 C + c3 C^2 + c4 C^3 + c5 A0 + c6 A0^2 + c7 C A0, C = (BP-RP)_0; Fitzpatrick & Massa 2007 law,
  Kurucz spectra 3500-10000 K, log g 2.5 and 4, DR2 passbands (Evans et al. 2018); "We assume in the following A_0 = 3.1 E(B-V)".
- k_G 0.9761 -0.1704 0.0086 0.0011 -0.0438 0.0013 0.0099; k_BP 1.1517 -0.0871 -0.0333 0.0173 -0.0230 0.0006 0.0043;
  k_RP 0.6104 -0.0170 -0.0026 -0.0017 -0.0078 0.00005 0.0006. (Evaluated for NGC 6791 in section 3.)

### 1f. Gaia (E)DR3 extinction law, ESA auxiliary data page https://www.cosmos.esa.int/web/gaia/edr3-extinction-law (read 2026-12-10, page + `Fitz19_EDR3_extinctionlawcoefficients.zip`, files `Fitz19_EDR3_MainSequence.csv`, `Fitz19_EDR3_HRDTop.csv`, in `dl/extinction/gaia_edr3_extlaw/`)
- k_m = A_m/A_0, A_0 = extinction at 550 nm; k = a1 + a2 X + a3 X^2 + a4 X^3 + a5 A0 + a6 A0^2 + a7 A0^3 + a8 A0 X + a9 A0 X^2 + a10 X A0^2;
  Riello et al. 2021 (A&A 649, A3) EDR3 passbands x Castelli & Kurucz 2003 spectra x **Fitzpatrick et al. 2019** law, **solar
  metallicity**, 3500-10000 K, A0 0.01-20; "MainSequence" fit at log g 4.5, "HRDTop" with log g 4 (Teff > 5250 K). X = (BP-RP)_0,
  (G-K)_0 or TeffNorm = Teff/5040. Fit max error 3.5 % (G), 1.5 % (BP), 1 % (RP); "the main uncertainties are linked to the
  systematics (choice of the extinction law and of the reference spectra)". The page does not define E(B-V); A0 = 3.1 E(B-V)
  is the Babusiaux 2018 convention. Riello et al. 2021 itself (LaTeX and PDF searched) contains no extinction coefficients.

## 2. Own synthetic photometry (validation)
Code `L0_scripts/synphot_ext.py` (run with `python -I`): Castelli & Kurucz ATLAS9 ODFNEW fluxes (downloaded from
wwwuser.oats.inaf.it/fiorella.castelli/grids, `dl/spectra/castelli_atlas9/`, [alpha/Fe] = +0.4 grids m25a..m05a, scaled-solar
p00/p02/p05 and m20/m10), SVO filter profiles (`dl/filters/svo_fps/`: HST/ACS_WFC F606W, F814W (photon), Generic/Bessell
B, V, I (Bessell 1990, energy), Gaia DR2 revised / DR2 / EDR3), and CCM89, O'Donnell 1994 (optical, CCM IR/UV) and
Fitzpatrick 1999 (natural cubic spline through the F99 anchor points, FM90 UV) implemented from the published formulae.
A_X = -2.5 log10(int F 10^(-0.4 k E) W / int F W), k = A_lam/E_nom. Validation (`L0_scripts/validate.py` -> `validate.out`):

| check | mine | reference | diff |
|---|---|---|---|
| CCM89, 6000 K, log g 4, [Fe/H] -2 (a+0.4), E_nom 0.097: A606 / A814 / E68 / E(B-V)_own | 2.877 / 1.864 / 1.013 / 0.968 | MIST 2.878 / 1.858 / 1.020 / 0.971 | 0.0 % / +0.3 % / -0.7 % |
| CCM89, 5500 K | 2.861 / 1.859 / 1.002 / 0.953 | MIST 2.862 / 1.853 / 1.009 / 0.957 | same |
| O94, E 0.10, [Fe/H] -2, 5500 / 6000 / 6500 K, log g 4: A606 | 2.858 / 2.875 / 2.889 | CV14 fit 2.857 / 2.875 / 2.891 | <= 0.1 % |
| same: A814 | 1.880 / 1.886 / 1.891 | CV14 1.878 / 1.883 / 1.888 | +0.15 % |
| O94, [Fe/H] 0 and -1, 5500-6500 K | A606 within 0.003, A814 +0.003..0.005 | CV14 | <= 0.3 % |
| Gaia DR2 (revised curves, energy weighting as SVO flags them), O94, 6000 K [Fe/H] -2: G / BP / RP | 2.742 / 3.405 / 2.026 | CV18 fit 2.743 / 3.407 / 2.029 | <= 0.15 % |
| same, [Fe/H] +0.2 (p02), 6000 K | 2.711 / 3.339 / 2.032 | CV18 ([Fe/H] +0.2) 2.721 / 3.351 / 2.035 | -0.4 % |
| Gaia DR2 curves lambda-weighted (wrong for these SVO curves) | G 2.566 | CV18 2.743 | -6.5 %: the weighting matters for G |
| SF11 Table 6 (F99 R_V 3.1, N=0.78), 7000 K log g 4.5 [M/H] -1, if E_F99,nom = 0.78 x 1.2524 / k_F99(1 um) = 0.836 E_SFD | F606W 2.345, F814W 1.452 | SF11 2.471, 1.526 | -5 % in every band |

- The SF11 mismatch is a pure normalisation (band ratios agree: F606W/F814W 1.615 vs 1.619): SFD's E(B-V) is defined on
  their elliptical-galaxy template (Landolt B-V of that SED = 1 per unit E_SFD), so SFD's 1 um extinction per E_SFD is not
  the monochromatic O94 1.2524. Solving for the normalisation that reproduces SF11's ACS F606W and F814W entries gives
  **E_F99,nom = 0.880 E_SFD** (F606W 0.881, F814W 0.879; Bessell V/B give 0.89, with filter-curve differences vs Landolt).
  So SF11 Table 6 corresponds to F99 nominal E(B-V) = 0.880 E_SFD, and to a 7000 K star's own Landolt E(B-V) = 0.884 E_SFD;
  the headline "E(B-V) = 0.86 E(B-V)_SFD" is 2 % lower than the Table 6 normalisation (rounding/definition; S10 value).
- My F99 implementation: k_F99(1 um) = 1.168, k(5470 A) = 3.055 (F99 anchor value); shape validated through SF11 band ratios.
  CCM89 and O94 validated to <= 0.3 % against MIST and CV14, i.e. the laws, filters and integration are right.

## 3. Own results for ACS/WFC F606W, F814W (grid `L0_scripts/run_grid.py` -> `grid_ext.csv`, analysis `analyze_grid.py` -> `analyze_grid.out`)
Notation: E = nominal E(B-V) of the law (A_V,nom = R_V E); E_own = A_B - A_V of the star itself (Bessell 1990 B, V);
E(V-I) = A_V - A_I (Bessell V, I_C). ATLAS9 [alpha/Fe] +0.4 for [Fe/H] <= -0.5.

### 3a. Law and R_V, GC turnoff (Teff 5750-6500 K, log g 4.0, [Fe/H] -2.0..-0.5), E = 0.10: mean [min-max]
| law | R_V | A606/E | A814/E | E68/E | **R = A606/E68** | E_own/E | E(V-I)/E | **E68/E(V-I)** | **E68/E_own** | **A606/E_own** | (A606-A_V)/E |
|---|---|---|---|---|---|---|---|---|---|---|---|
| CCM89 | 2.9 | 2.689 | 1.711 | 0.978 | 2.750 [2.738-2.764] | 0.960 | 1.223 | 0.799 | 1.018 | 2.801 | -0.238 |
| CCM89 | 3.1 | 2.880 [2.867-2.891] | 1.866 | 1.014 [1.004-1.022] | 2.840 [2.828-2.855] | 0.961 [0.937-0.975] | 1.266 | 0.801 | 1.055 [1.047-1.071] | 2.997 [2.964-3.059] | -0.246 |
| CCM89 | 3.3 | 3.071 | 2.021 | 1.050 | 2.924 [2.912-2.940] | 0.962 | 1.309 | 0.802 | 1.092 | 3.194 | -0.253 |
| O94 | 2.9 | 2.687 | 1.735 | 0.953 | 2.821 [2.807-2.837] | 0.930 | 1.202 | 0.793 | 1.025 | 2.890 | -0.246 |
| O94 | 3.1 | 2.878 [2.865-2.889] | 1.888 | 0.990 [0.980-0.999] | 2.907 [2.893-2.924] | 0.932 [0.914-0.942] | 1.247 | 0.794 | 1.063 [1.054-1.072] | 3.089 [3.065-3.134] | -0.254 |
| O94 | 3.3 | 3.069 | 2.041 | 1.028 | 2.986 [2.972-3.003] | 0.934 | 1.291 | 0.796 | 1.101 | 3.286 | -0.261 |
| F99 | 2.9 | 2.574 | 1.587 | 0.987 | 2.608 [2.593-2.626] | 0.966 | 1.281 | 0.770 | 1.021 | 2.664 | -0.289 |
| **F99** | **3.1** | **2.769 [2.754-2.782]** | **1.728** | **1.041 [1.029-1.051]** | **2.661 [2.646-2.678]** | 0.966 [0.948-0.977] | 1.340 | **0.777 [0.771-0.782]** | **1.077 [1.066-1.086]** | **2.865 [2.843-2.906]** | -0.294 |
| F99 | 3.3 | 2.964 | 1.869 | 1.095 | 2.708 [2.694-2.724] | 0.967 | 1.399 | 0.782 | 1.132 | 3.067 | -0.299 |

Wider TO+SGB box (Teff 5000-7000, log g 3.5-4.5, [Fe/H] -2.5..-0.5), R_V 3.1: R = 2.844 [2.810-2.889] CCM89, 2.911
[2.872-2.963] O94, 2.666 [2.625-2.720] F99; E68/E = 1.011 [0.981-1.035] / 0.987 [0.955-1.012] / 1.037 [0.998-1.067].

### 3b. Teff dependence (F99 and CCM89, R_V 3.1, [Fe/H] -1.5 a+0.4, log g 4.0, E 0.10)
| Teff | F99 A606/E | F99 E68/E | F99 R | F99 E68/E_own | CCM A606/E | CCM E68/E | CCM R |
|---|---|---|---|---|---|---|---|
| 5000 | 2.725 | 1.007 | 2.705 | 1.075 | 2.842 | 0.989 | 2.874 |
| 5500 | 2.747 | 1.024 | 2.682 | 1.073 | 2.861 | 1.002 | 2.856 |
| 6000 | 2.765 | 1.038 | 2.663 | 1.072 | 2.877 | 1.012 | 2.842 |
| 6500 | 2.782 | 1.051 | 2.647 | 1.078 | 2.891 | 1.022 | 2.829 |
| 7000 | 2.798 | 1.064 | 2.631 | 1.088 | 2.905 | 1.031 | 2.817 |
- dA606/dTeff ~ +0.0037 per 100 K, dE68/dTeff ~ +0.003 per 100 K, dR/dTeff ~ -0.004 per 100 K; log g 3.5 vs 4.0: <= 0.003.
  The TO-to-SGB range of one cluster (5500-6500 K) spans E68 +-1.3 %, R +-0.7 %: a constant colour shift is adequate at E <= 0.2.

### 3c. [Fe/H] and alpha (F99 R_V 3.1, 6250 K log g 4.0, E 0.10)
[Fe/H] -2.5 -> +0.5: A606 2.774 -> 2.766, E68 1.045 -> 1.034, R 2.653 -> 2.674 (per nominal E: negligible, <= 1 %).
Per own E(B-V) it matters more because E_own/E drops with metallicity (0.977 at -2.5, 0.953 at 0.0, 0.941 at +0.5):
E68/E_own 1.070 -> 1.098. [alpha/Fe] 0 vs +0.4 at [Fe/H] -2 and -1: <= 0.002 in every ratio.

### 3d. Non-linearity in E (6250 K log g 4.0 [Fe/H] -1.5; SGB 5500 K log g 3.5), R_V 3.1
| law | E | A606/E | E68/E | R | E68/E_own | E68/E (SGB) | R (SGB) |
|---|---|---|---|---|---|---|---|
| CCM89 | 0.01 | 2.890 | 1.020 | 2.833 | 1.049 | 1.005 | 2.852 |
| CCM89 | 0.10 | 2.884 | 1.017 | 2.835 | 1.050 | 1.002 | 2.855 |
| CCM89 | 0.20 | 2.877 | 1.014 | 2.839 | 1.051 | 0.999 | 2.858 |
| CCM89 | 0.50 | 2.857 | 1.003 | 2.847 | 1.053 | 0.989 | 2.866 |
| O94 | 0.01 | 2.889 | 0.997 | 2.897 | 1.062 | 0.981 | 2.920 |
| O94 | 0.20 | 2.875 | 0.990 | 2.905 | 1.057 | 0.974 | 2.927 |
| F99 | 0.01 | 2.782 | 1.051 | 2.647 | 1.079 | 1.031 | 2.673 |
| F99 | 0.10 | 2.774 | 1.045 | 2.655 | 1.074 | 1.025 | 2.681 |
| F99 | 0.20 | 2.764 | 1.038 | 2.664 | 1.069 | 1.018 | 2.689 |
| F99 | 0.50 | 2.736 | 1.017 | 2.690 | 1.053 | 0.999 | 2.715 |
- From E = 0.01 to 0.20 the per-E ratios fall by 0.4-0.6 % (A606) and 0.7-1.3 % (E68); R rises by <= 0.7 %. Over the
  GC range (E <= 0.2) this is < 0.003 mag in E68 and < 0.006 mag in A606: negligible. MIST gives the same size
  (A3 file, 6250 K: A606/E 2.890 / 2.885 / 2.879 at Av 0.1 / 0.3 / 0.6).

### 3e. Giants: own E(B-V) of the stars a literature E(B-V) is often measured on (R_V 3.1, E 0.10)
| law | [Fe/H] | E_own/E at 4500 K log g 2.0 | 4750 K log g 2.5 | TO 6000 K log g 4.0 | E68(TO)/E_own(4500 K giant) |
|---|---|---|---|---|---|
| CCM89 | -2.0 | 0.896 | 0.915 | 0.968 | 1.131 |
| CCM89 | -1.5 | 0.889 | 0.907 | 0.963 | 1.138 |
| CCM89 | -1.0 | 0.878 | 0.897 | 0.956 | 1.151 |
| CCM89 | -0.5 | 0.866 | 0.884 | 0.947 | 1.166 |
(F99 rows in `analyze_grid.out` T1.) Integrated-light or RGB-based E(B-V) (giant-dominated) are ~7 % smaller than the
TO stars' own E(B-V) for the same dust, and ~11 % smaller than the nominal value.

F99 R_V 3.1: E_own/E at 4500 K log g 2.0 = 0.917 / 0.911 / 0.903 / 0.894 ([Fe/H] -2.0 / -1.5 / -1.0 / -0.5), vs TO (6000 K)
0.973 / 0.969 / 0.963 / 0.955; so E68(TO)/E_own(giant) = 1.133 / 1.139 / 1.148 / 1.159 (F99), same as CCM89 to <= 1 %.

## 4. NGC 6791 (Gaia G, BP, RP; [Fe/H] +0.3; turnoff 5600-6000 K)
Own synphot (`L0_scripts/gaia_6791.py` -> `gaia_6791.out`): [Fe/H] +0.3 = linear interpolation of ATLAS9 p02 and p05
(scaled solar), E_nom 0.15; DR2 = Evans et al. 2018 revised curves (SVO GAIA2r, energy weighting as SVO flags them,
validated against CV18 in section 2); EDR3 = Riello et al. 2021 curves (SVO GAIA3, photon).

| source / law | Teff (log g) | A_G/E | A_BP/E | A_RP/E | E(BP-RP)/E | scale of E |
|---|---|---|---|---|---|---|
| own CCM89 R_V 3.1, DR2 | 5500 (4.0) | 2.618 | 3.268 | 2.006 | 1.262 | nominal |
| own CCM89, DR2 | 5750 (4.0) | 2.654 | 3.299 | 2.012 | 1.287 | nominal |
| own CCM89, DR2 | 6000 (4.0) | 2.689 | 3.328 | 2.018 | 1.311 | nominal |
| own O94 R_V 3.1, DR2 | 5750 (4.0) | 2.659 | 3.296 | 2.024 | 1.272 | nominal |
| own F99 R_V 3.1, DR2 | 5500 / 5750 / 6000 | 2.501 / 2.539 / 2.576 | 3.189 / 3.221 / 3.251 | 1.861 / 1.866 / 1.871 | 1.328 / 1.355 / 1.380 | nominal |
| own F99 R_V 2.9 / 3.3, DR2 | 5750 | 2.364 / 2.714 | 3.022 / 3.420 | 1.716 / 2.017 | 1.306 / 1.403 | nominal |
| own F99 R_V 3.1, EDR3 | 5750 | 2.542 | 3.202 | 1.853 | 1.349 | nominal |
| own CCM89, EDR3 | 5750 | 2.659 | 3.283 | 1.998 | 1.285 | nominal |
| own CCM89 / O94 / F99, DR2, per the TO star's own E(B-V) | 5750 | 2.912 / 2.973 / 2.737 | | | 1.412 / 1.422 / 1.460 | own (E_own/E_nom = 0.911 / 0.895 / 0.928) |
| CV18 fit (O94/CCM, MARCS, log g 4.1), [Fe/H] +0.3 (fit range <= +0.25) | 5600 / 5800 / 6000 | 2.667 / 2.694 / 2.720 | 3.305 / 3.328 / 3.349 | 2.028 / 2.032 / 2.035 | 1.277 / 1.296 / 1.313 | nominal |
| **CV18 mean <R_zeta> (= the code)** | 5250-7000, [Fe/H] -2..+0.25 | **2.740** | **3.374** | **2.035** | **1.339** | nominal |
| Babusiaux+2018 Table 1 (DR2, FM07, A0 = 3.1 E), E 0.15 | (BP-RP)_0 0.80 / 0.90 | 2.571 / 2.525 | 3.288 / 3.256 | 1.832 / 1.824 | 1.456 / 1.432 | A0/3.1 |
| Gaia EDR3 law (F19, solar), MainSequence fit, A0 = 0.465 | 5500 / 5750 / 6000 (TeffNorm) | 2.634 / 2.672 / 2.707 | 3.275 / 3.299 / 3.323 | 1.994 / 2.002 / 2.008 | 1.281 / 1.297 / 1.315 | A0/3.1 |
| Gaia EDR3 law, HRDTop fit | 5750 | 2.676 | 3.302 | 2.003 | 1.299 | A0/3.1 |
| MIST (A3 file, CCM89, [Fe/H] +0.25), converted to nominal | 5500 / 6000 | 2.64 / 2.71 | | | 1.278 / 1.325 | nominal (file values are per own E) |

- Non-linearity (F99, 5750 K, DR2): A_G/E 2.569 / 2.554 / 2.539 / 2.525 and E(BP-RP)/E 1.367 / 1.361 / 1.355 / 1.348 at
  E = 0.05 / 0.10 / 0.15 / 0.20: -1.5 % in A_G over 0.05-0.20, i.e. <= 0.005 mag at E ~ 0.15.
- Red-clump/RGB (4750 K, log g 2.5) differs strongly: E(BP-RP)/E 1.18 (CCM) / 1.23 (F99), A_G/E 2.49 / 2.37 (the
  broad G band); the turnoff values above are the ones that set the fit (the code applies one constant to all stars).
- (A_V - A_G)/E at the TO (5750 K): CCM 0.460, O94 0.460, F99 0.510 (Bessell V); so (m-M)_V = DM_G + (0.43-0.54) E
  for the true coefficients, vs +0.36 E (3.1 - 2.740) assumed in A3 F10.
- **Code values**: 2.740 / 3.374 / 2.035 are exactly the CV18 Table mean <R_zeta> (Gaia DR2, per nominal E(B-V), averaged
  over 5250-7000 K and [Fe/H] -2.0..+0.25). They are not Teff-specific: at the NGC 6791 turnoff CV18's own fit gives
  A_G 2.67-2.72 and E(BP-RP) 1.28-1.31 per nominal E(B-V) (code too high by ~1-3 % in A_G and ~2-5 % in E(BP-RP)).
  The law matters more than the Teff: F99 gives E(BP-RP)/E = 1.33-1.38 (code within 1 %) but A_G/E = 2.50-2.58
  (code 7 % high). The code comment "Gaia Collaboration et al. (2018)" and Dufresne et al. 2026's "Gaia DR3 extinction
  coefficients" are both wrong attributions; the Babusiaux et al. 2018 (Gaia Collaboration) formula gives a different set
  (A_G 2.53-2.57, E(BP-RP) 1.43-1.46 per A0/3.1).
- Consequence for the fit (since DM is the apparent G modulus and the E axis is defined by E(BP-RP) = 1.339 E):
  the fitted E converts to E(BP-RP)_fit = 1.339 E_fit, to a nominal E(B-V) = E_fit x 1.339 / (1.29 +- 0.04) =
  (1.04 +- 0.03) E_fit (CCM/O94/CV18/EDR3) or x 0.99 (F99), and to the TO stars' own E(B-V) = E_fit x 1.339 / (1.42-1.46) =
  (0.93 +- 0.02) E_fit.
  The scale-free quantity is R_G = A_G/E(BP-RP) (the analogue of R for ACS): mu0 = DM_G - R_G x E(BP-RP)_fit, with
  E(BP-RP)_fit = 1.339 E_fit. R_G at the TO (5750 K): CCM89 2.062, O94 2.090, CV18 fit 2.080, EDR3/F19 2.060,
  F99 1.874, Babusiaux/FM07 1.766 (C0 0.8); the code's implicit R_G = 2.740/1.339 = 2.046. So the code's true modulus
  mu0 = DM_G - 2.740 E_fit is right to <= 0.02 x E(BP-RP) for CCM/O94/CV18/F19, and too small by 0.17-0.28 x E(BP-RP)
  (0.04-0.07 mag at E_fit 0.183) if F99 or FM07 is the true law.

## 5. E(B-V) scales and what a literature value means
1. **Nominal vs own.** An extinction law's E(B-V) ("nominal", A_V = R_V E) is defined for early-type stars (CV14 l.712-723,
   l.2150-2160). The same dust gives a GC turnoff star (6000 K, [Fe/H] -1.5) its own B-V excess E_own = 0.963 E (CCM89),
   0.934 (O94), 0.969 (F99); a 4500 K giant 0.89 (CCM) / 0.91 (F99); solar-metallicity 6000 K 0.945-0.95 (section 3).
   CV14's worked example gives 0.91 at [Fe/H] -0.8, 5950 K, E 0.6. So "E68 per E(B-V)" depends on which E(B-V):
   E68/E_nom = 1.014 (CCM) / 0.990 (O94) / 1.041 (F99); E68/E_own(TO) = 1.055 / 1.063 / 1.077; E68/E_own(giant) ~ 1.14.
   **R = A606/E68 does not depend on the E(B-V) scale**, only on the law and R_V (and weakly on Teff).
2. **SFD raw vs SF11.** SF11 (abstract, l.52, l.443): E(B-V)_true = 0.86 E(B-V)_SFD, and Table 6 gives A_b per E_SFD
   directly (F99, R_V 3.1, N = 0.78, 7000 K). My reproduction of Table 6 (section 2) shows that its normalisation is
   E_F99,nom = 0.880 E_SFD, i.e. a 6000 K metal-poor TO star's own E(B-V) = 0.880 x 0.966 = **0.85 E_SFD** (consistent
   with the 0.86). For TO stars: **A606 = 2.44 E_SFD, A814 = 1.52 E_SFD, E68 = 0.916 E_SFD** (F99 nominal x 0.880; SF11's
   own 7000 K entries are 2.471 / 1.526 / 0.945). Systematic: SF11 l.404 "stars with E(B-V)_SFD < 0.1 prefer a larger
   normalization than other stars by ~10 %"; l.408 "an overall 10 % variation in the overall normalization" over the sky;
   l.284 a 4 % difference between their two methods. So for low-reddening halo GCs the map factor is 0.86-0.95 (0.88 +- 0.05)
   and E68 = (0.92 +- 0.05) E_SFD. Raw SFD values must never be used as E68 or as E(B-V) without this factor (raw x 1.0
   overestimates E68 by ~9 %, ~0.01 mag at E_SFD 0.1). Other recalibrations (e.g. Schlafly et al. 2014/2016, Casagrande
   et al. 2019 SkyMapper) were not read here: unverified.
3. **Harris 2010 E(B-V)** (`mwgc.dat` column "(4) Foreground reddening"; Harris 2010 arXiv:1012.3224 text has no
   description of the reddening method; the Harris 1996 AJ 112, 1487 description of the sources and the ~10 % error was not
   read here: unverified). The values are compilations of colour-excess measurements (integrated colours, CMD/RGB
   colours, some maps), i.e. Johnson B-V excesses measured on cluster light, giant-dominated: E68 = 1.05-1.14 times them
   (1.05 if they behave as TO-own or nominal values, 1.14 if as giant-own). Adopt **E68 = (1.07 +- 0.05) E(B-V)_Harris**.
4. **Spectroscopic E(B-V)** (observed colour minus colour predicted from a spectroscopic Teff, usually RGB stars):
   own E(B-V) of the giants used -> E68 = (1.14 +- 0.03) E(B-V)_spec for 4500-4750 K giants; (1.07 +- 0.02) if TO/SGB stars.
5. **Genuine E(V-I)** (Johnson-Cousins V - I_C): E68/E(V-I) = 0.801 (CCM89), 0.794 (O94), 0.777 (F99) at the TO (own grid,
   Bessell 1990 curves); CV14 fit 0.805-0.818 (Bessell & Murphy 2012 curves); SF11 Table 6 Landolt 0.764 (7000 K);
   MIST 0.820-0.825 (A3, CCM89). Adopt **E68 = (0.79 +- 0.025) E(V-I)** (the range comes from the law and from which I_C
   realisation the E(V-I) was measured in). This is the only case where the ~0.8 factor applies.
6. **(m-M)_V -> mu606**: mu606 = (m-M)_V + (A606 - A_V) E = (m-M)_V - 0.246 E_nom (CCM) / -0.254 (O94) / -0.294 (F99)
   (Bessell V; per own E: -0.256 / -0.273 / -0.304). Adopt mu606 = (m-M)_V - (0.28 +- 0.03) E(B-V).

## 6. Comparison of R and E68/E(B-V) across all sources (GC turnoff, R_V 3.1)
| source | law | E scale | A606/E | A814/E | E68/E | R | read |
|---|---|---|---|---|---|---|---|
| own, 6000 K [Fe/H] -1.5 | F99 | nominal | 2.765 | 1.727 | 1.038 | 2.663 | computed |
| own | F99 | own TO | 2.854 | 1.782 | 1.072 | 2.663 | computed |
| own | CCM89 | nominal | 2.877 | 1.864 | 1.012 | 2.842 | computed |
| own | O94 | nominal | 2.875 | 1.886 | 0.988 | 2.908 | computed |
| CV14 Table (fit, 6000 K [Fe/H] -1.5) | O94 | nominal | 2.875 | 1.883 | 0.991 | 2.900 | LaTeX + PDF |
| MIST (A3 file, 6000-6500 K) | CCM89 | nominal (Av/3.1) | 2.878-2.892 | 1.858-1.864 | 1.019-1.029 | 2.815 | file (A3) |
| Sirianni+05 Table 14, G2V | CCM89 | A(V)/3.1 | 2.809 | 1.825 | 0.984 | 2.855 | LaTeX |
| SF11 Table 6 (7000 K) | F99 | per E_SFD | 2.471 | 1.526 | 0.945 | 2.615 | LaTeX |
| own, SF11 normalisation, TO | F99 | per E_SFD | 2.44 | 1.52 | 0.916 | 2.66 | computed |

R_V 2.9 / 3.3 (own, TO): F99 R = 2.608 / 2.708, CCM89 2.750 / 2.924, O94 2.821 / 2.986. Teff 5000-7000 K: F99 R 2.70-2.63.
SF11 (l.307, 445, 464) find the SDSS colour-excess ratios demand F99 over CCM89/O94; our R is set by the curve between 0.6
and 0.8 um, the region of their r-i test, where CCM89 and F99 differ by 7 % in R.

## 7. Recommendations (ACS/WFC F606W, F814W; GC turnoff/SGB; values +- systematic, 1 sigma)
Baseline law: **Fitzpatrick 1999, R_V = 3.1** (preferred by SF11's SDSS colour-excess tests), R_V 2.9-3.3 and the
CCM89/O94 alternatives folded into the systematic. Non-linearity (E <= 0.2), Teff (5000-7000 K), log g and [Fe/H]
(-2.5..-0.5) effects are each <= 1.5 % and are included.

| quantity | value | systematic | what it covers |
|---|---|---|---|
| **R = A606/E68** (scale-free) | **2.68** | **+- 0.10** | F99 2.66 (R_V 2.9-3.3: 2.61-2.71; Teff 5000-7000: 2.70-2.63); CCM89 2.84 (+1.6 sd), O94/CV14 2.90 (+2.2 sd) |
| (a) Johnson E(B-V) (measured B-V excess of cluster stars, or a law-nominal value): E68/E | **1.06** | +- 0.04 | nominal F99 1.04, CCM 1.01, O94 0.99; TO-own F99 1.077, CCM 1.055; giant-own 1.14 (use 1.14 +- 0.03 if the value is RGB/spectroscopic) |
| (a) A606/E(B-V) | **2.84** | +- 0.12 | = R x E68/E; direct values 2.77 (F99 nom.) - 2.88 (CCM/O94/CV14/MIST nom.) - 2.99 (CCM own) |
| (a) A814/E(B-V) | 1.78 | +- 0.10 | = A606 - E68 |
| Harris 2010 E(B-V): E68/E | 1.07 | +- 0.05 | compilation of measured excesses on giant-dominated light (section 5.3) |
| (b) SFD map value E_SFD: E68/E_SFD | **0.92** | +- 0.05 | F99 x 0.880 (SF11 Table 6 normalisation); 0.89 with the headline 0.86; up to 1.0 if the +10 % low-E normalisation applies |
| (b) A606/E_SFD | **2.44** | +- 0.14 | SF11 Table 6 2.471 at 7000 K; 2.44 at the TO |
| (b) E(B-V)_true / E_SFD | **0.86** (headline) / 0.88 (Table 6, F99 nominal) | +- 0.05 | SF11 l.404/408 normalisation varies 10 % over the sky and is ~10 % higher at E_SFD < 0.1 |
| (c) genuine E(V-I): E68/E(V-I) | **0.79** | +- 0.025 | F99 0.777, O94 0.794, CCM 0.801, SF11 0.764, CV14 0.81, MIST 0.82 |
| (c) A606/E(V-I) | 2.12 | +- 0.10 | = R x 0.79 |
| (m-M)_V -> mu606 | mu606 = (m-M)_V - 0.28 E(B-V) | +- 0.03 E | A606 - A_V = -0.25 (CCM/O94) .. -0.30 (F99) |

**Implied true modulus: mu0 = mu606 - R E68 with R = 2.68 +- 0.10.** The audit used R = 2.815 (MIST/CCM89): the change is
+0.135 E68 in mu0, i.e. +0.016 mag for M55 (E68 ~ 0.12), +0.011 for M15 (0.08), <= 0.004 for E68 <= 0.03 (NGC 4147, 5053,
5466, M30, 47 Tuc). The R systematic (+-0.10) is worth +-0.012 mag at E68 0.12; the reddening value itself (+-0.02 in
E68 -> +-0.054 mag in mu606 at fixed mu0) matters far more than the coefficients.
For the forward direction (literature mu0, E(B-V) -> box centre): E68 = 1.06 E(B-V) (or 0.92 E_SFD, 0.79 E(V-I)) and
mu606 = mu0 + 2.68 E68 (= mu0 + 2.84 E(B-V)); the audit's A606 = 2.885 E(B-V), E68 = 1.025 E(B-V) differ by -0.045 E and
+0.035 E (<= 0.005 mag for E(B-V) <= 0.12): the audit's box conversions stand.

**NGC 6791 (Gaia, TO 5750 K, [Fe/H] +0.3), per nominal E(B-V):** A_G = 2.65 +- 0.08, A_BP = 3.29 +- 0.06,
A_RP = 2.00 +- 0.06, E(BP-RP)/E = 1.30 +- 0.04 (CCM89/O94/CV18 fit/Gaia EDR3-F19 agree within 1 %; F99 gives
2.54 / 3.22 / 1.87 / 1.355, FM07 (Babusiaux 2018) 2.57 / 3.29 / 1.83 / 1.46: the spread is the law). Per the TO stars' own
E(B-V): E(BP-RP)/E_own = 1.43 +- 0.03, A_G/E_own = 2.9 +- 0.1. R_G = A_G/E(BP-RP) = 2.06 +- 0.03 (CCM/O94/CV18/F19; F99
1.87). The code's 2.740 / 3.374 / 2.035 = CV18 Table mean <R_zeta> (Gaia DR2, nominal, 5250-7000 K, [Fe/H] -2..+0.25), not
TO-specific; its implicit R_G = 2.046 is fine, but its E axis is E(BP-RP)/1.339, i.e. 1.04 x a nominal E(B-V) or 0.93 x the
TO stars' own E(B-V) (section 4). The A3 F10 statement "E(BP-RP)/E(B-V) 1.40-1.42 vs 1.339 in the code" compared an
own-E(B-V) MIST value with a nominal-E(B-V) code value and should be read with this correction.


JSON written: lit_boxes/L0_conversions.json (recommended coefficients, tables, sources).

END OF REPORT
