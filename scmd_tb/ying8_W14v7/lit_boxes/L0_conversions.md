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

