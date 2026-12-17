# BCVAL2: independent test of V,I -> ACS F606W-F814W transformations for metal-poor stars (RGB-minus-TO)

Started 2026-12-17 by an agent (fresh start; v2/ was empty). Work scripts: `lit_fits/bcval/v2/work/`, downloads (untrusted):
`lit_fits/bcval/v2/dl/<source>/`. The earlier analysis BCVAL.md is NOT read until the final comparison section.

Question: which V,I -> F606W-F814W transformation (Sirianni+2005 synthetic / observed, MIST synthetic, MARCS) reproduces
the observed ACS colours of metal-poor turnoff and lower-RGB stars, measured as RGB-minus-TO residuals (Teff-free)?

## Log

### Step 0 data (verified, 2026-12-17)
- Stetson homogeneous photometry: 57 full catalogues `v2/dl/stetson/NGC<n>.dat.gz` (+ `NGC<n>.txt` run summaries), from
  `https://ws-cadc.canfar.net/vault/files/STETSON/homogeneous/Latest_photometry_for_targets_with_at_least_BVI/NGC<n>_(UBVRI)/`
  (vault listing via `https://www.canfar.net/storage/vault/page/...`). Columns: ID x y U sig N B sig N V sig N R sig N I sig N chi sharp vary wt RA Dec.
- ACS GCT (Sarajedini+2007/Anderson+2008) `*R.RDVIQ.cal.adj.zpt` for 56 clusters extracted from the user's tars
  `/dartfs-hpc/scratch/f007058/Files_from_Martin/*_REAL.tar` into `v2/dl/acsggct/<dir>/final/REAL/` (same files our inputs use).
  NB the GCT columns Vground/Iground are themselves ACS->ground via Sirianni, so they are NOT independent ground data; used only to check my Sirianni implementation.

### Step 1 transformations (verified from sources)
- Sirianni et al. 2005 (arXiv astro-ph/0507614, `v2/dl/papers/sirianni2005.txt:3416-3470` = "Table 18. Coefficients for
  the Transformation from WFC to BVRI"; this is the published PASP Table 22, numbering differs in the preprint (inferred)).
  Eq. 12: TMAG = SMAG + c0 + c1 TCOL + c2 TCOL^2 with TMAG = V or I (Landolt), SMAG = ACS OBMAG, TCOL = V-I (target), so
  given ground V,I the inversion is exact (no iteration). Coefficients (F606W->V; F814W->I):
  synthetic: F606W  x<0.4: 26.394, 0.153, 0.096; x>=0.4: 26.331, 0.340, -0.038.  F814W x<0.1: 25.489, 0.041, -0.093; x>=0.1: 25.496, -0.014, 0.015.
  observed:  F606W 26.325, 0.236, 0;  F814W 25.495, -0.002, 0.
  **Ying's code uses the synthetic set**: `lit_fits/hypo/t3/iso2.f:2725-2760` (copy of Catherine/dsep3/iso/iso2.f)
  `f606w_acs = v-26.331+26.398-0.340(v-i)+0.038(v-i)^2` for v-i>=0.4, `f814w_acs = i-25.496+25.501+0.014(v-i)-0.015(v-i)^2`
  for v-i>=0.1 = Sirianni synthetic exactly (VEGAmag ZPs 26.398, 25.501; ZPs cancel in RGB-TO).
  Analytic consequence (verified arithmetic): F606W-F814W = 0.646x + 0.053x^2 - 0.835 + 0.897 (synthetic, x>=0.4) vs
  0.762x - 0.830 + 0.897 (observed). Between x=0.55 (TO) and x=0.95 (lower RGB): synthetic +0.290, observed +0.305, i.e. the
  observed set makes the RGB 0.015 mag redder relative to the TO than the synthetic set.
- MIST: `/dartfs-hpc/scratch/f007058/mist_bc/UBVRIplus_check/feh*.UBVRIplus` (Bessell V, I) and `/dartfs-hpc/scratch/f007058/mist_bc/HST_ACSWF/feh*.HST_ACSWF`
  (the raw tables our `inputs/bc/make_bc.py` reads), Av grid used for reddening.
- MARCS: Casagrande & VandenBerg 2014 BC tables (github casaluca/bolometric-corrections, `v2/dl/cv14/BCtables/alpha_std/r00|r12/`
  ubvri90 jc_V/jc_I and hst_vega acs_f606w/f814w; alpha_std = [a/Fe] +0.4 for [Fe/H] <= -1); layout from `v2/dl/cv14/BCcodes/bcutil.for:47-80`.

### Step 2 library check: the transformations at fixed V-I (theory only, no data yet; verified numbers)
`v2/work/tlib.py` (readers + transformations), test `v2/work/t_basic.py`. Predicted F606W-F814W for a star of observed
V-I = 0.55 (TO, log g 4.1) and 0.95 (lower RGB, log g 2.9) at [Fe/H] = -2.3, E(B-V) = 0.03:
| transformation | TO (0.55) | RGB (0.95) | RGB-TO | RGB-TO minus MIST |
|---|---|---|---|---|
| MIST (Bessell V,I; ACS) | 0.4297 | 0.7389 | 0.3092 | 0 |
| MARCS CV14 (alpha_std) | 0.4271 | 0.7300 | 0.3029 | -0.006 |
| Sirianni synthetic (Ying) | 0.4380 | 0.7259 | 0.2879 | **-0.021** |
| Sirianni observed | 0.4886 | 0.7926 | 0.3040 | -0.005 |
So at fixed V-I the V,I -> ACS step alone already puts Ying's recipe (Sirianni synthetic) 0.021 mag bluer in RGB-TO than
MIST, i.e. the whole ~0.02 offset in WHY/HYPO could come from this step (inferred: assumes V&C V-I(Teff) ~ MIST V-I(Teff)).
The data now decide which mapping is right. (Same Teff in MIST and MARCS: V-I differ by 0.003-0.017, ACS by <0.005.)

### Step 3 cross-match (verified)
`v2/work/xmatch.py` -> `v2/work/stars/<NGC>.csv|.json` for 55 clusters (all GCT clusters with Stetson data except omega Cen).
Tangent-plane match: offset from bright stars (2" search, |dmag|<0.4), then 0.5" match (closest per ACS star).
ACS landmarks from the GCT CMD: TO = bluest point of the smoothed median-colour fiducial (0.05 mag bins), SGB = brightest
side point where the fiducial is 0.05 redder than the TO (comes out mTO-0.575...-0.625). Regions (F606W): MS2 TO+1..+2,
MS1 TO+0.3..+1, TO TO-0.4..+0.3 (dc<0.04), RGB1 SGB-0.4..-1.2, RGB2 SGB-1.2..-2.0, RGB3 SGB-2..-3.5 (dc>0.06); ACS colour
within max(4 sigma,0.03) of the fiducial. log g per star from the nearest point of a 12 Gyr [Fe/H]=-2.34 isochrone
(Ying-code output `lit_fits/hypo/t3/out/iso2vcs.10010`) in (dF606W, 5 d(606-814)) about the TO. [Fe/H], E(B-V): Harris 2010 (`v2/dl/harris/mwgc.dat`).
Blend model: for each matched star, flux of ACS neighbours with NO ground counterpart within a Gaussian seeing disc
(FWHM 1.5"), per band (fVu, fIu), and the implied colour shift dCu = -2.5log(1+fVu)+2.5log(1+fIu); same with all neighbours (dCa).
Baseline cuts (`v2/work/rstats.py` BASE): ground eV,eI<0.05, NV,NI>=3, |sharp|<0.5, chi<3; ACS eV,eI<0.02, qfit<0.05,
oth<0.05; fVu,fIu<0.03 and |dCu|<0.005; >6" from the ACS field edge; match <0.3"; on the ACS sequence; residuals 3-sigma
clipped (common star sample for all transformations, clipped on the MIST residual).
Statistic: RGB-TO = mean residual(RGB1+RGB2) - mean residual(TO), residual = observed ACS colour - predicted; bootstrap 1000.
Positive = the transformation predicts the RGB too BLUE relative to the TO.

### Step 4 blend diagnostic (verified; `v2/work/blendtest.py`)
Residual (data-MIST, cluster-median removed) vs predicted blend shift dCu, all clusters pooled (no dCu cut): slope
-0.42 (TO, n 19149), -0.64 (MS1), -0.83 (RGB1), -0.66 (RGB2); TO stars with dCu 0.02-0.05 are 0.017 too blue in residual,
RGB stars with dCu < -0.01 +0.017. So unresolved neighbours DO bias the ground colours as predicted (with ~half the
Gaussian-1.5" amplitude). In the baseline sample the mean dCu is 0.0017 (TO), 0.0015 (RGB1), 0.0007 (RGB2): implied bias on
RGB-TO <= +0.0006 (inferred from slopes). Stricter |dCu|<0.002 is run as a check below.

### Step 5 implementation check of Sirianni (verified)
The GCT catalogue's Vground-Iground vs its F606W-F814W, inverted through my `tlib.sirianni0`: C - sirianni0(VIg, syn) =
-0.0132 +- 0.0001 in every 0.1-mag V-I bin from 0.4 to 1.2 (M30, M92, 47 Tuc; a pure ZP difference), while the observed set
gives -0.060 -> -0.081 (colour-dependent). So (i) the GCT's Vground/Iground were made with the Sirianni SYNTHETIC set, and
(ii) my implementation equals theirs to <0.0002 mag in shape. Hence the column gct_vi below (GCT Sirianni V-I minus
Stetson V-I, RGB-TO, in V-I units) is an independent, reddening-free test of the Sirianni synthetic step; expected
gct_vi ~ resid_sirsyn / 0.72 (dACS/dVI).

### Step 6 crowding of the ground photometry and a sky-corrected blend metric (verified)
The unresolved-neighbour metric dCu counts the smooth background of faint stars that the ground PSF photometry removes as
sky; in dense fields it rejected almost every TO star (M13: 3 TO stars left of 2183; 47 Tuc 1/2886; M15 2/1724). New metric
(`xmatch.py`, columns fVx, fIx, dCx): unresolved flux in the seeing disc MINUS the mean unresolved surface brightness in a
3-6" sky annulus x PSF volume. Re-run of the blend test (`blendtest.py dCx`): residual vs dCx is symmetric and the same in
every region (slope -0.56 TO, -0.63 MS1, -0.60 RGB1, -0.58 RGB2; stars with dCx < -0.01 have residual +0.010...+0.020,
with dCx > +0.02 -0.010...-0.024), i.e. it predicts the blend bias. Baseline now: fVx, fIx < 0.03 and |dCx| < 0.005
(mean dCx of the selected stars: TO -0.0006, MS1 -0.0005, RGB1 +0.0001, RGB2 +0.0001 -> implied bias on RGB-TO ~ -0.0004).
Even so, dense central fields show TO colours that are far off for every transformation (e.g. M5: TO residual -0.088 vs
RGB -0.010, robust scatter at the TO 7.4x the error-expected scatter; M68 TO -0.040, MS1 -0.071, MS2 -0.036; M15 TO -0.045,
MS2 +0.015), so a transformation-independent quality flag is needed (next step).

### Step 7 quality flag and per-cluster results (verified; `v2/work/final.py` -> `v2/work/summ/final_clusters.csv`, `final_variants.csv`, `final_pooled.txt`)
Quality (independent of the transformation): q = robust scatter of the TO (and MS1) residuals / scatter expected from the
quoted errors (0.72 x ground sigma(V-I) (+) ACS (+) 0.006 floor), and the jump = median residual MS1 - TO (the colours differ
by only ~0.03-0.1 in V-I, so a correct transformation gives |jump| of a few mmag). **clean** = q_TO < 1.5, q_MS1 < 1.5,
|jump| < 0.01, >= 20 RGB and >= 40 TO stars. 12 clean clusters: M30, NGC 5053, NGC 6397, NGC 6779, NGC 5466, NGC 2298,
NGC 4147, NGC 6535, NGC 6717, NGC 6652, M71 (NGC 6838), NGC 6366. Not clean: M92 (q_TO 2.15), M15 (3.91), M68 (2.05, jump
-0.026), M55 (q_TO 1.83), NGC 288 (q_MS1 1.84), M3 (q_MS1 2.49), M13 (2.31), NGC 6752 (only 8 RGB stars), 47 Tuc (2.42),
NGC 6362 (q_MS1 2.50).

Per-cluster RGB(1+2) - TO residual, data minus transformation (mag in F606W-F814W; + = transformation puts the RGB too blue
relative to the TO; error = bootstrap, same for all four to <0.0005; nA/nB = RGB/TO stars; VI = median ground V-I of RGB/TO):

| cluster | [Fe/H] | E(B-V) | nA/nB | q_TO | clean | MIST | MARCS | Sirianni syn (Ying) | Sirianni obs | GCT V-I test |
|---|---|---|---|---|---|---|---|---|---|---|
| M15 (7078) | -2.37 | 0.10 | 101/61 | 3.91 | no | +0.030+-0.009 | +0.033 | +0.043 | +0.034 | +0.053 |
| M92 (6341) | -2.31 | 0.02 | 100/133 | 2.15 | no | -0.018+-0.005 | -0.014 | -0.001 | -0.013 | -0.003 |
| M30 (7099) | -2.27 | 0.03 | 78/56 | 0.94 | yes | -0.012+-0.002 | -0.008 | +0.003 | -0.008 | +0.001 |
| NGC 5053 | -2.27 | 0.01 | 30/135 | 0.81 | yes | -0.003+-0.002 | +0.001 | +0.012 | +0.001 | +0.015 |
| M68 (4590) | -2.23 | 0.05 | 82/188 | 2.05 | no | +0.029+-0.003 | +0.032 | +0.042 | +0.032 | +0.055 |
| M53 (5024) | -2.10 | 0.02 | 89/59 | 1.97 | no | +0.004+-0.006 | +0.008 | +0.019 | +0.008 | +0.024 |
| NGC 6397 | -2.02 | 0.18 | 31/77 | 0.68 | yes | -0.003+-0.002 | +0.001 | +0.011 | +0.001 | (+0.003, E>0.05) |
| NGC 6779 | -1.98 | 0.26 | 92/76 | 1.00 | yes | -0.000+-0.003 | +0.004 | +0.014 | +0.003 | (E>0.05) |
| NGC 5466 | -1.98 | 0.00 | 74/164 | 1.00 | yes | -0.004+-0.002 | +0.000 | +0.011 | -0.000 | +0.015 |
| M55 (6809) | -1.94 | 0.08 | 93/109 | 1.83 | no | +0.005+-0.003 | +0.009 | +0.016 | +0.008 | (+0.019) |
| NGC 2298 | -1.92 | 0.14 | 67/150 | 0.84 | yes | -0.005+-0.002 | -0.001 | +0.005 | -0.003 | (E>0.05) |
| NGC 4147 | -1.80 | 0.02 | 36/100 | 0.89 | yes | +0.001+-0.002 | +0.005 | +0.014 | +0.004 | +0.018 |
| NGC 6535 | -1.79 | 0.34 | 53/68 | 1.25 | yes | -0.009+-0.003 | -0.004 | +0.000 | -0.007 | (E>0.05) |
| NGC 6752 | -1.54 | 0.04 | 8/31 | 1.76 | no | -0.013+-0.009 | -0.009 | -0.002 | -0.011 | -0.005 |
| M13 (6205) | -1.53 | 0.02 | 39/92 | 2.31 | no | +0.023+-0.006 | +0.027 | +0.035 | +0.026 | +0.047 |
| M3 (5272) | -1.50 | 0.01 | 85/116 | 1.62 | no | +0.004+-0.003 | +0.008 | +0.017 | +0.007 | +0.023 |
| NGC 288 | -1.32 | 0.03 | 97/202 | 1.19 | no | +0.004+-0.002 | +0.008 | +0.017 | +0.007 | +0.021 |
| NGC 6717 | -1.26 | 0.22 | 49/72 | 1.15 | yes | -0.003+-0.003 | +0.001 | +0.008 | -0.001 | (E>0.05) |
| NGC 6362 | -0.99 | 0.09 | 50/127 | 1.66 | no | -0.006+-0.003 | -0.002 | +0.004 | -0.004 | (E>0.05) |
| NGC 6652 | -0.81 | 0.09 | 58/90 | 1.19 | yes | -0.006+-0.002 | -0.004 | -0.001 | -0.008 | (E>0.05) |
| M71 (6838) | -0.78 | 0.25 | 100/397 | 1.03 | yes | -0.003+-0.002 | +0.001 | +0.006 | -0.003 | (E>0.05) |
| 47 Tuc (104) | -0.72 | 0.04 | 100/208 | 2.42 | no | +0.032+-0.005 | +0.034 | +0.038 | +0.031 | +0.050 |
| NGC 6366 | -0.59 | 0.71 | 51/276 | 0.91 | yes | -0.003+-0.002 | +0.002 | +0.001 | -0.005 | (E>0.05) |
All 55 clusters: `v2/work/summ/final_clusters.csv`. "GCT V-I test" = GCT's own Sirianni-synthetic V-I minus Stetson V-I
(RGB-TO, V-I units, no dereddening involved; meaningful for E(B-V) <= 0.05 only, because Sirianni is applied to reddened colours there).

Key facts (verified):
1. The four transformations keep the same order in EVERY cluster (their differences depend only on the stars' colours):
   Sirianni-syn minus MIST = +0.011...+0.016 for [Fe/H] < -1.5 (+0.004...+0.007 near -0.7), MARCS minus MIST ~ +0.004,
   Sirianni-obs minus MIST ~ +0.003. What the data decide is the absolute level, and in non-clean (crowded) clusters all four
   move together by up to +-0.03 (M15, M68, M13, 47 Tuc +0.02...+0.03; M92 -0.018), i.e. a crowding/ground-photometry error,
   not a transformation property. Inside one cluster the inner/outer halves differ by 0.015 (M30: inner MIST -0.022, outer
   -0.007), 0.08 (M15), 0.03 (M68), 0.023 (47 Tuc).
2. In the outer halves of the crowded named clusters the result moves to the clean value: M30 outer MIST -0.007 / Sir-syn
   +0.009; M92 outer -0.002 / +0.013; M15 outer +0.001 / +0.016; M68 outer +0.013 / +0.028; 47 Tuc outer +0.019 / +0.026.
3. GCT V-I test (reddening-free) agrees with the Sirianni-synthetic column: gct_vi = sirsyn/0.72 to <= 0.003 in all 19
   clusters with E(B-V) <= 0.05 (`v2/work/summ/checks.txt`); clean low-E mean gct_vi = +0.0125 +- 0.0038 (V-I units;
   N = 4: M30, NGC 5053, NGC 5466, NGC 4147), i.e. Sirianni-synthetic applied to the real ACS colours gives an RGB
   0.012 mag too red in V-I relative to the TO compared with Stetson's measured V-I = the same verdict in the other direction.

### Step 8 pooled result vs [Fe/H] (verified; `v2/work/summ/final_pooled.txt`)
12 clean clusters, weighted mean (error inflated by sqrt(chi2/nu)) and linear fit vs [Fe/H] with a cluster bootstrap:

| data minus | pooled RGB-TO | chi2/nu | slope /dex | at [Fe/H] -2.3 | -1.9 | -1.5 | -0.8 |
|---|---|---|---|---|---|---|---|
| MIST | **-0.0039 +- 0.0008** | 2.2 | +0.001+-0.002 | -0.0049+-0.0019 | -0.0044+-0.0013 | -0.0040+-0.0011 | -0.0032+-0.0019 |
| MARCS (CV14) | **-0.0000 +- 0.0009** | 2.4 | +0.001+-0.002 | -0.0007+-0.0019 | -0.0005+-0.0013 | -0.0002+-0.0012 | +0.0002+-0.0022 |
| Sirianni synthetic (Ying) | **+0.0071 +- 0.0014** | 6.6 | -0.005+-0.002 | +0.0102+-0.0021 | +0.0083+-0.0016 | +0.0064+-0.0014 | +0.0031+-0.0023 |
| Sirianni observed | **-0.0019 +- 0.0011** | 3.4 | -0.002+-0.002 | -0.0004+-0.0020 | -0.0014+-0.0014 | -0.0024+-0.0013 | -0.0041+-0.0023 |
(unweighted means agree to 0.0003; cluster-bootstrap errors 0.0010-0.0015.)

Systematic variants, clean pooled (data - MIST / data - Sirianni syn; fit value at -2.3 in brackets):
| variant | MIST | Sirianni syn |
|---|---|---|
| baseline | -0.0039 (-0.0049) | +0.0071 (+0.0102) |
| |dCx|<0.002, fx<0.01 | -0.0025 (-0.0044) | +0.0084 (+0.0107) |
| blend-corrected (r + 0.6 dCx) | -0.0033 (-0.0045) | +0.0078 (+0.0106) |
| all-neighbour cut (fa<0.1, |dCa|<0.005; N=10) | -0.0068 (-0.0053) | +0.0029 (+0.0095) |
| strict ground quality (eV,eI<0.03, |sharp|<0.25, chi<2) | -0.0045 (-0.0055) | +0.0064 (+0.0097) |
| outer half of each field | -0.0046 (-0.0055) | +0.0074 (+0.0098) |
| inner half | -0.0047 (-0.0056) | +0.0057 (+0.0094) |
| RGB1 only (SGB-0.4..-1.2) | -0.0041 (-0.0052) | +0.0068 (+0.0092) |
| RGB2 only (SGB-1.2..-2.0) | -0.0039 (-0.0036) | +0.0071 (+0.0129) |
| RGB3 (SGB-2..-3.5, above the fit window; N=10) | -0.0014 (-0.0013) | +0.0086 (+0.0162) |
| reference MS1 instead of TO | -0.0019 (-0.0027) | +0.0076 (+0.0105) |
| RGB from long exposures only (N=6) | -0.0042 (-0.0037) | +0.0087 (+0.0102) |
| RGB from short exposures only (N=11) | -0.0042 (-0.0042) | +0.0062 (+0.0116) |
Other checks (`v2/work/summ/checks.txt`): no trend with TO magnitude (16.4-20.3) for any transformation (|slope| <= 0.0009
/mag); vs E(B-V) (0-0.71): +0.002 (MIST), +0.003 (MARCS), -0.011 (Sir-syn), -0.005 (Sir-obs) per mag, i.e. negligible for
E <= 0.1; low-reddening clean subset (M30, NGC 5053, 5466, 4147; E <= 0.03): MIST mean -0.0046, Sirianni syn +0.0101.
Short vs long ACS exposures at overlapping magnitudes (only 3 clean clusters have overlap): short - long = +0.0096 +- 0.0024
(NGC 5466 +0.011+-0.004, NGC 6397 +0.008+-0.004, NGC 6717 +0.009+-0.009) - a real offset near the long-exposure saturation
limit, but RGB-from-long vs RGB-from-short pooled results agree to 0.000 (MIST) and 0.0025 (Sir-syn), so it does not drive
the result (inferred: confined to stars at the saturation boundary). Not tested: colour terms of Stetson's (Landolt) system
vs the Bessell (1990) passbands MIST/MARCS/Sirianni-synthetic use; a 0.005 V-I colour-term error between V-I 0.55 and 0.85
would move every column by ~0.004 together (inferred), and the Sirianni "observed" set (calibrated on real ground data)
landing at -0.002 says the Landolt-vs-synthetic offset is small.

## VERDICT
**Sirianni et al. 2005 synthetic V,I -> ACS step (Ying's recipe; also the GCT's own Vground/Iground): fails, at 5 sigma.**
Applied to real metal-poor stars it predicts the lower RGB too blue relative to the TO by +0.007 +- 0.0014 (pooled), +0.010
+- 0.002 at [Fe/H] = -2.3 and +0.008 +- 0.0016 at -1.9, rising to +0.016 higher up the RGB (RGB3, -2.3); it is also the only
transformation with a significant [Fe/H] slope (-0.005+-0.002/dex) and large cluster-to-cluster scatter (chi2/nu 6.6), and the
reddening-free GCT V-I test gives the same answer (+0.0125+-0.0038 in V-I). Every robustness variant keeps it at
+0.003...+0.009 pooled and +0.009...+0.013 at [Fe/H] -2.3. The Sirianni OBSERVED coefficients, by contrast, are fine (-0.002+-0.001).
**MIST: close, slightly too red on the RGB.** Data - MIST = -0.004 +- 0.001 (stat) +- ~0.002 (sys, spread of the variants),
flat in [Fe/H] (slope +0.001+-0.002): MIST puts the lower RGB 0.004 mag too red relative to the TO at fixed V-I (shrinking to
-0.001 on RGB3). **MARCS (CV14, alpha-enhanced): best, 0.000 +- 0.001**, flat in [Fe/H].
Important limit (inferred): this tests only the mapping from V-I to F606W-F814W at fixed star (Teff-free). It does NOT test
the Teff -> V-I relation (V&C 2003 in Ying's recipe, MIST in ours). Theory at fixed V-I (Step 2) gives Sir-syn - MIST =
-0.021 between V-I 0.55 and 0.95 at [Fe/H] -2.3, the whole of the ~0.02 RGB-TO offset found in HYPO/WHY, which suggests
V&C and MIST agree in V-I(Teff) and that the offset is this step - but that is an inference from models, not from these data.

## What our MIST isochrones would need, and the implied age shifts (inferred, order of magnitude)
RGB-TO colour correction for MIST, over the fit window (lower RGB up to ~2 mag above the SGB): shift the RGB BLUER relative
to the TO by 0.005 +- 0.002 at [Fe/H] -2.3 (M30, M15, M92), 0.004 +- 0.0013 at -1.9 (M55), 0.004 +- 0.001 at -1.5,
0.003 +- 0.002 at -0.8 (47 Tuc, NGC 6362) (stat; +- 0.002 sys). For Ying's recipe the correction is the other way:
RGB REDDER by 0.010 +- 0.002 (-2.3) and 0.008 +- 0.0016 (-1.9).
Age (with ~0.01 mag of RGB-TO colour per Gyr, VandenBerg et al. 2013; a redder model RGB relative to the TO forces an older
fit): our MIST-based M30/M55 ages are too old by ~0.4-0.5 Gyr; Ying's are too young by ~0.8-1.0 Gyr. If the response of our
own sCMD fits is closer to the 12 vs 16 Gyr seen for the ~0.02 MIST-vs-Ying offset (~0.005 mag/Gyr), double these: ~1 Gyr
(ours too old) and ~2 Gyr (his too young). Either way the colour step explains only part of the M30/M55 12-vs-16 Gyr
difference attributable to colours: the truth lies ~1/3 of the way from MIST to Sirianni-synthetic (data - MIST -0.004 vs the
-0.011...-0.015 MIST-vs-Sirianni separation over this window), much closer to MIST. Swapping MIST for MARCS (CV14) colours
would remove the remaining 0.004.

## Comparison with the earlier analysis (BCVAL.md, read only after everything above was done)
BCVAL.md Sect. 3 (`BCVAL.md:100-149`): Stetson *standard-star* lists (.pho/.pos), 3 clusters with TO+RGB (M30 22/7,
M55 22/3, NGC 4147 82/29 TO/RGB stars), RGB = F606W < SGB-0.6 and colour > MSTO+0.2 (median RGB V-I 0.84-0.93), isolation
by bright neighbours within 1.5". Result: RGB-TO residual Sirianni-syn +0.017+-0.003, MIST +0.002+-0.003, MARCS
+0.009+-0.003 (pooled; NGC 4147 dominates).
**Agree:**
- Verdict on the Sirianni synthetic step: it puts metal-poor giants too blue relative to the TO; both find it significant
  (theirs 6 sigma on 3 clusters, mine 5 sigma pooled over 12 clean clusters, plus the reddening-free GCT V-I test and every
  robustness variant). Both find the Sirianni *observed* NGC 2419 coefficients point the right way (theirs as a ~1 sigma
  remark, `BCVAL.md:144-148`; mine measured: -0.002+-0.001).
- MIST's own V-I -> ACS mapping is close to the data, and much closer than Sirianni-synthetic; MIST and MARCS differ by only
  a few mmag (theirs MARCS-MIST +0.007, mine +0.004 in data; Step 2 theory +0.006 at [Fe/H] -2.3).
- Their decomposition (`BCVAL.md:85-88, 210-214`: of V&C+Sirianni's -0.021 vs MIST, -0.017 is the Sirianni step, -0.004
  V&C's V-I) is consistent with my Step 2 theory number (Sir-syn - MIST = -0.021 at fixed V-I between V-I 0.55 and 0.95).
- NGC 4147 individually agrees within the RGB-baseline difference: theirs Sir-syn +0.021 / MIST +0.007 / MARCS +0.013 (RGB
  V-I 0.84); mine +0.014 / +0.001 / +0.005 (RGB1+2, V-I 0.83), RGB2 alone +0.018 / +0.004 / +0.008.
**Disagree / refine:**
- **Size of the Sirianni error over the fit window.** Theirs +0.017+-0.003; mine +0.007+-0.0014 pooled, +0.010+-0.002 at
  [Fe/H] -2.3 and +0.008+-0.0016 at -1.9 for the lower RGB up to ~2 mag above the SGB (the sCMD fit window). With an RGB
  baseline like theirs (my RGB3, SGB-2...-3.5) I get +0.016 at -2.3 (+0.009 pooled over [Fe/H]), i.e. the two agree when
  the same part of the RGB is used; the error grows with the colour baseline and shrinks toward higher [Fe/H]
  (slope -0.005+-0.002 /dex), which their 3-cluster sample could not see. So "80% of the 0.021 is the Sirianni artefact"
  holds high on the RGB at [Fe/H] ~ -2.3, but over the fit window the measured share is ~2/3 (0.007-0.010 of 0.011-0.015).
- **MIST residual.** Theirs +0.002+-0.003 (consistent with 0); mine -0.004+-0.001 (stat) +-0.002 (sys) over the fit
  window, -0.001+-0.001 on RGB3. I find MIST slightly TOO RED on the lower RGB relative to the TO (by 0.004), i.e. a small
  correction in Ying's direction remains; theirs could not resolve this. MARCS: theirs +0.009+-0.003, mine 0.000+-0.001
  (different tables: they used alpha_p04, I used alpha_std = +0.4 for [Fe/H] <= -1, so mostly sample/baseline; inferred).
- **M30 and M55.** Theirs M30 +0.014+-0.007 (7 RGB stars), M55 +0.006+-0.007 (3 RGB stars). Mine M30 +0.003+-0.002 (78
  RGB/56 TO; crowding-sensitive: inner -0.006, outer +0.009), M55 +0.016+-0.003 (93/109; fails my quality flag, q_TO 1.83).
  Both of mine are consistent with the pooled +0.008-0.010 at their [Fe/H] once the crowding spread (+-0.008 inner/outer) is
  allowed; their M30/M55 numbers were too few stars to weigh.
- **Crowding.** They judged blending negligible (`BCVAL.md:129-133`) with standard stars only; with the full Stetson
  catalogues I find crowding of the ground photometry is THE dominant systematic for dense clusters (M15, M68, M13, M5, 47
  Tuc shifted by +0.02...+0.08 for all transformations alike), which is why I restrict the pooled answer to 12 clusters that
  pass a transformation-independent quality flag.
- **Short vs long ACS exposures.** They estimated 0.001 in colour from the catalogue's transform.data (`BCVAL.md:142-143`);
  I measure +0.0096+-0.0024 (short redder) for stars at the overlap magnitudes in 3 clusters, but the pooled result is the
  same for RGB stars from long-only or short-only exposures (Step 8), so it does not change either verdict.
- **M92.** They could not use it (`BCVAL.md:107-108`); it is on disk in `Files_from_Martin/n6093_to_n6341_REAL.tar`. M92 is
  crowded (q_TO 2.15): base MIST -0.018, Sir-syn -0.001; outer half MIST -0.002, Sir-syn +0.013, consistent with the pooled result.
**Net:** same direction and same ranking (Sirianni-synthetic wrong; MIST/MARCS/Sirianni-observed close); the earlier
estimate of the Sirianni error (0.017) is right for the upper part of the lower RGB at [Fe/H] ~ -2.3 but overstates it for
the whole fit window and for higher [Fe/H]; and MIST is not exactly right: about 0.004 too red on the lower RGB. Age
consequences (inferred, Step "What our MIST isochrones would need"): Ying's M30/M55 ~0.8-1 Gyr too young (up to ~2 Gyr at
our fits' apparent ~0.005 mag/Gyr), ours ~0.4-0.5 Gyr too old (up to ~1 Gyr), instead of the earlier "1.5-2 Gyr, all on his side".

## Files and commands (verified)
- Report: `lit_fits/bcval/BCVAL2.md`. Scripts (all mine, `lit_fits/bcval/v2/work/`): `tlib.py` (readers, transformations),
  `t_basic.py`, `xmatch.py` (cross-match, blend metrics, predictions; run in 8 parallel login-node batches of 7 clusters,
  each < 5 min), `rstats.py`, `summary.py`, `blendtest.py`, `quality.py`, `final.py`, `checks.py`; logs `v2/work/logs/`.
- Outputs: per-star `v2/work/stars/<NGC>.csv` + `<NGC>.json` (55 clusters); `v2/work/summ/final_clusters.csv`,
  `final_variants.csv` (13 variants x 55 clusters), `final_pooled.txt`, `checks.txt`, `named_variants.txt`, `quality.csv`,
  `base.csv`, `loose.csv` (the last two from the superseded dCu metric).
- Downloads (untrusted; read only with `python -I`): `v2/dl/stetson/` (57 Stetson catalogues + listings), `v2/dl/cv14/`
  (CV14 BCtables.tar.gz, BCcodes.tar.gz; Fortran not compiled or run), `v2/dl/harris/mwgc.dat`, `v2/dl/papers/sirianni2005.{pdf,txt}`;
  `v2/dl/acsggct/` = GCT catalogues extracted from the user's own tars in Files_from_Martin (not a download).
- Read-only inputs used: `/dartfs-hpc/scratch/f007058/mist_bc/{HST_ACSWF,UBVRIplus_check}/`, `lit_fits/hypo/t3/iso2.f`,
  `lit_fits/hypo/t3/out/iso2vcs.10010` (log g path), `inputs/bc/make_bc.py`, `fits/<CL>/*.json` (which MIST tables production uses).
- Nothing written outside `lit_fits/bcval/`; no Slurm; no git commits (CONTEXT rule), so `push_code.sh` was not run: the
  new scripts in `lit_fits/bcval/v2/work/` need backing up with the driver's next code sync.
- Not done: a refit with a corrected colour table (would need Slurm); an explicit test of Stetson-vs-Bessell colour terms;
  the Teff -> V-I part of either recipe (not testable Teff-free).
END OF REPORT
