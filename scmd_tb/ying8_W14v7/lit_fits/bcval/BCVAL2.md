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
