# BCVAL: which colour transformation is right for metal-poor stars in ACS F606W-F814W? (MIST vs V&C+Sirianni vs MARCS vs PHOENIX)

Started 2026-12-14. Agent report (independent check of the 2026-12-14 decision to fit GCs with V&C+Sirianni colours).
Work files: `lit_fits/bcval/work/` (scripts), `lit_fits/bcval/dl/` (downloads, untrusted), outputs in `lit_fits/bcval/`.
Labels: **[V]** = verified here by computation or by reading the file/paper; **[I]** = inference.

## 0. Sources obtained (all in `lit_fits/bcval/dl/`, untrusted data; text via pdftotext into `dl/papers/*.txt`)
- V&C 2003 = VandenBerg & Clem 2003, AJ 126, 778 (`dl/papers/vc03.pdf`, IOP). Casagrande et al. 2010 A&A 512, A54
  (`1001.3142`), Ramirez & Melendez 2005 ApJ 626, 465 (`astro-ph_0503110`), Gonzalez Hernandez & Bonifacio 2009 A&A 497,
  497 (`0901.3034`), Casagrande & VandenBerg 2014 MNRAS 444, 392 (`1407.6095`) + their BC tables/code
  (github casaluca/bolometric-corrections, `dl/cv14/`), Sirianni et al. 2005 PASP 117, 1049 (`astro-ph_0507614`),
  Chaboyer et al. 2017 ApJ 838, 162 (`1702.00803`), VandenBerg et al. 2013 ApJ 775, 134 (`1308.2257`),
  Karovicova et al. 2018 MNRAS 475, L81 (`1801.03274`) and 2020 A&A 640, A25 (`2006.05411`), Mucciarelli et al. 2021 (`2106.03882`).

## 1. What V&C 2003 actually is at low metallicity (the circularity question) [V, read in `dl/papers/vc03.txt`]
- Abstract (vc03.txt:14-27): MARCS (Bell & Gustafsson 1978/1989 = BG78/BG89, VandenBerg & Bell 1985 = VB85) synthetic colours
  at 4000-7000 K, Kurucz above 8000 K; "adjustments to satisfy observational constraints" only below a temperature
  "in the range 4000 K <= Teff <= 5500 K, depending on [Fe/H]".
- Sect. 3 (vc03.txt:163-166): the temperature at which corrections become necessary is "<~4000 K at [Fe/H] <~ -2, 5500 K
  at [Fe/H] ~ 0.0", lower for V-I than for B-V. Sect. 3.1 (vc03.txt:185-189, 218-219): "At the lowest metallicities
  ([Fe/H] <~ -2), we found that there was no obvious need to correct the theoretical color-Teff relations given by BG78,
  BG89, and VB85"; "Nothing was done to the color-Teff relations to force the good agreement" with M92.
  [Fe/H] = -1 (vc03.txt:765-767): "very minor adjustments ... only at Teff <~ 4500 K"; V-R, V-I need "even smaller".
  vc03.txt:776-781: "no corrections ... at temperatures corresponding to those of turnoff stars".
- **Reading [V]:** at the GC metallicities and at TO and lower-RGB temperatures (5000-6700 K) V&C's V-I is the
  unmodified 1978-1989 MARCS (Bell-Gustafsson) synthetic colour, not a fit to GC giant branches. **The circularity is
  indirect [I]:** V&C chose BG78/BG89/VB85 over the newer Houdashelt et al. 2000, Lejeune et al. 1998 and Castelli 1999
  colours because, with BV01 Victoria isochrones, they gave consistent M92/M68 fits in B-V and V-I (vc03.txt:254-345:
  M68 with Lejeune colours inconsistent between planes; with V&C "the predicted giant branches are slightly redder than
  observed", vc03.txt:236-238) - i.e. the selection is conditioned on Victoria-model RGB temperatures, mixing length and
  the assumed M92/M68 distance/reddening/[Fe/H] (vc03.txt:186-206 and footnote 2: an M92 age of 15 Gyr). So GC giant
  branches were a selection criterion, not a fitted correction; an independent test still needs field stars with
  Teff not from isochrones (Sect. 3-4 below).
- The ACS step (Ying's iso2.f:2725-2760, `f606w_acs`, `f814w_acs`): Sirianni et al. 2005 V,I -> F606W/F814W with
  TCOL = V-I: F606W = V - 26.331 + 26.398 - 0.340(V-I) + 0.038(V-I)^2 for V-I >= 0.4 (else -26.394, -0.153, -0.096);
  F814W = I - 25.496 + 25.501 + 0.014(V-I) - 0.015(V-I)^2 for V-I >= 0.1. Hence F606W-F814W = 0.062 + 0.646(V-I) +
  0.053(V-I)^2 (V-I >= 0.4): d(F606W-F814W)/d(V-I) = 0.71 at V-I 0.6 and 0.74 at 0.9 [V, algebra]. Checked against
  Sirianni Table 22 in Sect. 2 below.

## 2. Step 1 - the tables side by side [V]
Code `work/bclib.py` (readers; validated by `work/t_validate.py`: my V&C+Sirianni grid = production
`inputs/bc/bc_vcs_acs_wfc_M30.npz` to 1e-5 mag over 4431 points with 4500-7000 K, log g 1.5-4.6; my MIST reader =
production `bc_mist_acs_wfc_fehm225.npz` exactly), `work/s1_tables.py` -> `s1_tables.txt`, `s1_tables.csv`.
- **MIST:** `/dartfs-hpc/scratch/f007058/mist_bc/HST_ACSWF/fehm*.HST_ACSWF` (MIST v1 ATLAS12/SYNTHE BC grid, Av = 0,
  scaled-solar); production npz built by `inputs/bc/make_bc.py` (Teff, log g, BC606, BC814; one table per cluster,
  no [Fe/H] interpolation: M30, NGC5053 fehm225; M55, NGC5466 fehm200; NGC4147 fehm175; NGC6362 fehm100;
  `fits/<CL>/setup.json`). V-I from MIST's own `UBVRIplus` (Bessell V, I) files of the same grid.
- **V&C+Sirianni:** `work/vcvi` = Ying's BVRI subroutine (`hypo/t9/vcsbc.f` lines 22-end, unchanged) + a main program
  printing V-I as well (`work/vcvi_main.f`); FEHA = [Fe/H] + 0.5[a/Fe] as his code passes it.
- **MARCS (CV14):** Casagrande & VandenBerg 2014 tables `dl/cv14x/BCtables/alpha_p04/r00` ([a/Fe] = +0.4), read by my
  own Python (their Fortran was not run); ACS/WFC Vega F606W, F814W, Johnson-Cousins V, I (ubvri90).
- **PHOENIX:** `Catherine/dsep3/iso/phx/Z*ap4.HST_ACSWF` / `.STD_2MASS` (Dartmouth PHOENIX, [a/Fe] +0.4).
- Sanity [V]: solar point (5772 K, 4.44, [Fe/H] 0) V-I = MIST 0.691, MARCS 0.699, V&C 0.715, PHOENIX 0.726 (the
  measured solar-analogue V-I is ~0.70, e.g. Ramirez et al. 2012; quoted from memory [I]).

F606W-F814W differences (mag) at [Fe/H] -2.3 (V&C at FEHA -2.10 = -2.3 + 0.5 x 0.4; MIST interpolated -2.25/-2.50;
MARCS, PHOENIX at [a/Fe] +0.4). a = Sirianni(V-I_VC) - Sirianni(V-I_MIST) (the V-I relation part), b = Sirianni(V-I_MIST)
- ACS_MIST (the V,I -> ACS step part; vc_m_mist = a + b), b_MARCS = Sirianni(V-I_MARCS) - ACS_MARCS:

| point | MIST | V&C-MIST | MARCS-MIST | PHX-MIST | a (V-I rel.) | b (Sirianni step) | b_MARCS |
|---|---|---|---|---|---|---|---|
| TO 6500 K, log g 4.0 | 0.413 | +0.004 | -0.000 | +0.035 | -0.003 | +0.007 | +0.009 |
| TO 6250 K, log g 4.0 | 0.457 | -0.000 | -0.000 | +0.036 | -0.003 | +0.003 | +0.005 |
| MS 5750 K, log g 4.5 | 0.554 | -0.004 | -0.002 | +0.042 | +0.000 | -0.004 | -0.000 |
| SGB/RGB base 5500 K, log g 3.5 | 0.596 | -0.014 | +0.001 | +0.045 | -0.006 | -0.008 | -0.003 |
| lower RGB 5250 K, log g 3.0 | 0.650 | -0.017 | +0.001 | +0.045 | -0.006 | -0.011 | -0.005 |
| RGB 5000 K, log g 2.5 | 0.712 | -0.020 | +0.002 | +0.046 | -0.007 | -0.013 | -0.005 |
| RGB 4750 K, log g 2.0 | 0.790 | -0.019 | +0.001 | +0.046 | -0.005 | -0.014 | -0.004 |

Same at [Fe/H] -1.0 (V&C FEHA -0.80):

| point | MIST | V&C-MIST | MARCS-MIST | PHX-MIST | a | b | b_MARCS |
|---|---|---|---|---|---|---|---|
| TO 6500 K, log g 4.0 | 0.401 | +0.017 | -0.000 | +0.036 | +0.006 | +0.011 | +0.013 |
| TO 6250 K, log g 4.0 | 0.446 | +0.012 | -0.001 | +0.037 | +0.005 | +0.007 | +0.010 |
| RGB base 5250 K, log g 3.5 | 0.637 | +0.005 | +0.001 | +0.041 | +0.010 | -0.005 | +0.002 |
| RGB 5000 K, log g 2.5 | 0.698 | -0.003 | +0.003 | +0.044 | +0.004 | -0.007 | +0.001 |
| RGB 4750 K, log g 2.0 | 0.769 | -0.001 | +0.005 | +0.051 | +0.007 | -0.007 | +0.003 |

**Findings [V, numbers]:**
1. **MARCS (CV14) and MIST agree to <= 0.006 mag in F606W-F814W** at every TO and giant point at both metallicities
   (TO 0.000, RGB +0.001..+0.005 at [Fe/H] -2.3): two independent modern synthetic libraries give the same RGB-TO colour.
2. **V&C+Sirianni vs MIST at [Fe/H] -2.3: TO +0.004, RGB (5000 K, 2.5) -0.020 -> RGB-TO -0.024** (cf. T3's -0.021..-0.023
   on full isochrones). At [Fe/H] -1.0: TO +0.012..+0.017, RGB -0.003 -> RGB-TO -0.015..-0.020.
3. **Decomposition: most of it is the Sirianni V,I -> ACS step, not V&C's V-I relation.** At [Fe/H] -2.3, RGB-TO from
   the V-I relation (a) = -0.007 - (-0.003) = -0.004; from the Sirianni step (b) = -0.013 - (+0.007) = -0.020. With
   MARCS's own V-I the Sirianni step is also off (b_MARCS RGB-TO -0.014). In V-I itself V&C and MIST differ by only
   -0.004 at the TO and -0.009 at the RGB (V-I units; `s1_tables.txt`). At [Fe/H] -1.0: a ~ -0.002, b ~ -0.018.
4. PHOENIX (the Dartmouth tables) is 0.035-0.05 redder than MIST everywhere, RGB-TO +0.010..+0.016 (the M15 BC test's
   result; irrelevant to Ying's published colours, which are V&C - T3).
5. [I] Why b: the Sirianni synthetic coefficients Ying's code uses come from the BPGS spectrophotometric atlas
   (`dl/papers/astro-ph_0507614.txt:1346-1351, 1554-1575`: Sect. 8.2-8.3; mostly near-solar-metallicity stars, dwarfs and
   giants mixed, one polynomial for all), and Sirianni et al. warn (lines 1508-1511, 1566-1575: "can be applied to main-sequence and giant stars without introducing errors of more than a few percent"; I-band transformations "highly dependent on the object spectral details"; "we strongly recommend working with the ACS system") that ACS-UBVRI transformations "may be
   very sensitive to details in the underlying stellar spectrum and show strong dependencies on metallicity and surface
   gravity". A single gravity- and metallicity-blind polynomial cannot reproduce what both MIST and MARCS predict for
   metal-poor giants vs metal-poor turnoff stars. **So the question splits in two:** (i) is V&C's V-I-Teff relation right
   (only ~0.004-0.006 of the effect, Sect. 4), and (ii) is the gravity/metallicity-blind V,I -> ACS step right for
   metal-poor giants vs turnoff stars (~0.02 of the effect, Sect. 3) - the second can be tested empirically with no Teff at all.

## 3. Empirical test of the V,I -> ACS step (no Teff, no isochrone fit) [V numbers; interpretation marked]
**Idea:** the ~0.02 of Sect. 2 that comes from the Sirianni step can be tested with stars that have both ACS F606W/F814W
and ground-based V,I: no temperatures needed, so no circularity. Data: ACS GC Treasury catalogues already on disk
(`inputs/acs/<dir>/final/REAL/<NGC>R.RDVIQ.cal.adj.zpt`, Anderson et al. 2008, the photometry we fit) and Stetson's
ground-based standard-field photometry (CADC/CANFAR `STETSON/Standards/<NGC>/<NGC>.pos/.pho`, downloaded to
`dl/stetson/`; the same comparison Hempel et al. 2014, ACS GCS XIII, `dl/papers/1312.1641.txt`, made for 34 clusters,
but only for zero points: they report per-star offsets uncorrelated with V-I, r = 0.02 (V) and -0.06 (I),
1312.1641.txt:464-467, and no TO-vs-RGB split). M92 (Hempel's richest match, 631 stars) is not on disk and MAST/UF
downloads fail here (SSL certificate errors), so it was not used.
- Code `work/s3_acs_vs_stetson.py` -> `s3_acs_vs_stetson.csv`, per-star `s3_acs_vs_stetson_stars.csv`; blending check
  `work/s3b_blend.py` -> `s3b_blend_stars.csv` (stdout reproduced below). Match: global offset iterated on stars with
  F606W < 19.5, then radius 0.15"; offsets found 0.0-0.27" (csv `off_x/off_y`); isolation (no ACS star within 1.5"
  brighter than the star + 2.5 mag); Stetson sigma(V), sigma(I) < 0.02, >= 4 observations each, |vary| < 1.5; ACS
  err < 0.02, qfit < 0.1, F606W > 13. Phases from the ACS CMD with `inputs/<CL>/prep.json` MSTO/SGB: TO = |F606W - MSTO|
  < 0.4 and colour < MSTO + 0.06; RGB = F606W < SGB - 0.6 and colour > MSTO + 0.2. Both colours dereddened (E(V-I) =
  1.25 E(B-V), E(606-814) = 0.984 E(B-V)); the RGB-TO difference does not depend on this.
- Residual r_X = (F606W-F814W)_ACS - X(V-I_Stetson); X = S (Sirianni synthetic, Ying's step), MIST or MARCS (each
  library's own synthetic V-I and ACS along the Teff/log g path of Ying's M15 13 Gyr isochrone `Catherine/M15/outiso/
  feh227.10000`, dwarf branch for TO/MS stars, giant branch for RGB stars, at the cluster [Fe/H]).

| cluster | N TO / RGB | median V-I TO / RGB | r_S RGB - TO | r_MIST RGB - TO | r_MARCS RGB - TO |
|---|---|---|---|---|---|
| M30 ([Fe/H] -2.27) | 22 / 7 | 0.556 / 0.862 | **+0.014 +- 0.007** | -0.003 +- 0.007 | +0.003 +- 0.007 |
| M55 (-1.94) | 22 / 3 | 0.614 / 0.929 | +0.006 +- 0.007 | -0.006 +- 0.007 | -0.000 +- 0.007 |
| NGC 4147 (-1.80) | 82 / 29 | 0.572 / 0.844 | **+0.021 +- 0.003** | +0.007 +- 0.004 | +0.013 +- 0.004 |
| **pooled (inverse variance)** | 126 / 39 | | **+0.017 +- 0.003** | **+0.002 +- 0.003** | **+0.009 +- 0.003** |

  (errors: bootstrap of the medians, 2000 draws. M15, NGC 5053, NGC 5466, NGC 6362 have RGB matches only (0-1 TO stars
  in Stetson's standard lists): RGB r_S = +0.003, +0.003, +0.007, -0.012.)
- **Blending check [V]** (`s3b_blend.py`): Gaussian-seeing (sigma 0.45") flux of all ACS neighbours within 3" relative to
  the star: median 0.0002-0.0034 for TO/RGB/MS samples (M15 TO 0.07, excluded anyway). Requiring contamination < 0.01 in
  both filters: NGC 4147 r_S RGB-TO +0.0175 +- 0.003 (MIST +0.004, MARCS +0.009), M30 +0.013 +- 0.007, M55 +0.006 +- 0.007:
  the result is not a blending artefact. (NGC 4147 RGB residuals do correlate with contamination, Spearman +0.53,
  which the cut removes.)
- **Reading [V for the numbers, I for the interpretation]:** given each star's measured V-I, Ying's V,I -> ACS step
  (Sirianni synthetic polynomial) predicts a giant-minus-turnoff F606W-F814W difference that is **0.017 +- 0.003 (stat)
  smaller than observed** in these metal-poor clusters; MIST's own synthetic V-I -> ACS mapping is off by only
  +0.002 +- 0.003 and MARCS's by +0.009 +- 0.003. Step 1 predicted the Sirianni step (part b) to make the RGB-TO
  0.020 bluer than MIST's mapping at [Fe/H] -2.3 and ~0.018 at -1.0: the data confirm that this part of the V&C-vs-MIST
  difference is an error of the Sirianni step for metal-poor giants vs turnoff stars, by 0.017 +- 0.003 of the 0.020.
  Systematics not in the error bar [I]: a colour term in Stetson's V-I vs the ACS system over V-I 0.55-0.90 (Stetson's
  standards are tied to Landolt; a residual colour term of 0.01 mag per mag of V-I would move this by 0.003),
  short-vs-long ACS exposures (RGB stars are mostly in the short exposures; the catalogue's short-long offsets are
  0.026/0.027 in F606W/F814W, `transform.data`, i.e. 0.001 in colour), and small numbers of RGB stars in M30/M55.
- Cross-check from Sirianni et al. themselves [V, `dl/papers/astro-ph_0507614.txt:3447-3468`]: their *observed* NGC 2419
  ([Fe/H] -2.1, giants) transformation, V = F606W + 26.325 + 0.236(V-I), I = F814W + 25.495 - 0.002(V-I), gives
  F606W-F814W = 0.067 + 0.762(V-I) (with the same Vega ZPs): slope 0.762 vs the synthetic local slope 0.71-0.74 that Ying
  uses; over the TO-to-RGB V-I range (0.55 -> 0.90) that is +0.014 redder giants relative to TO than the synthetic
  polynomial, the same sign and size as found here (coefficient errors +-0.06 in slope, so this alone is ~1 sigma).
  Empirical slopes over all matched stars here (`s3` stars, linear fit): M30 0.737, M55 0.702, NGC 4147 0.769.

## 4. Calibrators of the V-I - Teff relation (Teff not from isochrones) [V numbers; I interpretation]
Code `work/s4_calibrators.py` (-> `s4_calibrators.txt/.csv`), `work/s4b_points.py` (-> `s4b_points.txt/.csv`),
`work/gaia_bench.py`, `work/gaia_vs_stetson.py` (Gaia DR3 archive TAP; CDS/VizieR/SIMBAD refused automated access
here, so star tables that exist only at CDS - C10 Table 8, GHB09 and RM05 star lists - could not be used).
Relations transcribed from the papers: C10 V-I (1001.3142.txt:1029, eq. 3 at :982; sigma 59 K, zero point 15-20 K);
GHB09 dwarf V-I (0901.3034.txt:1075; sigma 52 K; GHB09 has no giant V-I); RM05 dwarf/giant V-I (astro-ph_0503110.txt:246,
272, Table 4-5 polynomials :324-326, :398-401, Table 8 intrinsic colours :691-735). Benchmarks: CHARA interferometric
Teff of Karovicova et al. 2020 Table 7 (2006.05411.txt:539-552) and 2018 (1801.03274.txt:51-53).

**(a) Where the model RGB actually is.** Ying's M15 isochrones (runs 10000/10010/10027, alpha_MLT 1.18/1.60/1.83,
12-14 Gyr; `s4_calibrators.csv`): TO 6311-6617 K, log g 4.07-4.15; RGB at M606 = 2.5: 5019-5499 K, log g 3.14-3.34
(the RGB Teff spans 480 K across the Monte Carlo mixing lengths). **No metal-poor giant V-I calibration covers
this point:** RM05's giant V-I fits are valid only for V-I >= 0.870 ([Fe/H] -2 bin) / >= 0.812 (-3 bin), i.e.
Teff <~ 5000-5100 K (astro-ph_0503110.txt:398-401); all 9 isochrone points fall outside (flag `RMg_R25_ok` False).

**(b) Residuals where calibrations are valid** (calibrator V-I minus model V-I at the calibrator's Teff, log g, [Fe/H];
`s4b_points.txt`):

| calibrator | Teff, log g, [Fe/H] | V-I | - MIST | - V&C | - MARCS |
|---|---|---|---|---|---|
| C10 dwarfs | 6250, 4.1, -2.3 | 0.593 | +0.003 | +0.006 | -0.000 |
| C10 dwarfs | 6500, 4.1, -2.3 | 0.547 | +0.014 | +0.017 | +0.012 |
| GHB09 dwarfs | 6250 / 6500, 4.1, -2.3 | 0.596 / 0.553 | +0.006 / +0.020 | +0.010 / +0.023 | +0.003 / +0.018 |
| RM05 Tab. 8 dwarfs | 6000 / 6250, 4.1, -2.0 | 0.619 / 0.571 | -0.027 / -0.017 | -0.025 / -0.015 | -0.031 / -0.020 |
| RM05 Tab. 8 giants | 4750, 2.0, -2.0 | 0.987 | -0.029 | -0.025 | -0.043 |
| RM05 Tab. 8 giants | 4750 / 5000, 2.0 / 2.5, -3.0 | 1.006 / 0.877 | -0.017 / -0.041 | -0.009 / -0.031 | -0.032 / -0.054 |
| HD 140283 subgiant (CHARA 5792 +- 55; C10 photoelectric V-I) | 5792, 3.65, -2.29 | 0.683 | -0.009 +- 0.016 | -0.001 | -0.015 |
| HD 122563 giant (CHARA 4635 +- 34; Gaia GSPC V-I) | 4635, 1.40, -2.75 | 1.107 | +0.003 +- 0.024 | +0.016 | -0.012 |
| HD 2665 giant (4883 +- 95; Gaia GSPC; E(B-V) 0.049) | 4883, 2.21, -2.10 | 0.930 | -0.032 +- 0.045 | -0.024 | -0.046 |
| HD 175305 / HD 6755 giants (+-118 / 131 K) | ~4870, 2.5-2.7, -1.5/-1.7 | 0.914 / 0.895 | -0.048 / -0.055 (+-0.045) | -0.050 / -0.054 | -0.064 / -0.070 |
| HD 221170 giant (4248 +- 128) | 4248, 1.25, -2.40 | 1.185 | -0.146 +- 0.085 | -0.135 | -0.158 |

  (benchmark errors: Teff error x dV-I/dTeff (MIST) + 0.01 photometry + 1.25 x E(B-V) error.)
- **Gaia GSPC check [V]:** for metal-poor GC giants, Gaia DR3 synthetic V-I (GSPC flag = 1) minus Stetson V-I =
  +0.000..+0.013 (M30 N=76, M15 N=442, NGC 4147 N=10; `gaia_vs_stetson.py 1 NGC4147 M30 M15`), so GSPC V-I is good to
  ~0.01 for such stars. **But all bright CHARA benchmarks have GSPC flag 0** (`dl/viz/gaia_bench.csv`, flags = 0),
  and for HD 84937 GSPC V-I = 0.583 vs C10 photoelectric 0.547 (0.036 redder): the benchmark-giant V-I values are not
  reliable to better than ~0.03, so the benchmark-giant residuals are indicative only. (HD 140283 and HD 103095 were
  not found in the cone: proper motions 1.1-4"/yr.)
- **Reading:**
  1. **V&C and MIST cannot be told apart by these calibrators in V-I.** V&C - MIST in V-I is -0.004 (TO) and -0.009 (RGB
     5000 K) (Sect. 2); the RGB-TO V-I difference V&C - MIST at the isochrone points is 0.287 - 0.292 = -0.005
     (`s4_calibrators.txt`), i.e. -0.004 in ACS - an order of magnitude below the calibrator scatter (dwarf relations
     disagree among themselves by 0.02-0.03 at 6000-6500 K: C10/GHB09 vs RM05, the known ~100 K difference between IRFM
     implementations, 1001.3142.txt:383-392).
  2. **At the turnoff all three models agree with C10/GHB09 within -0.005..+0.02** (models slightly bluer at 6500 K).
  3. **For metal-poor giants at 4750-5000 K, RM05's IRFM relation is 0.02-0.04 bluer than all models** (MIST -0.017 to
     -0.041; V&C -0.009 to -0.031; MARCS -0.032 to -0.054); the CHARA giants (unreliable V-I, see above) scatter around
     the same sense (HD 122563 +0.003, HD 2665 -0.032, two [Fe/H] -1.5/-1.7 giants -0.05). Paired with RM05's own dwarfs
     (same IRFM implementation; -0.017..-0.027 at 6000-6250 K) the giant-minus-dwarf residual is -0.007 +- ~0.015 in V-I
     (~ -0.005 +- 0.011 in ACS); paired with C10/GHB09 dwarfs it is -0.03..-0.05 in V-I. So the calibrators allow the
     true RGB to be anywhere from ~0 to ~0.035 (ACS) bluer relative to the TO than MIST's colour-Teff relation gives,
     **at giants of 4750-5000 K; the fit-relevant lower RGB (5000-5500 K, log g ~3.2) is not covered** - the nearest
     calibrator there, the subgiant HD 140283 (5792 K, log g 3.65, interferometric), agrees with MIST (-0.009 +- 0.016)
     and V&C (-0.001).
  4. This giant-scale question is common to V&C, MIST and MARCS (their V-I relations agree to <~0.01 for giants); it is
     not evidence for V&C over MIST.

## 5. Verdict (answers to questions 1-3)
**Isochrone-level bookkeeping [V]** (`s4_calibrators.txt`, 9 points = 3 M15 runs x 12/13/14 Gyr, [Fe/H] -2.3): RGB(M606
2.5) - TO in F606W-F814W = MIST 0.2266, MARCS 0.2273, **V&C+Sirianni 0.2058 (-0.021 vs MIST, = T3's -0.021..-0.023)**.
In V-I the same points give MIST 0.292, V&C 0.287: V&C's own colour-Teff relation accounts for -0.005 (V-I) ~ -0.004
(ACS); **the other -0.017 is the Sirianni V,I -> ACS step.** At [Fe/H] -1.0: ACS RGB-TO MIST 0.2247, V&C+S 0.2096
(-0.015), V-I identical (0.292 vs 0.292) - all of it the Sirianni step.

1. **Tables (Q1).** MIST and MARCS (CV14) agree to <= 0.006 mag in F606W-F814W at TO and giant gravities, at both
   [Fe/H] -2.3 and -1.0. V&C+Sirianni is the outlier (TO +0.004, RGB -0.020 at -2.3), and its giant-vs-TO offset comes
   mostly from the Sirianni synthetic V,I -> ACS polynomial (gravity- and metallicity-blind, from the near-solar BPGS
   atlas), not from V&C's V-I. PHOENIX (Dartmouth tables) is 0.035-0.05 redder everywhere (not what Ying used).
   V&C 2003 at [Fe/H] <~ -2 is the unmodified 1978-1989 Bell-Gustafsson MARCS colours at TO and lower-RGB temperatures
   (vc03.txt:163-189): the "tuned to GC giant branches" circularity is indirect - GC CMDs (M92, M68 with Victoria
   isochrones) were used to choose that set over others, not to correct it.
2. **Calibrators (Q2).** (a) Teff-free, decisive for the transformation: the same stars in ACS (Treasury catalogues we
   fit) and in Stetson's ground-based V,I show the Sirianni step makes metal-poor giants **0.017 +- 0.003 (stat) too blue
   relative to turnoff stars** (M30 +0.014 +- 0.007, M55 +0.006 +- 0.007, NGC 4147 +0.021 +- 0.003; robust to blending
   cuts), whereas MIST's own synthetic V-I -> ACS mapping is right to +0.002 +- 0.003 (MARCS +0.009 +- 0.003). Sirianni's
   own observed NGC 2419 coefficients point the same way (+0.014, ~1 sigma). (b) Teff calibrators (IRFM relations C10,
   GHB09, RM05; CHARA benchmarks HD 140283, HD 122563, HD 2665, ...): at the TO all models match C10/GHB09 within
   -0.005..+0.02 in V-I; the subgiant HD 140283 matches MIST/V&C within 0.01; for metal-poor giants at 4750-5000 K, RM05
   is 0.02-0.04 bluer than all models (V&C included), but the giant-minus-dwarf residual depends on which IRFM
   implementation supplies the dwarfs (-0.007 to -0.05 in V-I), and no calibration covers the fit-relevant lower RGB
   (5000-5500 K, log g ~3.2). Bright CHARA benchmarks have unreliable (flag 0) Gaia synthetic V-I.
3. **What the calibrators imply for RGB - TO, and resolvability (Q3).**
   - The V,I -> ACS part (the bulk of the V&C-MIST difference) **is resolved**: -0.017 of V&C+Sirianni's -0.021 is an
     error of the Sirianni step at 0.017 +- 0.003 (6 sigma statistical; systematic from a Stetson colour term over
     V-I 0.55-0.90 estimated <~0.003 [I]). Correcting it, V&C's colour-Teff relation with an empirically valid V,I -> ACS
     mapping gives RGB - TO = MIST - 0.004 +- 0.003 at [Fe/H] -2.3 and = MIST at -1.0 [I: a + measured b].
   - The colour-Teff part (V&C vs MIST, -0.004 ACS) **is not resolvable** with these calibrators: their RGB - TO V-I
     difference relative to the models is uncertain by ~+-0.015-0.02 (ACS ~+-0.011-0.015), and is common to V&C, MIST and
     MARCS. Best calibrator estimate of the true RGB(4750-5000 K giants) - TO relative to MIST: -0.005 +- 0.011 (ACS;
     RM05 giants + RM05 dwarfs, one IRFM implementation), range 0 to -0.035 over implementation pairings [I].
   - **So the specific 0.021-0.023 mag MIST - V&C RGB-TO difference is resolvable, and it goes against V&C+Sirianni:**
     ~80% of it (0.017 +- 0.003) is a demonstrable transformation artefact; the remainder (~0.004) is below detection.
     The calibrators leave open (at the ~+-0.015 level) whether *all* models put metal-poor giants too red, which would
     act in V&C's direction but would apply equally to MIST/MARCS-based fits and is not measured at the lower RGB.

**Bottom line / recommendation [I, with caveats].** The independent check does **not** support fitting the globular
clusters with Ying's V&C + Sirianni colours as they stand: their bluer giant branch (relative to the turnoff) is mostly
produced by applying a solar-metallicity, gravity-blind synthetic V,I -> ACS polynomial to metal-poor giants and
turnoff stars, and the observed ACS-vs-ground colours of metal-poor cluster stars contradict that polynomial at 0.017 +-
0.003 while agreeing with MIST's (and nearly with MARCS's) synthetic mapping. MIST and the modern MARCS (CV14; the
VandenBerg group's own successor to V&C for ACS) agree to <= 0.006. If V&C colours are wanted, the V,I -> ACS step should
be replaced (MIST/MARCS gravity-dependent mapping, or an empirical one from Sect. 3); that table would sit within ~0.004
of MIST in RGB - TO, so the V&C choice would no longer move the M30/M55 ages much [I: T9 measures the full V&C+Sirianni
change; at VandenBerg et al. 2013's ~0.01 mag/Gyr RGB-colour age sensitivity, 0.017 mag is ~1.5-2 Gyr of RGB-TO age,
`dl/papers/1308.2257.txt:1186-1190`, model-dependent]. This conflicts with the 2026-12-14 decision; the user should
decide with this evidence.

**Caveats.** (i) Sect. 3 rests on 126 TO + 39 RGB stars in three clusters (NGC 4147 dominates; M30/M55 only 7 and 3
RGB stars); M92 (631 Hempel matches) and the other ACS-GCS clusters would sharpen it but were not downloadable here
(MAST/UF SSL failures). (ii) Stetson's system is Landolt/Cousins; MIST's V-I is synthetic Bessell - zero points cancel in
RGB - TO, a colour term would not (estimated <= 0.003). (iii) The MIST/MARCS mappings used one Teff-log g path (Ying's M15
13 Gyr isochrone) for all clusters. (iv) Calibrator Teff scales: IRFM implementations differ by ~100 K
(1001.3142.txt:383-392); CHARA giants at [Fe/H] < -1.5 are few and their V-I here is from flagged Gaia GSPC photometry.
(v) Only V-I-based tests; V&C has no K band, so the tighter V-K IRFM relations (GHB09 sigma 18-23 K) could test only
MIST/MARCS. (vi) Not done: refit with a "V&C V-I + MIST mapping" table (would need Slurm; the table can be built with
`work/bclib.py` + `work/vcvi`).

## 6. Files and commands [V]
- New (all in `lit_fits/bcval/`): `BCVAL.md`; `work/{bclib.py, vcvi_main.f, vcvi.f, vcvi, vc_feh*.txt, t_validate.py,
  s1_tables.py, s3_acs_vs_stetson.py, s3b_blend.py, s4_calibrators.py, s4b_points.py, gaia_bench.py, gaia_vs_stetson.py,
  arxq.py}`; outputs `s1_tables.{txt,csv}`, `s3_acs_vs_stetson{,_stars}.csv`, `s3b_blend_stars.csv`,
  `s4_calibrators.{txt,csv}`, `s4b_points.{txt,csv}`; downloads `dl/{papers,cv14,cv14x,stetson,viz}` (untrusted; all
  Python that read them run with `-I`; the downloaded CV14 Fortran was not compiled or run).
- Nothing outside `lit_fits/bcval/` was written; no Slurm; every step < 5 min on the login node; no git commits (CONTEXT
  rule; `push_code.sh` therefore not run - the new scripts in `bcval/work/` need backing up when the driver next syncs).

END OF REPORT
