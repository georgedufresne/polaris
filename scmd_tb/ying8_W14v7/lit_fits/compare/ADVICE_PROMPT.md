I fit globular-cluster ages with synthetic CMDs and a 2D Kolmogorov–Smirnov statistic. I need your advice on a puzzle:
two isochrone sets that agree to a few hundredths of a magnitude give ages 4 Gyr apart, and one of them gives a bimodal
posterior whose dominant old peak I believe is unphysical. Please reason carefully, rank the explanations, and propose
decisive tests (cheap ones first). Say what you would conclude from each possible outcome.

## Setup (identical for both isochrone sets)
- **Data and observation model.** HST ACS photometry of M30 (F606W, F606W−F814W), with artificial-star errors,
  completeness, binaries and a fixed IMF.
- **Physics sets.** The same 1,000 Monte Carlo stellar-physics sets that Ying et al. 2025 (ApJ 987, 52) published
  ([Fe/H] ~ N(−2.31, 0.10), [α/Fe] ~ N(0.40, 0.1), mixing length, diffusion, nuclear rates, opacities, …); 972 are
  shared by both fits.
- **Grid and score.** For each set and age, sCMDs are made on a grid of apparent distance modulus μ and reddening E. The
  2D KS is computed against the observed fit stars. The best cells are refined in E (0.001 steps).
- **KS null.** 10,000 bootstrap realisations at the best cell: mean 0.0113, sd 0.0039. z = (KS − mean)/sd.
- **Posterior ("strict" rule).** For each (set, age), keep the lowest-KS cell; keep it if KS ≤ null mean + 3 sd; weight
  it by the null-KDE density at its KS; sum over sets and ages.
- **Box.** Ying's own: μ 14.6–14.9, E 0–0.10.
- **Colours.** Both isochrone sets are put in Ying's colour transformation (VandenBerg & Clem 2003 + Sirianni 2005).
- **Only the isochrones differ:**
  - (A) **Ying's own DSEP Monte Carlo isochrones**: real tracks from his 2024 code, ages 8–16 Gyr.
  - (B) **"W"**, our emulator of DSEP tracks: a conditional neural spline flow trained on ~5 M DSEP Monte Carlo tracks
    from a 2025 code version. The tracks run to 21 Gyr or the RGB tip. Six of 22 inputs are dropped as dead in the
    training code, and conductive opacity is set to its default. An MLP "age head" predicts log age from (EEP, mass,
    physics). Isochrones are built by solving for mass at each EEP at the target age, at 8–17 Gyr.

## Results (M30, Ying's box, shared sets)
- **(A) Ying's isochrones:** 12.43 ± 0.51 Gyr; Ying published 12.57 ± 0.54, so the pipeline reproduces him.
  - All 155 passing sets have their best cell below 14 Gyr; none pass at ≥ 14 Gyr.
  - Best z per age: +0.90 at 12 Gyr, +3.2 at 15, +3.7 at 16.
- **(B) W:** 16.15 ± 0.87 Gyr. 79 % of the weight lies at 16–17 Gyr, so it is truncated by the 17 Gyr grid top.
  - 434 of 448 passing sets have their best cell at ≥ 14 Gyr. There are 2,934 passing (set, age) pairs at ≥ 14 Gyr
    against 115 below.
  - The old mode sits at μ 14.60–14.62 (the box's lower edge), E ≈ 0.016, true modulus μ0 = μ − 2.68E ≈ 14.58.
  - A young mode exists (3 % of the weight): with ages < 14 Gyr, W gives 11.90 ± 0.48 at μ0 14.77, E 0.027, close to
    Ying's answer.
  - Best z: +0.76 in the old mode, +1.61 in the young mode. The modes differ by under 1 sd of the null.
- **W capped at 15.5 Gyr:** 14.14 ± 1.66, with 61 % of the weight in the last 0.5 Gyr below the cap. The KS keeps
  improving towards older ages.
- **Literature** (independent of any isochrone): μ0 14.60 ± 0.085, E(F606W−F814W) 0.048 ± 0.011. W's old mode matches
  the distance but is ~3σ low in reddening. Ying's solution is ~2σ long in distance and 1.4σ low in E. Neither puts
  weight inside both 1σ bands.
- **Isochrone level** (same set, same age, same μ and E, same colours): W − Ying = main-sequence colour −0.002, RGB
  colour −0.005 (set-to-set ±0.02), subgiant-branch F606W −0.034 (W brighter). Ying's files round colours to 0.001 mag;
  comparisons based on the turnoff point were artefacts of that rounding and have been discarded.
- **Known input mismatch.** W was fed 0.05 dex less Z than Ying's tracks (a [Fe/H]→Z conversion error). In real DSEP
  tracks that moves the SGB by ~0.02 mag. A corrected test is running.
- **W against real DSEP tracks.** On the same physics and at Ying's Z (5 M30 sets): ≤ 0.007 mag in colour, ~0.015 in
  SGB. Earlier on M15, W reproduced real DSEP isochrones at 12–16 Gyr (turnoff colour within 1–5 mmag, same age
  derivatives). But real-track isochrones become defective or absent above ~15–16 Gyr for these masses, so W at 16–17 Gyr
  is not validated.
- **New lead: star counts, not colours or mass labels.**
  - W's giant-branch mass at a given age equals Ying's to 0.0005 Msun (0.03 Gyr) up to 16 Gyr.
  - At their own best 16 Gyr cells, both isochrones match the observed ridge colours to ~0.001 mag. Ying's fails on
    star counts: −6σ at the turnoff and +6σ on the upper MS (W: −2.8σ / +3.4σ).
  - W's share of stars at the turnoff exceeds Ying's by 0.012 at 16 Gyr (0 at 12 Gyr).
  - On identical M15 DSEP tracks, our isochrone code (pyeep) puts 12–20 % more mass into the turnoff window and 5–8 %
    less into the lower MS than Ying's isochrone code at 14 Gyr (agreement at 12 Gyr). His code on our tracks
    reproduces his own isochrones to 0.001.
  - So the mass–magnitude relation through the turnoff, i.e. the luminosity function set by how mass is sampled between
    tracks, may drive the old peak. Which code is right is unknown.
- **The amplifier.** E is free, so the fit matches the main-sequence colour exactly whatever the isochrone, and the age
  is set by relative colours and star counts. In Ying's isochrones the turnoff-minus-MS colour changes only ~0.001 mag/Gyr
  and the RGB-minus-turnoff colour 0.008 mag/Gyr. The KS is extremely E-sensitive: E 0.014 → 0.010 at W's best cell
  takes KS from 0.018 to 0.044.
- **Checked against Martin's own MakeTestCMD.f90.** Same power-law mass sampling, flat q = 0.5–1 binaries, linear
  interpolation in mass between isochrone points, and Table 5 slope (−0.80) and binary fraction (0.012). Ying's isochrones
  have ~47 points within ±0.5 mag of the turnoff (W: ~260). The one difference from his code: our artificial-star errors
  are drawn jointly from the nearest artificial stars ("nearest"), his independently per band. That is shared by both
  isochrone sets.
- **Real DSEP4 tracks at fixed mass and age** are 0.06–0.12 mag fainter than both W and Ying (W − Ying ≤ 0.03). The
  CMD locus agrees, but the mass at each magnitude differs between code families.
- **Running:** a mass-swap test (`compare/zcheck/mass_swap.py`). It keeps each isochrone's locus and swaps only the masses
  (Ying's magnitudes with W's masses, and the reverse), scored with the production code, best cell refined to E 0.001,
  at 12/14/16 Gyr, 4 sets.
- **Other clusters.** The same W-older pattern holds in M55 and M15. NGC 5466 agrees with Ying.
- **Already ruled out:** search-grid breadth, the KS statistic code (exact replay), membership, and the colour
  transformation as the whole story (in MIST colours W is older still: 16.4).

## What I want from you
1. Why can isochrones that agree to ~0.03 mag shift the age posterior by 4 Gyr? Which features of the CMD and of the
   posterior construction amplify small differences?
2. Why would the KS keep improving towards 16–17 Gyr with W but fail at ≥ 15 Gyr with Ying's isochrones? Is W's old
   peak more likely an emulator or age-head artefact at the edge of its validated range, a real data preference, or a
   product of the estimator? Consider: an age–distance–reddening valley; many ages passing per set in the old mode
   (prior volume); null-KDE weighting; box edges; the reddening falling below the literature; dropped physics inputs.
3. Is the strict posterior (sum over (set, age) pairs) the right estimator here? What would you use instead (profile
   likelihood over physics, per-set best age, priors on E and μ0, another calibrated likelihood built on the 2D KS)?
4. Is capping W at the age range where real tracks validate it (~15.5 Gyr) justified, and how would I report the result?
5. How would you establish the correct turnoff luminosity function (e.g. a dense grid of real tracks through the
   turnoff mass), and how much mass resolution is needed? Concrete diagnostics: e.g. CMD-region residuals of W at 16 Gyr against Ying at 16 Gyr at the same cell; W's
   isochrone change per Gyr against real tracks at 14–17 Gyr; injection–recovery mocks from Ying's 12 Gyr isochrones
   fitted with W.

## Constraints
- Use only the 2D KS statistic (no chi-square, no calibration stars).
- Change one thing at a time against a fixed pipeline.
- Heavy computing goes through Slurm (≤ 240 + 32 CPUs).
- Any new DSEP run must have its Monte Carlo physics switched on.
- Martin Ying is "he".

(If you have file access on the cluster: the fits are `scmd_tb/ying8_W14v7/lit_fits/fits/M30_WVC_refined` and
`M30_yingiso_refined`. The comparisons are in `lit_fits/compare/` (`m30_yingbox_compare.txt`,
`zcheck/same_isochrones.txt`, `zcheck/d4_vs_w_resid.txt`). The notes are `lit_fits/WHY.md` and `lit_fits/hypo/HYPO.md`
(read the erratum at the top first). Paths are relative to `/dartfs-hpc/scratch/f007058/`.)
