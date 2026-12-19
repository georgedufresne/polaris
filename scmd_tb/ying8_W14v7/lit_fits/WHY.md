# WHY.md: why the W fits of M30, M55 and M15 fail (W failure vs DSEP-type morphology)

**ERRATUM 2 (2026-12-17, main session; `compare/zcheck/`, `compare/m30_yingbox_compare.txt`).**
1. *Turnoff F606W and TO-SGB gap offsets against Ying's isochrones are mostly a measurement artefact.* His files give
   F606W-F814W to 0.001 mag. On a flat turnoff the "bluest point" then lands on the faint end of a run of tied colours.
   M30, 17 sets, 12 and 14 Gyr, V&C colours at each set's composition: rounding W to 0.001 mag in the same way changes
   W - Ying from TO F606W -0.095 to -0.029, and the TO-SGB gap from -0.088 to -0.005. The "W gap 0.07-0.12 mag smaller"
   of WHY.md 2b and of HYPO.md T3/T9 (column C, his files) is therefore not a real offset; the colour features are
   unaffected.
   Rounding-free measures (colour at fixed V on the MS and RGB, V at fixed colour on the SGB; `zcheck/same_isochrones.txt`)
   give W - Ying, same set, same age, same (mu, E): MS -0.002, RGB -0.005 (set-to-set +-0.02), SGB V -0.034 (W brighter).
2. *W is fed 0.05 dex less Z than Ying's tracks.* His runner uses Martin's gs98getz (`Catherine/run/runmcying.sh:32,80`),
   while the ying8 W isochrones used `--z-factor 1.121` (our getz). For example, set 20201 has var [Fe/H] -2.236, but W
   was fed -2.286.
   On the 5 DSEP4 test sets (`zcheck/d4_vs_w_resid.txt`) the Z change moves the SGB by about +0.02 mag and colours by
   <= 0.002. W - DSEP4 at Ying's Z is MS -0.002/-0.007, RGB 0.000, SGB -0.018/-0.014 (12/14 Gyr), the WHY 2a level.
   DSEP4 with alexcoef 1.5 is 0.030 redder on the RGB than Ying's published isochrones. Without it, DSEP4 matches his RGB
   to -0.006, so his published isochrones do not behave as if the alex.f hack was active.
   W at Ying's Z: `zcheck/iso_w_z1` (17 sets), results appended by `zcheck/followup.batch`.
3. *M30 in Ying's box (mu 14.6-14.9, E 0-0.10) on the 972 shared sets:* W in his colours gives 16.15 +- 0.87, at mu 14.62
   (the box's lower edge). His isochrones give 12.43 +- 0.51 (he published 12.57 +- 0.54).
   Per set, W's best age is +3.3 Gyr older (74 sets where both pass). For his best-fitting sets, W's own best is also
   11.5-12 Gyr, but at mu 14.90 (the box's upper edge) and worse KS (z 2-3.4 against 1-1.8). W's weight goes to other
   sets (alpha_MLT ~1.9) at 15-17 Gyr. 79 % of the W-VC posterior lies in the grid's top Gyr (16-17), so its mean is
   truncated by the 17 Gyr ceiling.
   **[I]** At the isochrone level the two models differ by a few hundredths of a mag. The 4 Gyr comes from which end of
   M30's age-distance KS valley wins, not from a large shape offset.
4. *Not the mass labels, but the mass-magnitude relation (luminosity function).* (`compare/zcheck/mass_clock.txt`,
   `lf_check.txt`, `lf_isocode.txt`, `why/res_M30*old.log`, `why/res_M30Yown.log`; 2026-12-17)
   - **Mass labels are fine.** At the same set and age, W's giant-branch mass equals Ying's to 0.0003-0.0005 Msun
     (0.02-0.03 Gyr) at 12-16 Gyr, so the age head does not mislabel old ages.
   - **The star counts differ.** At their own best 16 Gyr cells, both W and Ying's isochrones match the observed ridge
     colours to ~0.001 mag. Ying's still fails on star counts: turnoff -6.2 sigma, upper MS +5.9 (W: -2.8 / +3.4).
   - **W shifts stars toward the turnoff with age.** With Ying's colours at mu 14.75, W - Ying star shares agree within
     0.005 in every region at 12 Gyr. At 16 Gyr W has +0.012 at the turnoff and -0.03 on the lower MS.
   - **The isochrone code alone does this on identical tracks.** On the same M15 DSEP4 tracks, our pyeep puts 12-20 %
     more mass into the turnoff window and 5-8 % less into the lower-MS window than Ying's iso2.f at 14 Gyr (agreeing
     within a few % at 12 Gyr). iso2 on our tracks reproduces Ying's own isochrones to 0.001 in every share.
   - **[I]** How an isochrone code samples mass through the turnoff sets the turnoff/MS star counts. That moves the
     2D-KS age by Gyr, and the effect grows with age: a candidate mechanism for the W/DSEP4 old peaks.
   - **Not settled:** which code is right needs a fine mass grid of real tracks through the turnoff.
   - **Paused:** M15_D4VC/M15_WVC (pyeep-built DSEP4 isochrones), before any CPU use.
5. *Ying's own track grid, not W, puts the structure into the W - Ying differences* (2026-12-17;
   `compare/zcheck/offsets_plot.png`, `compare/free_tests.txt/.png`).
   - **The differences sit at his track masses.** W - Ying mass and star-count differences at fixed magnitude have sharp
     features at his 0.68/0.70 Msun seam (two track sets with different EOS; 0.04 Msun steps below, 0.05 above). The
     12/14/16 Gyr features follow those tracks: at 14 Gyr the M606 star-count spike sits on his 0.75 track.
   - **His fits collapse where his turnoff enters that grid.** His turnoff mass falls below his 0.75 Msun track at
     14.0 Gyr. There his passing sets drop from 101 (13 Gyr) to 2 (14 Gyr) and his best z rises +1.7 -> +3.0.
   - **W's fit quality keeps a smooth trend.** It plateaus at +2.3-3.1 from 12 to 15 Gyr and improves to +0.8 at 16.5.
   - **[I, WITHDRAWN 2026-12-18 by item 10]** Ying's narrow ~12 Gyr posterior is at least partly enforced by interpolation artefacts in his old-age
     isochrones. Whether the old W solutions are physically right is separate, because they need E ~0.016 (3 sigma below
     the literature).
   - **Free tests.**
     - In-support W sets (FGRY, FGRZ >= 0.6): 16.11, unchanged.
     - KTTAU 0 and 5 sets both give W - Ying +2.9 / +3.4 Gyr.
     - A Baumgardt & Vasiliev distance prior (mu0 14.637 +- 0.023 or 0.05) with literature E gives W 15.9-16.1 and
       Ying 12.5-12.8.
     - M15 real-track DSEP4 (MIST) best z per age: +3.9 at 12, +2.5 at 13, +2.6 at 14, +3.6 at 15 Gyr; not truncated.
   - **Decisive:** real tracks on a dense mass grid through the turnoff (0.66-0.82 Msun at 0.01, Monte Carlo on). The
     5-set DSEP4 tests and the queued d4:M30 build use his 39 masses and inherit the gaps.
6. *M15, W against our real DSEP4 tracks set by set* (2026-12-17; `compare/m15/`: m15_perset.txt, m15_opal_subset.txt,
   m15_cmd_masses_*.png).
   - **Per-set best ages don't correlate.** W vs DSEP4: r +0.06. Fit quality: r +0.36.
   - **Most of the per-set difference is opalcoef2.** That is the high-T OPAL opacity scaling, dead in W's training code
     and in Ying's 2024 code, live in DSEP4. It explains the W - DSEP4 mass at fixed M606 (r -0.98 / -0.93 at 13 / 14 Gyr;
     set-to-set sd 0.006 -> 0.001-0.002 Msun) and the MS colour (r -0.7).
   - **It moves real-track ages; W can't see it.** In real tracks it is an age lever (DSEP4 per-set best age vs
     opalcoef2: r +0.51); for W, r -0.03.
   - **A systematic W offset remains with the opacity held near 1.** Sets within 0.01-0.02 of 1 (common ground, strict
     rule): W 14.7-14.8 (6-9 sets pass), DSEP4 13.9, Ying 12.6. W always prefers E ~0.032 against 0.067-0.074.
   - **The real-track isochrones are degraded there too.** At 14 Gyr the DSEP4 pyeep turnoff is distorted: the M15
     turnoff mass ~0.75 sits at the 0.70/0.75 track gap. W and Ying's isochrones agree with each other there.
7. *W vs Ying per set, by input* (2026-12-17; `compare/zcheck/w_vs_ying_inputs.py/.txt/.csv`, 400 M30 sets, Ying's
   colours, turnoff-free measures).
   - **His cocoef step dominates the full ensemble:** W - Ying over the < 1 half is -0.03 MS, -0.066 RGB, -0.095 SGB.
     Those sets never fit.
   - **Within cocoef >= 1 (the sets his fit uses), 12 Gyr:** W - Ying MS -0.001 (sd 0.0045), RGB -0.003 (sd 0.011), SGB
     M606 -0.017 (W brighter; ~2/3 the Z feed).
   - **The set-to-set part is mostly alexcoef:** live in W, frozen in Ying. W - Ying RGB +0.008 per sd, MS +0.003 per sd
     (t ~14, R^2 ~0.6).
   - **The 16 Gyr picture is the same.** Its spread came from 2 broken W blocks at exactly 16.0 Gyr (the audit's F9
     holes); without them the 16 Gyr numbers match 12 Gyr.
   - **None of this selects the old mode.** Its sets have prior-mean alexcoef (1.009). They have higher mixing length
     (1.85 vs Ying's fit 1.58, prior 1.77), lower He diffusion (0.93 vs 1.07) and more KTTAU 5 (45 % vs 30 %).
   - **[I]** The old mode is not a per-set shape error of W at 12 Gyr. It exists because W keeps fitting at 15.5-17 Gyr
     while Ying's isochrones fail >= 14 Gyr, where his turnoff enters his coarse track grid (item 5). Which one is right
     there needs a reference that has neither problem.
8. *Mass swap: the masses, not the locus, decide* (2026-12-17; `compare/zcheck/mass_swap.py`, `mass_swap_<run>.csv`).
   - **Method.** Each isochrone keeps its own CMD locus and only the mass at each point is swapped between W and Ying.
     Scored with the production code (M30_yingiso setup, dsep path), best cell refined to E 0.001; 4 sets, 12/14/16 Gyr.
     Ying's file written by the script reproduces production KS exactly.
   - **12 Gyr, W's locus with Ying's masses** recovers 46-91 % (mean ~70 %) of W's KS deficit: 20201 0.0222 -> 0.0188
     (Y 0.0148); 20814 0.0278 -> 0.0253 (0.0238); 20934 0.0257 -> 0.0225 (0.0217); 21125 0.0218 -> 0.0187 (0.0184).
     Ying's locus with W's masses loses about as much.
   - **16 Gyr, set 20814 (where old wins):** Ying's locus with W's masses is the best fit of all (0.0145; Y 0.0202,
     W 0.0162). W's locus with Ying's masses gives 0.0265.
   - **[I]** W's old preference is carried by its mass assignment along the isochrone (the age-head inversion), through
     the turnoff/MS star counts. W's locus is fine.
   - **Not settled:** which mass assignment is right. Ying's comes from interpolation on 0.05 Msun tracks. Test 3
     (`compare/ymatch`, M30_D4F: 52 masses, Monte Carlo on) measures it.
9. *Test 1, W at Ying's Z* (2026-12-17; `compare/zcheck/wz1_score.txt`, `d4_vs_w_resid.txt`).
   - **The subgiant offset shrinks as predicted.** --z-factor 1.0 takes the W - Ying SGB M606 offset from -0.032 to -0.011
     (12 Gyr) and from -0.036 to -0.015 (14 Gyr). MS and RGB colours barely move.
   - **The fit improves little.** Best KS at 12 Gyr (4 sets, ridge cut, refined): 0.0230/0.0273/0.0258/0.0218 ->
     0.0218/0.0265/0.0257/0.0200 (Ying 0.0148/0.0238/0.0217/0.0184): 2-52 % of the gap to Ying.
   - **The old solution survives.** At 16 Gyr set 20814 stays the best fit (0.0158); 20934 and 21125 get worse at 16.
   - **[I]** The Z feed is a minor contributor. The mass assignment (item 8, ~70 %) is the main one.
10. *Tests 2 and 3, first results* (2026-12-18, grid stage, unrefined; Ying's box; `compare/ymatch/`).
   - **Test 3 (M30_D4F): real DSEP4 tracks.** Monte Carlo ON (d4check: MC line, var echo, 52 masses and 91 ages in all
     60 runs), Ying's Z, alexcoef/opalcoef2/cocoef 1.0, 52 masses (0.66-0.82 every 0.01). On 35 sets with all age chunks
     done:
     - per-set best age median 12.8, 0 % at >= 14 Gyr;
     - best KS 0.0143 at 11.9 Gyr;
     - best KS per age 13: 0.0178, 14: 0.0234, 15: 0.0271, 16: 0.0300, 17: 0.0326 (worse with age, like Ying's).
   - **The others on the same 35 sets:**
     - Ying's isochrones: median 12.8, 3 % old, best 0.0159 at 12.4;
     - W production: median 15.6, 80 % old, best 0.0147 at 16.4;
     - test 2, Ying-matched W (M30_WYM, his Z and alexcoef 1.0; 15 overlapping sets): median 15.5, 80 % old. Over its
       199 sets, 84 % old against 83 % for production W.
   - **Conclusion [V for the numbers].** Real tracks without grid artefacts agree with Ying (~12.8 Gyr) and reject old
     ages. W is the outlier, and matching its Z and alexcoef to his code does not change that. With item 8 (mass swap):
     W's old preference comes from its age-head mass assignment along the isochrone.
   - **CORRECTION to item 5.** Ying's ~12 Gyr is NOT held up by his track grid: fine-mass real tracks give the same answer
     and fit as well or better. The grid features in his isochrones exist but do not drive his age.
   - Final refined posteriors: M30_D4F_refined, M30_WYM_refined (run_tests23.sh).
11. *Caveat to item 10: the real-track isochrones break above 14 Gyr* (2026-12-18; `compare/ymatch/see_it.py/.png`,
   `proof_figs.py`, `trackfix.py`).
   - **pyeep misses its own tracks.** At the fine track masses below the turnoff, the pyeep isochrones (M30_fine) minus
     the tracks themselves give M606 0.000 at 12-14 Gyr (max 0.026), -0.029 at 15, -0.08 at 16 and -0.15 at 17 Gyr. The
     star counts of the 15-17 Gyr real-track isochrones therefore carry jumps that are not in the tracks.
   - **W stays close to the tracks:** W - track is +0.007..+0.010 at every age (max ~0.04). Its error is near the
     turnoff: at 16 Gyr the last 0.01 Msun spans 0.305 mag in W against 0.375 in the track.
   - **Still valid (<= 14 Gyr, where the real isochrones are good):** real tracks fit best at 13 Gyr (KS 0.018); W at
     12-14 Gyr gives >= 0.026. **Not yet valid:** real tracks reject 15-17 Gyr. That needs isochrones built from the
     tracks.
   - **The 0.69 Msun physics switch is not the cause.** FreeEOS / finer numerics below 0.691 Msun are in our DSEP4, Ying's
     code and W's training runner (same getphysnml). Read from the tracks there is no colour step at the switch
     (<= 0.0015 mag).
   - **Running:** `trackfix.py`. The main sequence is rebuilt from the 52 tracks (reproduces them to <= 0.004 mag at
     12-17 Gyr) and rescored against pyeep, 8 sets, 12-17 Gyr. Also running: `gen_v6.py` (age head v6 instead of v7,
     25 sets).
12. *M30's mass function in the field we fit* (2026-12-18; `compare/ymatch/m30_local_mf.txt`; audit A2 F5/F7/F10).
   - **The cited slopes are global.** Ying's Table 5 -0.80 is Ebrahimi+20's global slope (0.2-0.8 Msun, 2 HST fields
     plus models); SB17 -0.72, Paust+10 -0.92, Baumgardt+23 alpha_Tot -0.76, alpha_Med (>0.4 Msun) -1.12.
   - **The local slope in the centre is much flatter.** Cadelano et al. 2020 (MNRAS 499, 2390; arXiv:2009.02333 v1 text,
     0.40-0.75 Msun, ACS GO 10775 centre + VLT) measure M30 slopes of +0.45 +- 0.16 (10-37"), -0.63 +- 0.09 (37-65") and
     -1.02 +- 0.10 (65-100"), and a global -0.68 +- 0.10. M30 is core-collapsed and strongly mass-segregated.
   - **Our fit stars sit in that centre.** 8441 stars at 0-148" (median 41"): 11 % < 10", 34 % 10-37", 25 % 37-65",
     22 % 65-100", 9 % > 100". The main-sequence-weighted local slope is ~ -0.3 (-0.28..-0.33), not -0.80.
   - **[I]** The production slope is too steep for the field by ~0.5. That fits the audit's F7: every fit has too many MS
     stars relative to TO/SGB/RGB (M30 z +3.2; f_MS needs +1.4 in alpha), and today's region counts show both W and real
     tracks short of turnoff stars and over on the lower MS by ~4 sigma at 12-14 Gyr. A single slope cannot represent a
     field where it runs +0.45 -> -1.0 with radius. Ying used the same -0.80, so the slope is not the us-vs-Ying
     difference, but it is a misfit the 2D KS absorbs through age, distance and reddening.
   - **Test running:** `compare/ymatch/imf_test.py`, slopes -0.8/-0.5/-0.2, W and real tracks, 4 sets.
13. *Well-fitting examples per cluster; W vs Ying head to head* (2026-12-18; `compare/best_per_cluster.py/.txt` and
   `best_per_cluster/*.png`, `compare/posterior_topcells.py/.txt`, `compare/compare_wy.py/.txt/.png`).
   - **Best cells (Ying's box; bootstrap p = P(null KS >= KS)):**
     - NGC 4147: Ying iso 12.0 (p 0.90), W 12.1 (p 0.64);
     - M55: Ying iso 12.0 (0.57), W 17.0 (0.31);
     - NGC 6362: W 11.6 (0.37);
     - NGC 5466: W 10.0 (0.33);
     - NGC 5053: W 11.3 (0.21);
     - M30: W-VC 16.7 (0.20), Ying iso 11.8 (0.17);
     - M15: Ying iso 12.4 (0.24), W 15.7 (0.03), DSEP4 14.4 (0.02);
     - 47 Tuc: W 11.6 (0.09).
   - **Posterior from the near-best cells only** (z <= z_best + 1): W NGC 4147 13.89 -> 11.96, W NGC 5053 13.27 -> 11.58,
     matching Ying's isochrones (12.18) and his 2D-KS file (11.93). The strict mean was pulled by marginal old cells.
     M30 16.4, M55 16.0 and M15 15.8 stay old for W: there W's best cells themselves are old.
   - **Head to head at Ying's best cell** (same set/age, his colours, W allowed its own mu/E): Ying p 0.90 / 0.57 / 0.17
     / 0.24 vs W 0.37 / 0.16 / 0.01 / 0.00 for NGC 4147 / M55 / M30 / M15.
     - M55 and M15: colours agree within 0.002. The differences are the SGB (W 0.01-0.023 brighter) and +-10-17 %
       star-count wiggles near the turnoff and SGB (mass assignment).
     - NGC 4147 set 11043: W 0.014 bluer MS, 0.03-0.05 bluer RGB; to be checked.


**ERRATUM (2026-12-14, main session, from hypo/HYPO.md T3):** Ying's 2024 Monte Carlo isochrones do NOT carry PHOENIX
BCs. They carry VandenBerg & Clem (2003) colour-Teff relations + the Sirianni et al. (2005) V,I -> ACS transformation
(his iso2.f 'GCTreasury' option; a table from his own subroutines reproduces his F606W and F606W-F814W to <= 0.6 mmag).
With the colour transformation held fixed, his tracks and ours agree to ~2 mmag in RGB-TO colour and his isochrone
code matches pyeep to ~1 mmag. So the 0.020-0.028 RGB-relative-to-TO offset below (sections 2b, 2c, Conclusion) is the
colour transformation (MIST vs V&C+Sirianni), not 'our model generation'; W through his transformation matches his RGB
to 0-3 mmag. The 'PHOENIX vs MIST, wrong direction' ruling-out does not apply. The decisive test is hypo T9.


Started 2026-12-11. Login node only, no Slurm, writes only in lit_fits/ (work files in lit_fits/why/).
Tags: **[V]** = verified (computed/read here, path:line given); **[I]** = inferred.

## 1. W's training domain (in progress)

- **[V]** Training labels: `/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/run/DSEE_labels.h5` (4,985,968 tracks, 26 columns; W v1.4
  README says 5.14 M tracks in 755 training parts, the same grid). Summary written by `lit_fits/why/train_domain.py` ->
  `lit_fits/why/train_domain.txt`. Ranges (min / median / max): [Fe/H] -4 / -0.91 / +0.5 (uniform); [alpha/Fe] on the
  grid {-0.2: 486,748, 0.0: 971,593, 0.2: 973,479, 0.4: 996,812, **0.6: 1,021,551**, 0.8: 535,785}; mixing length
  1.0-2.5 (uniform); mass 0.1-4.0; KTTAU 0 / 5 only; He diffusion and heavy-element diffusion 0.6-1.3; alexcoef 0.7-1.3;
  conductive opacity -1..+1; envelope/core overshoot 0-0.2 (core dead, F-A6). **He abundance is not free**: the file
  carries `y_prim` 0.244-0.249 and `dy/dz` 1.75-2.5, and Y = 0.244-0.748 overall (median 0.2536).
- **[V]** So [alpha/Fe] = 0.6 (the corrected M55A sets) is well inside the grid (one of the best-populated values).
- **[V]** Var sets vs training ranges (`why/var_domain.py` -> `why/var_domain.txt` (marginals; the joint loop was too slow and was
  stopped) and `why/var_domain2.txt` (fast joint Y-[Fe/H] check, all 8 clusters)). For **every** cluster's 1000 W sets
  (M30, M55, M55A, M15, NGC 4147, 5053, 5466, 6362), every input W uses is inside the training range **except**:
  - He / heavy-element diffusion: the var priors go down to 0.50, the training grid starts at 0.60. Sets with FGRY or
    FGRZ < 0.6: M30 227, M55 223, M55A 223, M15 233, NGC 4147 237, NGC 5053 218, NGC 5466 238, NGC 6362 234 (of 1000).
    A mild extrapolation (at most 0.1 below the floor of a 0.6-1.3 range) and **the same ~22-24 % in the clusters that
    agree with Ying (NGC 5466) as in those that fail**, so it cannot be what separates M30/M55/M15.
  - Conductive opacity: about half the var values exceed 1, but W is run with it set to 0 (`cond=zero`, inside the range).
  - Y: the training Y is not free (Y = y_prim + dY/dZ Z, y_prim 0.244-0.249); at [Fe/H] -2.5..-2.1 training Y spans
    0.2441-0.2505, and the var Y (0.2440-0.2509) is inside it for all sets except 51 M55 sets at Y 0.2440-0.2443
    (0.0001-0.0003 below the local floor; negligible).
  - [alpha/Fe]: M30 {0.0: 1, 0.2: 171, 0.4: 672, 0.6: 156}; M55 {0.0: 149, 0.2: 685, 0.4: 163, 0.6: 3}; M55A {0.2: 149,
    0.4: 685, 0.6: 166}; M15 {0.0: 28, 0.2: 495, 0.4: 455, 0.6: 22}: all on W's training grid values. Mixing length
    1.00-2.50 = the training range exactly; alexcoef 0.70-1.30 = training range.
- **[V] Mass / age coverage.** Training tracks at [Fe/H] -2.6..-2.0: 14,239 tracks of 0.70-0.75 Msun and 14,303 of
  0.75-0.80 Msun (2,842 / 2,920 at [alpha/Fe] = 0.6). The training runner stops at `endage=2.1D10` (21 Gyr) or the tip
  (`Catherine/run/runmc_DSEE.sh:58-59`, `control.nml:17`). Four sampled metal-poor training tracks
  (`Catherine/DSEE/tracks_1/DSEE.mc{1786107,1786941,1785904,1785998}.tar`, M = 0.707/0.725/0.743/0.772, [Fe/H] -2.25 to
  -2.46) all run to the RGB tip (L_He ~ 15-18 Lsun, M_He-core 0.50) at **19.17 / 17.34 / 15.66 / 13.96 Gyr**. So the
  15-17 Gyr turnoff, SGB and RGB of these clusters (turnoff mass ~0.70-0.75 Msun) **are inside the training data**;
  17 Gyr is not an extrapolation of the flow or of the age head's training ages. What is not established is the age
  head's *accuracy* there (validation only at 13-14 Gyr): item 2 tests it against real-track isochrones.
- **Reading of item 1 [V for the facts, I for the conclusion]:** the M30, M55 (both alpha versions) and M15 var sets lie
  inside W's training domain, apart from the diffusion floor that every cluster shares. Training-domain extrapolation is
  not the reason these three fits fail. Remaining W-specific candidates are the dead inputs (OPAL high-T opacity scaling,
  core overshoot, C12+alpha; the high-T opacity is the only one that matters for metal-poor turnoffs, but its training
  code was dead too, so W reproduces its training code there) and the Martin-getz/Catherine-2025 code W was trained on.

## 2. Same var set, same age: W vs real-track isochrones

Script `why/same_physics.py <CL> <nruns>` (features: turnoff = bluest point with M < 1.2; SGB point = first point 0.05 mag
redder than the TO on the bright side; gap = TO - SGB in F606W; MS colour = mean over TO+0.6..2.4 mag; RGB colour at
M606 = 2.5 and 1.5), then `why/same_physics_clean.py <CL>` drops (run, age) rows where either isochrone is defective
(TO, SGB or gap > 0.08 mag from that age's median, or no RGB at M606 1.5). Absolute magnitudes, colour F606W-F814W.

### 2a. M15: W (`emul_W14/gc_v7/iso_m15w1000`) vs DSEP4 Monte Carlo (`M15/iso_dsep4mc`, the `m15_final_mc` setup 'iso')
- **[V]** Same physics: 25 runs sampled from the 500 production DSEP4 MC runs that are also W runs; the 22 var values are
  identical in `emul_W14/gc_v7/m15_1000/var` and `M15/dsep4/var` for all of them; same MIST BC table
  (`m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz`, both setups' line 12); same Z (W fed the converted [Fe/H]).
- **[V] DSEP4's own age ceiling:** per-run age limits `m15_final_mc/m15_age_limits_d4mc.json` are 15.1-16.1 Gyr (median
  15.3; only 14 of the 25 runs reach 16.0), and near the limit many DSEP4 isochrones are defective (dropped: 15 Gyr
  14/25, 16 Gyr 8/14 on the DSEP4 side; W side 3-6 per age, the known W "hole" blocks, F3).
- **[V] Result** (`why/same_physics_M15_clean.txt`; raw `why/same_physics_M15.txt`), W - DSEP4, median (16-84 %):

  | age (runs) | TO colour | TO F606W | SGB F606W | TO-SGB gap | MS colour | RGB colour M606 2.5 / 1.5 |
  |---|---|---|---|---|---|---|
  | 12 (17) | +0.0035 (-0.0003 +0.0066) | +0.010 (-0.010 +0.028) | +0.021 | -0.012 (-0.037 +0.006) | +0.0008 | +0.0021 / +0.0001 |
  | 14 (17) | +0.0011 (-0.0006 +0.0046) | +0.004 (-0.012 +0.053) | +0.023 | -0.022 (-0.041 +0.020) | -0.0020 | +0.0012 / +0.0000 |
  | 15 (11) | +0.0041 | +0.002 | +0.017 | -0.023 | -0.0024 | +0.0017 / +0.0007 |
  | 16 (5) | +0.0053 | -0.013 | -0.015 | +0.007 | -0.0070 | (DSEP4 RGB defective) |

  Change per Gyr, W / DSEP4 (ratio): TO colour 12->14 +0.0137/+0.0140 (0.98), 14->15 1.00, 15->16 1.01; TO F606W 12->14
  +0.088/+0.092 (0.96), 14->15 0.96; TO mass 0.98-1.05; SGB F606W 12->14 +0.075/+0.072 (1.05), 14->15 0.88; MS colour
  0.76-0.82; RGB(2.5)-TO colour 12->14 1.05; TO-SGB gap 12->14 +0.014/+0.022 (0.63; noisy, sign flips above 14).
- **[V] Reading.** At the same physics and age, W reproduces the real-track DSEP4 isochrones: turnoff colour within 1-5 mmag,
  turnoff F606W within 4-13 mmag, RGB colour within 2 mmag, and the same age derivatives of the turnoff colour,
  magnitude and mass (ratios 0.96-1.05) from 12 to 16 Gyr. W's morphology ages like DSEP's. The one systematic is a
  ~20 mmag fainter W SGB point, i.e. a 12-23 mmag smaller TO-SGB gap (this is the F11/U2 effect, +12.5 mmag there), and an
  MS colour that reddens ~20 % more slowly with age. **[I]** At the gap's age slope (~0.014-0.022 mag/Gyr) the gap offset
  alone could be worth up to ~+1 Gyr of W age if a fit leans on the SGB, and ~0 if it is turnoff-driven (the turnoff
  agrees); it is not a domain failure. Either way: **W is not broken at
  15-16 Gyr for M15**; W and DSEP4 differ at the 10-20 mmag level, not in kind.

### 2b. M30, M55 (and controls NGC 4147, 5466, 5053): W vs Ying's Zenodo isochrones, cocoef >= 1 sets only
- **[V]** `why/same_physics.py <CL> 25|20` + `same_physics_clean.py`; outputs `why/same_physics_<CL>.csv/.txt` and
  `why/same_physics_<CL>_clean.txt`. Sets: M30 494, M55 498, NGC 4147 490, NGC 5466 513, NGC 5053 492 of the 1000 W runs
  are in Zenodo with cocoef >= 1 (`why/sp_<CL>.log` line 1); 25 (M30, M55) or 20 sampled. His magnitudes carry his PHOENIX
  BCs, W the fit's MIST table, so absolute F606W offsets include ~40-90 mmag of BC (A6 F-table); colour differences and age
  derivatives are much less BC-sensitive. Ying's Z is 12 % higher (F22). After cleaning, 10-20 runs per age.
- **[V] W - Ying, median over runs (16-84 % in the files):**

  | cluster | age | TO colour | TO F606W | SGB F606W | TO-SGB gap | MS colour | RGB(M606 2.5) - TO colour |
  |---|---|---|---|---|---|---|---|
  | M30 | 12 / 14 / 15 / 16 | -0.011 / -0.010 / -0.008 / -0.008 | -0.089 / -0.082 / -0.086 / -0.079 | +0.020 / +0.027 / +0.028 / +0.022 | -0.114 / -0.116 / -0.116 / -0.097 | -0.011 / -0.009 / -0.010 / -0.007 | +0.026 / +0.023 / +0.022 / +0.022 |
  | M55 | 12 / 14 / 15 / 16 | -0.012 / -0.009 / -0.009 / -0.009 | -0.086 / -0.064 / -0.095 / -0.094 | +0.018 / +0.017 / +0.019 / +0.022 | -0.100 / -0.068 / -0.106 / -0.110 | -0.012 / -0.009 / -0.012 / -0.013 | +0.023 / +0.021 / +0.020 / +0.019 |
  | NGC 4147 | 12 / 14 / 15 / 16 | -0.011 / -0.008 / -0.009 / -0.008 | -0.096 / -0.036 / -0.045 / -0.059 | | -0.106 / -0.049 / -0.059 / -0.070 | -0.012 / -0.008 / -0.009 / -0.009 | +0.023 / +0.016 / +0.018 / +0.020 |
  | NGC 5466 (agrees with Ying) | 12 / 14 / 15 / 16 | -0.010 / -0.008 / -0.008 / -0.008 | -0.094 / -0.096 / -0.086 / | | -0.115 / -0.114 / -0.102 / -0.124 | -0.009 / -0.009 / -0.009 / | +0.024 / +0.022 / +0.021 / +0.021 |
  | NGC 5053 | 12 / 14 / 15 / 16 | -0.013 / -0.010 / -0.010 / -0.011 | | | -0.120 / -0.115 / -0.110 / -0.111 | | +0.022 / +0.021 / +0.019 / +0.021 |

- **[V] Age derivatives, W / Ying per Gyr** (12->14, 14->15, 15->16): M30 TO colour 1.11 / 1.05 / 1.05, TO mass 1.00 /
  1.02 / 1.05, SGB F606W 1.05 / 0.99 / 0.91, RGB(2.5)-TO colour 1.17 / 1.10 / 1.04, MS colour 1.06 / 1.16 / 1.24; M55 TO
  colour 1.09 / 1.03 / 1.01, TO mass 1.03 / 0.98 / 0.99, SGB F606W 0.99 / 0.98 / 0.98, RGB(2.5)-TO 1.13 / 1.09 / 0.99;
  NGC 5466 TO colour 1.12 / 1.10 / 0.99, SGB F606W 1.01 / 1.07 / 0.97. (The TO-SGB gap derivative is noisy in his
  0.01-mag-quantised files.) **W's morphology changes with age like Ying's DSEP isochrones, and like DSEP4's (2a), up to
  16 Gyr, in every cluster.**
- **[V] Reading.** W - Ying is a fixed, age-independent shape offset (W turnoff ~10 mmag bluer and ~80-95 mmag brighter
  in F606W (part BC), SGB ~20 mmag fainter, TO-SGB gap ~100-120 mmag smaller, RGB 20-25 mmag redder relative to the
  turnoff), and it is **the same within ~10 mmag in NGC 5466, which agrees with Ying, as in M30 and M55, which do not**.
  M15 shows the same pattern against DSEP4 but ~5x smaller (2a: gap -12..-23 mmag, RGB-TO ~-2 mmag): most of the
  W-Ying offset is Ying's 2024 build/isochrone code vs ours, not W (as the README NGC 4147 section concluded).
  **[I]** Since the offset does not differ between agreeing and failing clusters, it cannot by itself be why M30 and
  M55 fail; what differs must be the clusters' data (what the observed CMDs ask of a DSEP-type model) or the boxes.
  The [I] age lever of the offsets: the RGB-TO colour offset (+0.022) is worth ~+2.5 Gyr at its -0.0085 mag/Gyr slope
  if a fit used only that feature; the 10 mmag bluer W turnoff is absorbed by E. Both apply equally to NGC 5466.

## 3. Where in the CMD the misfit is (W cells, data, frozen production code)

Script `why/residuals.py <setup> <label> <msto_v> run:age:mu:E:tag ...` (frozen code `m15_final_W14v7_1000/code`; setups
`fits/<CL>_refined/setup.json`). For each cell it rebuilds the production catalogue (RandomState(crn_seed), n_target)
and a 20x bigger model (seeds crn_seed+1..20), and reports per CMD region (relative to the setup's SGB V and the prep
MSTO V: lower RGB V < SGB-0.4; SGB SGB-0.4..SGB+0.15; turnoff ..MSTO+0.4; upper MS ..MSTO+1.0; lower MS) the star-count
fraction (z), the median ridge colour offset (obs - model, 0.05-mag V bins), and the 2D KS (big model) restricted to
sub-windows. Logs `why/res_<label>.log` (in each log the "sub-window KS" line is printed **before** its cell's header
line), tables `why/resid_<label>.csv`, maps `why/resid_<label>_<tag>.npz`. Best cells per age from the production tables:
`why/best_cells.py` -> `why/best_cells_<CL>.txt`, `why/best5_<CL>.csv`.

- **[V] Reproduction:** the production-seed KS of every cell equals the production table (M30 20814 16.5/14.61/0.011:
  0.01632 = table 0.016319; M30 21098 12.0: 0.02560 = 0.025602; M55 20441 17.0: 0.01406 = 0.014063; M55 21285 12.0:
  0.01981 = 0.019808; NGC 4147 10742 12.0: 0.01334 = 0.01334).
- **[V] Per-age best cells** (`why/best_cells_M30.txt`, `_M55.txt`; z = (KS - null mean)/null sd, null at the best cell):
  M30 null 0.01124 +- 0.00384: best z 3.33 (11.5), 3.74 (12.0), 3.91 (12.5), 3.98 (14.0), 4.03 (14.5), 2.79 (15.0, the
  only passing cell below 15.5), 1.91 (15.5), 1.61 (16.0), **1.32 (16.5)**, 1.46 (17.0); 0 passing cells at 8-14.5 Gyr.
  M55 null 0.01258 +- 0.00447: z 1.68 (11.0), 1.41 (11.5), 1.62 (12.0), 1.95 (12.5), 1.89 (14.0), 1.11 (15.0), 0.61
  (15.5), **0.33 (17.0)**; M55 passes at every age >= 11 Gyr (12 Gyr: 114 cells / 22 runs).
- **[V] Region diagnostics** (from `why/res_M30W.log`, `res_M55W.log`, `res_N5466W.log`, `res_N4147W.log`):

  | cell (run age/mu/E) | KS prod | lower-RGB ridge obs-mod | SGB ridge obs-mod | SGB count z | TO ridge | MS ridge | KS[MS only] | KS[MS+TO] | KS[RGB+SGB] |
  |---|---|---|---|---|---|---|---|---|---|
  | M30 old 20814 16.5/14.61/0.011 | 0.0163 | +0.009 | -0.007 | +3.9 | -0.000 | +0.000 | 0.0115 | 0.0153 | 0.069 |
  | M30 young 21098 12.0/14.85/0.021 | 0.0256 | **-0.046** | -0.056 | -0.5 | +0.002 | +0.001 | 0.0130 | 0.0250 | 0.101 |
  | M30 14 Gyr 21289 14.0/14.65/0.002 | 0.0265 | -0.005 | -0.015 | +3.0 | +0.002 | +0.000 | 0.0193 | 0.0295 | 0.048 |
  | M55 old 20441 17.0/13.80/0.080 | 0.0141 | -0.007 | -0.006 | +5.1 | -0.000 | +0.000 | 0.0166 | 0.0121 | 0.039 |
  | M55 young 21285 12.0/14.08/0.085 | 0.0198 | **-0.080** | -0.060 | -0.0 | +0.001 | -0.000 | 0.0150 | 0.0142 | 0.098 |
  | M55 14 Gyr 21428 14.0/13.90/0.085 | 0.0210 | -0.016 | -0.017 | +3.5 | +0.001 | -0.001 | 0.0153 | 0.0245 | 0.056 |
  | NGC 5466 best 11003 11.0/16.14/0.002 | 0.0226 | **-0.039** | -0.043 | +0.7 | | | 0.0169 | 0.0206 | 0.064 |
  | NGC 5466 12 Gyr 10094 12.0/16.06/0.000 | 0.0276 | -0.019 | -0.016 | +1.5 | | | 0.0236 | 0.0287 | 0.050 |
  | NGC 5466 old 10633 16.0/15.95/0.011 | 0.0341 | +0.013 | +0.006 | **+6.3** | | | 0.0322 | 0.0349 | 0.118 |
  | NGC 4147 best 10742 12.0/16.42/0.003 | 0.0133 | -0.014 | -0.020 | +0.0 | | | 0.0157 | 0.0187 | 0.057 |
  | NGC 4147 old 10519 16.0/16.32/0.001 | 0.0181 | +0.017 | +0.003 | **+6.8** | | | 0.0215 | 0.0236 | 0.125 |

  (obs - model < 0 = the model is redder than the data. The SGB "ridge" is a median colour in V bins on a nearly flat
  branch, so read it as an SGB-shape proxy. SGB count z > 0 = too few model SGB stars.)
- **[V] Reading.**
  1. In every cell the turnoff and MS ridges match to <= 2 mmag (E and mu absorb them). The age information sits in the
     SGB and lower RGB: at 12 Gyr the W model's lower RGB is too red relative to a matched turnoff, by **0.046 mag in
     M30 and 0.080 in M55**, against 0.039 in NGC 5466 and 0.014 in NGC 4147. The RGB+SGB-only KS halves from 12 Gyr to
     the old cell (M30 0.101 -> 0.069, M55 0.098 -> 0.039); the MS-only KS hardly cares (M30 0.0130 vs 0.0115, M55 0.0150
     vs 0.0166, i.e. M55's MS mildly prefers 12 Gyr).
  2. Ageing makes W's RGB bluer relative to its turnoff by 0.0085-0.0095 mag/Gyr (2a/2b), so a 0.046 / 0.080 RGB excess
     needs ~+5 / ~+8 Gyr if the RGB alone decided; the fit compromises at 16.5-17 with the ceiling. In M30/M55 the old
     cells then match the RGB (+0.009 / -0.007). In NGC 5466 and NGC 4147 the old cells overshoot (RGB too blue by
     0.013-0.017) and lose ~6 sigma of SGB stars (count z +6.3, +6.8) because the subgiant branch empties with age, so the
     young cells win there.
  3. The 12 Gyr best cells pick **low mixing lengths and metal-rich sets** (M30 21098: CMIXLA 1.24, [Fe/H] -2.02 against
     the -2.31 prior; M55 21285: CMIXLA 1.06, [Fe/H] -1.74 against -1.90), which redden the RGB further; the old best
     runs are normal (M30 20814: 1.72, -2.47; M55 20441: 1.57, -1.98) (`emul_W14/gc_v7/m30_1000/var/varfeh-231.<run>`
     lines 1-4, `m55_1000/var/varfeh-190.<run>`). **[I]** So at 12 Gyr no W physics set matches the turnoff/SGB shape and
     the RGB colour together: the sets that fit the MS-turnoff at 12 Gyr have red giant branches, and the RGB colour (a
     5 % population, but worth up to ~0.05 in the ECDF difference when it is shifted bodily) then dominates the 95th
     percentile of the 2D KS.
  4. W at Ying's own (mu, E) cell fails outright (M30 21098 12.6/14.81/0.03: KS 0.188; M55 21285 12.2/14.03/0.10: KS
     0.205): the turnoff ridge is 16-17 mmag too red there, the 10 mmag-bluer W turnoff (2b) not absorbed by E.
- **[I] What this says about W vs DSEP-type models.** The misfit at 12 Gyr is an RGB-relative-to-turnoff colour (plus
  SGB shape) problem. W's RGB(2.5)-TO colour equals DSEP4's within 1-2 mmag at 12-14 Gyr (2a), and is 0.022 redder than
  Ying's isochrones (2b, the same in all clusters). So with Ying's isochrones the 12 Gyr RGB excess should shrink to
  roughly 0.046-0.022 = **0.024 (M30)** and 0.080-0.022 = **0.058 (M55)**: M30 is ~half W-specific (Ying-2024 vs our
  2025 code), M55 mostly survives in his models, which is what his fiducial-line fits (F27: M30 14.1, M55 15.3, open at
  16) and his open-box 2D KS for M55 (14.12, old mode 15.65) show. The test is item 4 and the M30_yingiso / M55_yingiso refits.

### 2c. M15 triangle with identical feature code: W - Ying and DSEP4 - Ying (cocoef >= 1 sets)
- **[V]** `why/same_physics.py M15Y 20` (W vs Ying's Zenodo `M15/zenodo_ying2025/M15_MC_iso.h5`, 501 W runs with cocoef >= 1)
  and `M15DY 20` (our DSEP4 MC real-track isochrones vs Ying, 259 of the 500 production DSEP4 runs with cocoef >= 1);
  `why/same_physics_M15Y_clean.txt`, `why/same_physics_M15DY_clean.txt` (DSEP4 is defective at >= 15 Gyr, so 12 and 14 only):

  | M15, median | TO colour | TO F606W | SGB F606W | TO-SGB gap | MS colour | RGB(2.5)-TO colour |
  |---|---|---|---|---|---|---|
  | W - Ying, 12 Gyr (13 runs) | -0.011 | -0.078 | +0.027 | -0.107 | -0.012 | +0.026 |
  | DSEP4 - Ying, 12 Gyr (12 runs) | -0.016 | -0.085 | +0.005 | -0.088 | -0.010 | **+0.027** |
  | W - Ying, 14 Gyr | -0.009 | -0.076 | +0.021 | -0.097 | -0.008 | +0.023 |
  | DSEP4 - Ying, 14 Gyr (11 runs) | -0.009 | -0.101 | +0.001 | -0.096 | -0.005 | **+0.024** |
  | (2a) W - DSEP4, 12 / 14 Gyr | +0.004 / +0.001 | +0.010 / +0.004 | +0.021 / +0.023 | -0.012 / -0.022 | +0.001 / -0.002 | -0.002 / -0.001 |

- **[V] Reading.** Our real-track DSEP4 isochrones differ from Ying's 2024 isochrones exactly as W does: RGB 0.024-0.027
  redder relative to the turnoff, TO-SGB gap 0.09-0.10 smaller, turnoff 0.01-0.016 bluer. W adds only a ~0.02 fainter
  SGB point on top. So the W - Ying morphology offset that matters for M30/M55 is **not emulator error**: it is the
  difference between our model generation (2025 DSEP physics as emulated by W, and DSEP4 + pyeep isochrones) and Ying's
  2024 build + his isochrone code. **[I]** BCs do not explain it: PHOENIX - MIST is +0.035 at the turnoff and
  +0.046-0.048 at the RGB base (`scmd_tb/m15_isochrone_bc_test/README.md` lines 17-20), so converting our models with his
  PHOENIX tables would make our RGB-TO colour ~0.01 *redder*, not bluer. The known build differences (alexcoef 1.5 hack,
  the /montec/ common-block mismatch, the cocoef step, Martin's +12 % Z; README "NGC 4147: Martin Ying's isochrones vs W"),
  and his isochrone construction remain the candidates; none was isolated here.

## 4. Ying's isochrones in our pipeline, M30 and M55 (preview of the M30_yingiso / M55_yingiso refits)

- **[V] Setup.** `why/convert_ying_iso_why.py` (= `tests/convert_ying_iso.py` writing to `lit_fits/why/iso_ying/<CL>`; 8 runs
  per cluster, all read back exactly, all valid to 16 Gyr); `why/setup_<CL>_yingiso.json` = the production
  `fits/<CL>_refined/setup.json` with only `iso`, `iso_format` ("dsep") and `ages` (8-16 by 0.2) changed;
  `why/rescore.py`: for each (run, age), KS (production seed and n_target) at Ying's own best (mu, E) for that (run, age)
  from `Catherine/M30/utile/M30_chi2_2dks.csv` / `Catherine/M55/utile/M55_2dks_chi2.csv`, then a local (mu, E)
  optimisation (7x7 coarse + 5x5 fine, 74 cells). z uses the production W null of the cluster (M30 0.01124 +- 0.00384,
  M55 0.01258 +- 0.00447). Results `why/rescore_M30.csv`, `why/rescore_M55.csv`, logs `why/rs1.log`-`rs6.log` (rs3 timed
  out after its 5th cell had not finished; the 4 finished cells are in the csv).
- **[V] His own pipeline** (his files, per-age minimum of his KS over all his runs, `why/ying_cells.txt`): M30 8: 0.104,
  10: 0.041, 11: 0.0162, **12: 0.0114**, 13: 0.0153, 14: 0.0183, 15: 0.0201, 16: 0.0259 (monotone rise above 12);
  M55 11: 0.0148, **12: 0.0138**, 13: 0.0166, 14: 0.0211, 15: 0.0206, 16: 0.0194 (a second, shallower minimum at 16;
  his box E >= 0.08).
- **[V] One change, same physics sets** (our pipeline, data, null and rule; only the isochrones differ). W = best cell
  per (run, age) of the production grid + refinement (`why/w_same_runs.txt`); Ying = local optimum around his cell
  (an upper bound on his KS, so the comparison favours W):

  | cluster run (CMIXLA, [Fe/H]) | age | W KS (z) | Ying-iso KS (z) | Ying-iso cell (mu, E) |
  |---|---|---|---|---|
  | M30 20264 (1.72, -2.16) | 12 | 0.0261 (+3.86) fails | **0.0170 (+1.49) passes** | 14.811, 0.0247 |
  | M30 21367 (1.64, -2.12) | 12 | 0.0274 (+4.20) | **0.0174 (+1.59)** | 14.822, 0.0277 |
  | M30 20201 (1.59, -2.24) | 12 / 13 / 14 | 0.0290 (+4.63) / - / 0.0306 (+5.03) | 0.0204 (+2.38) / 0.0196 (+2.17) / 0.0243 (+3.40) | |
  | M30 20264 | 14 / 16 | 0.0293 (+4.69) / 0.0852 | 0.0252 (+3.62) / 0.205 | |
  | M30 20814 (1.72, -2.47) = W's best | 16 | **0.0190 (+2.03)** | 0.0278 (+4.32) | 14.590, 0.0062 |
  | M30 20934 / 20865 / 20482 | 15 / 16 / 14 | 16 Gyr: 0.0300 / 0.0314 / - | 0.0290 (+4.61) / 0.0354 (+6.27) / 0.0270 (+4.10) | his best >= 14 Gyr cells |
  | M55 20636 (1.46, -1.77) | 12 | 0.0201 (+1.68) | **0.0118 (-0.19)** | 14.002, 0.0849 |
  | M55 20329 (1.63, -1.77) | 12 / 14 / 16 | 0.0253 (+2.85) / 0.0245 / 0.0345 | **0.0129 (+0.07)** / 0.0301 (+3.92) / 0.0825 | 14.030, 0.0985 |
  | M55 20261 (1.64, -1.98) | 16 | 0.0248 (+2.74) | 0.0230 (+2.34) | 13.822, 0.0793 |
  | M55 21102 (1.66, -2.02) | 16 | 0.0273 (+3.28) | 0.0221 (+2.12) | 13.815, 0.0826 |
  | M55 20441 (1.57, -1.98) = W's best (17 Gyr: 0.0141) | 16 / 12 | 0.0211 (+1.90) / 0.0692 | 0.0245 (+2.66) / 0.0264 (+3.09) | |
  | M55 20259 | 14 | 0.0336 (+4.70) | 0.0225 (+2.22) | |
  | M55 21285 (cocoef 0.54) = W's best 12 Gyr | 12 | 0.0198 (+1.62) | 0.129 (+26) | (his cocoef < 1 half, F02) |

  For comparison, the best W cell anywhere: M30 0.0163 (z +1.32, 16.5 Gyr), M55 0.0141 (z +0.33, 17.0 Gyr, box corner).
- **[V] Residuals of the Ying-iso cells** (`why/res_M30Y.log`, `why/res_M55Y.log`; same regions as item 3): at 12 Gyr the
  lower-RGB ridge obs - model is **+0.005 / -0.007 (M30 20264 / 21367)** and **-0.021 / -0.011 (M55 20636 / 20329)**,
  against W's -0.046 (M30) and -0.080 (M55) at its best 12 Gyr cells; SGB ridge -0.013 / -0.023 and -0.027 / -0.022
  (W -0.056 / -0.060); SGB counts z +0.2-1.9 (fine). At 16 Gyr Ying's isochrones overshoot like W does in NGC 5466/4147:
  RGB too blue (+0.026 M30; +0.011-0.014 M55) and too few SGB/turnoff stars (z +4.0-5.9).
- **[V] Reading.** With his isochrones, our pipeline, data, statistics and rule give passing **12 Gyr** fits for M30
  (z +1.5, KS 0.0170) and M55 (z -0.2, KS 0.0118, better than any W cell), and fail or rank lower at 15-16 Gyr. For the
  same physics sets W fails at 12 Gyr and wins at 16. So the M30/M55 old ages are set by the isochrones, not by the data,
  the 2D KS, the null, the weighting rule or our CMD preparation. **[I] caveats:** 8 runs per cluster with a local search
  (the refits use the full grid); Ying's 16 Gyr cells were searched only near his own (box-limited) optimum and the M55
  open-box old mode (E < 0.08, F06) was not explored; his isochrones carry PHOENIX BCs (which the calibration stars
  disfavour, `m15_isochrone_bc_test` result 4).

## 5. M15: why W needs E68 ~0.03, and W vs DSEP4 vs Ying-iso in the same pipeline

- **[V]** `why/m15_E_by_age.txt` (production tables `m15_final_W14v7_1000_refined`, `m15_final_mc_refined`,
  `m15_final_yingiso_refined`, `combined_2d_ks_results.csv`; z with each fit's own null, 0.0077 +- 0.0026). Best cell per
  age (whole grid), and the median E of the 20 best runs at that age:

  | age | W: z, mu, E (median E) | W within mu >= 15.30: z (median E) | DSEP4: z, mu, E (median E) | Ying-iso: z, mu, E (median E) |
  |---|---|---|---|---|
  | 12 | +3.52, 15.52, 0.069 (0.077) | +3.52 (0.077) | +3.92, 15.56, 0.072 (0.082) | **+0.10**, 15.47, 0.067 (0.077) |
  | 13 | +3.67, 15.41, 0.041 (0.052) | +3.67 (0.052) | **+2.52**, 15.45, 0.057 (0.064) | +0.53, 15.36, 0.043 (0.064) |
  | 14 | +1.92, 15.27, 0.025 (0.033) | +2.01 (0.036) | +2.56, 15.53, 0.079 (0.060) | +1.47, 15.30, 0.043 (0.046) |
  | 15 | +1.29, 15.18, 0.013 (0.026) | +1.96 (0.028) | +3.59, 15.31, 0.061 (0.046) | +2.36, 15.30, 0.047 (0.049) |
  | 16 | **+0.95**, 15.26, 0.063 (0.033) | **+1.40** (0.067) | (grid top 15) | +5.93, 15.30, 0.059 (0.060) |

  Grids: W mu 15.15-15.60, DSEP4 and Ying-iso mu 15.30-15.60; all E 0-0.12.
- **[V] Reading.**
  1. **At a fixed age all three isochrone sets want the same reddening** (12 Gyr: median E 0.077 / 0.082 / 0.077), and
     E falls with age for all three (age-reddening degeneracy: older turnoffs are redder). Together with 2a (W's turnoff
     colour = DSEP4's within 1-5 mmag), this shows that W's E68 ~0.03 is a consequence of W picking 14-16 Gyr, not a W
     colour offset. The question is only why W picks old ages.
  2. Ying's isochrones prefer 12-13 Gyr (z +0.10 / +0.53) and fail at 16 (+5.9). DSEP4, our real-track isochrones with
     the same physics and code family as W, fails at 12 (z +3.92) like W (+3.52), has its best at 13-14 (+2.5), and
     cannot pass 15 cleanly (its isochrones are defective near its 15.1-16.1 Gyr age limits, 2a). W, even inside DSEP4's
     grid, keeps improving to 16 (+1.40). So in M15 **part of the old pull is shared by DSEP4** (both reject 12 Gyr, where
     Ying's isochrones fit) and **part is W-specific** (W prefers 15-16 where DSEP4 prefers 13-14). **[I]** The W-specific
     part matches the one systematic W-DSEP4 difference of 2a: W's SGB point 0.02 mag fainter and its TO-SGB gap
     0.012-0.023 smaller, worth ~1-1.5 Gyr at the gap's 0.014-0.022 mag/Gyr slope. The shared part is the
     model-generation offset of 2c (RGB-TO +0.024-0.027, gap -0.09 relative to Ying's isochrones).

## Figure
- `why/ridge_residuals.png` (`why/fig_residuals.py`, from `why/resid_<label>_<tag>.npz`). Left: observed minus model ridge
  colour against F606W for the W best 12 Gyr cell (red), the W best old cell (blue) and the Ying-iso 12 Gyr cell (green),
  M30 (top) and M55 (bottom). Right: Hess residual maps. **[V]** Below the SGB all three match to a few mmag. Above it,
  W at 12 Gyr is too red by 0.04-0.06 (M30) and 0.06-0.10 (M55) all the way up the RGB. Ying's 12 Gyr isochrones and W at
  16.5-17 Gyr are within ~0.01-0.02. The red/blue RGB stripe pair in the W 12 Gyr maps shows the same thing. Every map
  also shows the narrow-model-MS pattern (the known 0.005-0.009 mag width deficit, F20), the same in all cells.

## Conclusion

**Verdict: not a W (emulator) failure, and not a property of DSEP-type isochrones in general. It is the morphology of
our current model generation (W and DSEP4 alike) against these clusters' subgiant and lower giant branches.** In M15 a
smaller W-only part (W's ~0.02 mag fainter SGB) adds ~1-2 Gyr on top. Data, statistics and inputs are ruled out as the
cause for M30 and M55.

Evidence, in order of strength:
1. **One-change test, same physics sets [V] (section 4).** Our pipeline, data, null and rule, with only the isochrones
   swapped to Ying's own. They fit M30 at 12 Gyr (KS 0.0170, z +1.5, run 20264; W gives 0.0261, z +3.9, for the same set
   and age) and M55 at 12 Gyr (0.0118, z -0.2, run 20636; W 0.0201, z +1.7). The M55 cell is better than any W cell
   anywhere. His isochrones rank worse at 15-16 Gyr (M30 z +4.3 to +6.3; M55 +2.1 to +2.7). So the data and the 2D-KS
   machinery give Ying-like ages when given Ying's models.
2. **Where the misfit is [V] (section 3, figure).** With the turnoff and MS matched to <= 2 mmag, W's 12 Gyr models have
   a lower RGB 0.046 (M30) / 0.080 (M55) mag too red and a mis-shaped SGB. Ageing W to 16.5-17 Gyr makes the RGB bluer
   relative to the turnoff (-0.009 mag/Gyr), and that removes it. Ying's isochrones at 12 Gyr already match it
   (+0.005 / -0.021). The MS alone carries almost no age preference (M30 MS-only KS 0.0130 at 12 vs 0.0115 at 16.5;
   M55 0.0150 vs 0.0166). In NGC 5466 and NGC 4147 W's 12 Gyr RGB is also too red (0.039, 0.014), but there the old cells
   overshoot (RGB too blue, SGB emptied, count z +6.3 / +6.8), so the young cells still win. Whether a cluster "fails" is
   therefore set by how large the RGB-TO colour excess of our models is against that cluster's data. It is largest in
   M55 and M30.
3. **W reproduces real-track DSEP4 [V] (2a).** Same var sets, BCs and Z, M15, 12-16 Gyr: turnoff colour within 1-5 mmag,
   turnoff F606W within 4-13 mmag, RGB-TO colour within 1-2 mmag, and the same age derivatives (ratios 0.96-1.05). The one
   systematic is a 0.02 mag fainter W SGB point, i.e. a 0.012-0.023 smaller TO-SGB gap.
4. **The offset from Ying's isochrones is ours, not W's [V] (2b, 2c).** DSEP4 - Ying in M15: RGB-TO +0.027 / +0.024,
   gap -0.09. W - Ying: +0.026 / +0.023, gap -0.10. This is the same in all six metal-poor clusters, and in NGC 5466,
   which agrees with Ying, as in M30 and M55. PHOENIX vs MIST BCs push the other way [I]. The cause lies in Ying's 2024
   build and isochrone code versus our 2025 physics + pyeep isochrones. It has not been isolated.
5. **Training domain [V] (section 1).** Every M30, M55, M55A and M15 set is inside W's training ranges, apart from the
   diffusion floor (0.5 vs 0.6). That floor is shared by ~23 % of every cluster's sets, including the agreeing ones.
   Turnoff-mass training tracks reach the tip at 14-19 Gyr, so 15-17 Gyr is not an extrapolation. [alpha/Fe] = 0.6 is
   one of the best-populated grid values.
6. **M15 reddening [V] (section 5).** At a fixed age W, DSEP4 and Ying-iso all want the same E (12 Gyr: median E
   0.077-0.082). W's E68 ~0.03 follows from its 15-16 Gyr ages, not from a W colour offset. DSEP4 also rejects 12 Gyr
   (z +3.9, like W's +3.5), where Ying's isochrones fit (+0.1). DSEP4's best is 13-14 Gyr; W's, even inside DSEP4's
   mu >= 15.30 grid, is 16 Gyr. **[I]** Most of the M15 old pull is shared with DSEP4; ~1-2 Gyr is W-specific, through
   the SGB offset of point 3.

What this does not settle [I]:
- **Which models are right.** Ying's isochrones fit these clusters better at 12 Gyr. But his 2024 build has known defects
  (alexcoef hack, /montec/ mismatch, cocoef step: half his sets never fit) and uses PHOENIX BCs that the calibration
  subdwarfs reject. Our models fit the subdwarfs (`m15_isochrone_bc_test`). A better fit of an SGB/RGB colour does not
  establish the better physics.
- **Which Ying-vs-ours physics or code difference makes the RGB-TO offset of ~0.025 mag.** The next decisive test is to
  isolate it on a few tracks: DSEP4 or dsepX with alexcoef 1.5, Martin's getz, and Ying's isochrone code run on our
  tracks, one at a time.

What the driver's refits will settle:
- **M30_yingiso, M55_yingiso.** These are full grids with Ying's isochrones and the literature boxes. They will show
  whether the 12 Gyr preference found here on 8 runs holds over ~1000 runs: strict posteriors near 12-13 Gyr, not at the
  ceiling, and passing cells at literature (mu, E). That confirms "isochrone set, not data or statistics" as a posterior
  statement. They will also show how much weight goes to the M55 open-box old mode (E < 0.08), which this preview did
  not search.
- **M55A_W (W, [alpha/Fe] + 0.2).** This shows how far the corrected alpha prior moves W's M55 age. W's RGB-TO excess
  is a model property, and [alpha/Fe] changes colours by <= 4 mmag (bc test 1) [I]. So expect a shift of order the -1.4
  Gyr reweighting estimate through Z, with W still preferring old ages and the RGB excess intact. If M55A_W still piles at
  the ceiling, the M55 failure is confirmed as the model-morphology effect above, not the alpha prior.
- **M30_W, M55_W with literature boxes.** These test only the boxes. Item 3 shows that the W old preference comes from
  the RGB/SGB colour at a matched turnoff, which no (mu, E) choice removes, so expect them to stay old and at the
  ceiling [I].
- **M15.** No refit is scheduled. A DSEP4 grid with the mu floor at 15.15 and ages to 16 Gyr from complete tracks
  (MC on, `LMonteCarlo=.TRUE.` for every [alpha/Fe]) would show whether DSEP4 stays at 13-14 or follows W older.

Files written (all in `lit_fits/why/`): `train_domain.py/.txt`, `labels_small.npy`, `tracks1_mc.txt`,
`var_domain.py/.txt`, `var_domain2.txt`, `same_physics.py`, `same_physics_clean.py`,
`same_physics_<CL>[_clean].txt/.csv` (CL = M15, M15Y, M15DY, M30, M55, NGC4147, NGC5466, NGC5053), `sp_*.log`,
`best_cells.py`, `best_cells_<CL>.csv/.txt`, `best5_<CL>.csv`, `residuals.py`, `res_*.log`, `resid_*.csv/.npz`,
`convert_ying_iso_why.py`, `iso_ying/{M30,M55}/`, `runs_ying_*.txt`, `setup_{M30,M55}_yingiso.json`, `rescore.py`,
`rescore_{M30,M55}.csv`, `rs1-6.log`, `ying_cells.txt`, `w_same_runs.txt`, `m15_E_by_age.txt`, `fig_residuals.py`,
`ridge_residuals.png`. Nothing outside `lit_fits/` was modified; no Slurm jobs. The code here is not yet backed up to
`polaris` (agent rule: no commits; the driver backs up code).
END OF REPORT

14. *Why the old ages win, especially with W* (2026-12-18; `compare/why_old/README.md`).
    - **[V]** On the same physics sets, W is worse than the real tracks at the published age: +0.0067 KS in M30, +0.0032
      in M15 (1.7 and 1.2 null sd).
    - **[V]** W is better than the real tracks and Ying's isochrones at old ages: -0.0093 in M30, -0.0042 in M15. The
      references are weak above 14 Gyr.
    - **[V]** The strict weight and the 3 sigma cut turn this into old:young weight of 580:79 in M30 and 755:37 in M15.
      For DSEP4 the same ratios are 0:814 and 15:345.
    - **[I]** The young-side loss is emulator-specific: about 70 % of it is the age-head masses (item 8). The old side is
      helped by our 2025 physics' red giant branch (2b/2c) and possibly the 0.69 Msun seam (ymatch README, trackfix).
    - **[M] Tested 2026-12-19 (`compare/agehead_v8/README.md`): the age head.** CONF1DENCE-W 5fc61d1 (W ext + age head
      v8) was run on the same 60 M30 sets, box, data and pipeline. On the 50 sets every fit kept:
      - production W 15.46 +- 1.54 Gyr; W ext + v8 12.63 +- 1.18;
      - the real DSEP4 tracks 12.49; Ying 12.34;
      - old weight 85 % -> 8 %;
      - young-age KS gap to the real tracks +0.0067 -> +0.0007.
      The v7 age-head masses caused W's old M30 ages. The small remaining old weight comes mostly from 20814, the seam set.
