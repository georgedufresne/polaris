# HYPO: hypothesis tests for the RGB-colour / age gap (M30, M55; W and DSEP4 vs Ying's isochrones)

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


Started 2026-12-14 (agent HYPO-prep). Request: "let's do all those tests as long as they're tests". Nothing in
production is changed; all files live in `lit_fits/hypo/`. Login-node tests: T2, T3, T7. Slurm job specs (run by the
driver): T1, T5, T6, T8. Test 4 (DSEP4 with Ying's build differences) is run by the driver and compared by HYPO2.

Verified = computed/read by this agent with the file/line cited. Inferred = interpretation.

## 0. Common design of the rescoring tests (T1, T5, T6, T8) [plan; status below per test]

- **Replay check [V]:** `hypo/work/time_cell.py` with the frozen code and `fits/M30_refined/setup.json` gives KS 0.0163191
  at M30 run 20814, 16.5 Gyr, mu 14.61, E 0.011 (= WHY.md sect. 3 / production 0.016319), 0.73 s per cell on the login node.
- **Runs:** 300 runs per fit, drawn once per fit with `numpy.random.default_rng(20261214)` from the fit's `runs.txt`
  (the same runs in every test and in the production comparison). **Ages:** every 0.2 Gyr (W 8.0-17.0, 46 ages;
  Ying-iso 8.0-16.0, its own 0.2 grid), below each run's production age limit. Both are subsamples, stated with every number.
- **Per (run, age):** start = the production best (lowest-KS) cell of that (run, age) in the fit's refined table; re-score
  it under the modified setup, then descend over the 8 neighbours on the fit's grid nodes (mu step 0.01, E step 0.001, grid
  bounds of the fit's setup, as `scmd_tb/ks_refine/refine.py`), every cell drawn from RandomState(crn_seed) (production
  CRN), scored with the frozen stage 3. Code `hypo/code/hypo_rescore.py` (frozen code imported read-only; the test change
  is applied to the Setup or, for T5/T6, to the Context object in this script).
- **Null:** bootstrap at the test's new best cell, 3000 realisations, fresh reference + AST resample (= production
  `bootstrap.run_slice` settings), under the modified setup.
- **Posteriors:** `posterior_lit.py` (production strict rule = variant `prod` on a non-production dir, and the primary
  literature prior `prior`) on the rescored rows, against the same script on the production rows of the same runs and ages
  (`PROD`: all production rows; `PRODLOCAL`: production rows restricted to the 3x3 neighbourhood of the start cell, the
  same cell footprint the descent scores; both with the production null).
- Layout: `hypo/runs/<TEST>/<FIT>/` (setup.json, runs.txt, age_limits.json, start_cells.csv, units/, combined_2d_ks_results.csv,
  bootstrap/, posterior_lit/), `hypo/runs/PROD|PRODLOCAL/<FIT>/`; Slurm stages `hypo/jobs/<test>_{desc,boot,post}`.

## T1. Giant-branch exclusion (Slurm; specs `jobs/t1_desc`, `t1_boot`, `t1_post`)
- **Hypothesis:** the old W ages come from the lower RGB (WHY.md sect. 3: at 12 Gyr W's lower RGB is 0.046 (M30) /
  0.080 (M55) mag too red at a matched turnoff). If the giant branch is the sole driver, a 2D KS restricted to MS +
  turnoff + subgiant moves the W M30/M55 posteriors to Ying-like ages; Ying-iso fits should barely move.
- **Design:** one change, `ks_window` F606W range [sgb_v - 2, sgb_v + 2] -> [sgb_v - 0.4, sgb_v + 2] (colour range
  unchanged), applied to the observed and the model stars alike. **Cut justification [V]:** sgb_v is the fiducial point
  0.05 mag redder than the turnoff (`inputs/<CL>/prep.json`); on the observed fiducials (`inputs/<CL>/fiducial_lines.csv`)
  the colour changes by 0.021-0.024 mag per 0.1 mag at sgb_v (the flat subgiant branch), 0.016-0.017 at sgb_v - 0.4 (the
  knee), and 0.006-0.008 at sgb_v - 0.8..-1.0 (the steep RGB) in all four clusters (M30 colours at sgb_v +0.3..-1.0:
  0.449/0.459/0.476/0.497/0.521/0.543/0.563/0.580/0.595/0.607/0.626/0.639). sgb_v - 0.4 is also the bright edge of the
  "SGB" region of WHY.md's residual analysis, so T1 removes exactly WHY's "lower RGB" region and keeps its SGB region.
  Observed stars removed by the cut [V, slice test]: M30 8441 -> 8052 (389, 4.6 %).
- **Outcomes:** W M30/M55 posterior drops to ~12-13 Gyr -> the RGB colour alone drives the old ages; stays at 15-17 ->
  the subgiant/turnoff also prefers old W ages (WHY's SGB ridge offset -0.056/-0.060 at 12 Gyr); NGC 5466 (control)
  should not move much; Ying-iso fits staying put says the rescoring itself is neutral.
- **Slice test [V]** (`code/hypo_rescore.py slice T1 M30_W 21098 12.0`, login node): start cell (mu 14.85, E 0.021) KS
  0.02560 (production) -> 0.02822 under T1, a local minimum (9 cells, 0.9 s/cell); M30_Y run 20023 12.0: 0.06414 -> 0.06815.

## T5. Bolometric corrections at the alpha-enhanced [M/H] (Slurm; `jobs/t5_*`)
- **Hypothesis:** the production W fits use one scaled-solar MIST BC table at the cluster's [Fe/H] node; alpha-enhanced
  atmospheres (proxied by [M/H]) could change the RGB-TO colour.
- **Design:** per run, a MIST ACS/WFC table at [M/H] = [Fe/H] + log10(0.638 f + 0.362), f = 10^[alpha/Fe] (run's own var
  values), rounded to 0.01 dex and linearly interpolated between the bracketing MIST [Fe/H] nodes (`t5/make_bc_mh.py`,
  108 tables in `t5/bc/`, per-run list `t5/mh_runs.csv`; a node reproduces `inputs/bc/bc_mist_acs_wfc_fehm200.npz`
  exactly, max |diff| 0.0). The table is swapped per run in `hypo_rescore.py` (TestContext.model), nothing else changes.
  Median [M/H] of the sampled runs: M30 -2.02 (node table -2.25), M55 -1.77 (-2.00), NGC 4147 -1.54 (-1.75), NGC 5466
  -1.85 (-2.00) (`t5/make_bc_mh.log`).
- **Login-node size check [V]** (`t5/bc_effect.py` -> `t5/bc_effect.txt`, 12 runs per fit, W isochrones at 12 and 16 Gyr,
  [M/H] table minus production table): RGB(M606 2.5)-TO colour **-0.0005 to -0.0013 mag** (RGB bluer relative to the TO:
  the right sign, but 20-60x smaller than the 0.025-0.08 needed); TO colour -0.0005 to -0.0021 (absorbed by E); TO and SGB
  F606W -0.003 to -0.012 (absorbed by mu); TO-SGB gap +0.0002 to +0.0007. **[I]** Expected age shift <~ 0.15 Gyr
  (1.3 mmag / 0.0085 mag per Gyr); the Slurm rescoring measures it. Slice test [V]: M30 21098 12.0, start KS 0.02560 ->
  0.03974 (the TO moved by -5 mmag in F606W), descent 3 steps to (14.86, 0.024) KS 0.02597, 20 cells.
- **Outcomes:** a posterior shift of more than ~0.3 Gyr would contradict this size check (worth investigating); <0.3 Gyr
  rules BCs at [M/H] out as the cause.

## T6. M55 proper-motion membership (Slurm; `jobs/t6_*`)
- **Data [V]:** HUGS NGC 6809 meth1 catalogue (Nardiello et al. 2018; MAST HLSP hugs,
  `lit_fits/dl/hugs_ngc6809/hlsp_hugs_hst_wfc3-uvis-acs-wfc_ngc6809_multi_v1_catalog-meth1.txt`, 46,697 stars, membership
  probability col. 33 **in percent**, -1 = no PM; 13,877 with PM). Cross-match `t6/match_hugs.py` (log `t6/match_hugs.log`):
  RA/Dec offset (-82, -126) mas, then an affine fit of our ACS (x, y) to HUGS (X, Y) on 5,162 bright stars, rms 0.044 HUGS
  px; 36,148 of our 47,161 stars matched within 0.75 px and |dF606W| < 0.2 (median |dV| 0.023, median sep 0.04 px).
- **Fit stars [V]** (`t6/count_nonmembers.py` -> `t6/nonmembers.txt`; production ridge-cut, zp-corrected M55 fit stars,
  6,206 in the window): 6,133 matched, 4,449 with a PM; **non-members (< 50 %): 8** (lower RGB 3, SGB 2, turnoff 0,
  upper MS 2, lower MS 1); < 90 %: 61 (lower RGB 7, SGB 6, turnoff 20, upper MS 16, lower MS 12). The ridge cut already
  removes nearly all field stars (the HUGS membership is bimodal: 79 matched stars at 0-1 %, 12,231 at 95-99 %).
- **Design:** `MembersContext` in `hypo_rescore.py`: the production context, then the 8 measured non-members (< 50 %)
  are removed from the observed fit stars and n_target follows the observed count (6206 -> 6198, the production rule);
  stars without a PM are kept (dropping them would impose the WFC3 field's footprint, which the model does not have).
  Slice test [V]: M55 W run 20024 12.0 start KS 0.10527 -> 0.10501.
- **[I] Expected:** no measurable change (0.13 % of the stars, 5 of them on the giant/subgiant branches). Fits: M55_W, M55_Y.

## T8. Independent per-filter artificial-star errors (Slurm; `jobs/t8_*`)
- **Design:** the frozen code already has this option: `ast_errors = "independent"` (per-filter completeness and error
  draws in (radius, mag) bins, PhotoPropI.f90/MakeTestCMD; `m15_final_W14v7_1000/code/isochronetoolbox/scmd/ast.py:515-519`),
  the same option the M15/47 Tuc independent-error runs used (`scmd_tb/m15_final_indeperr/setup.json`). So no code copy is
  needed: the one change is the setup field `nearest` -> `independent` (nothing in the frozen code is edited).
- **Hypothesis:** Ying's error model (wider MS/RGB) changes the age preference. Prior evidence (memory
  m15-ast-errors-correlated): M15 with independent errors went older (14.6, 4.2 sigma) and fit worse; 47 Tuc fit worse.
- **Slice tests [V]:** M30 W 21098 12.0: start KS 0.02560 -> 0.03348, one step to (14.86, 0.021) 0.03179; M30_Y 20023
  12.0 0.06414 -> 0.06744 -> 0.06676; M55 W 20024 14.0 0.04965 -> 0.05029 -> 0.04925. Peak memory 0.43 GB.

## Slurm job specs (READY 2026-12-14 02:31)
- Script `code/hypo_task.sbatch` (env TEST, STAGE, NT; task = SLURM_ARRAY_TASK_ID + TASK_OFFSET; every task skips
  finished outputs). Stages (`jobs/<name>/job.json`, run in name order by the driver):
  | stage | tasks | time | after | what |
  |---|---|---|---|---|
  | a_prod_post | 7 | 1 h | - | posterior_lit on PROD and PRODLOCAL (production rows of the same runs/ages) |
  | b_t1_desc / b_t5_desc / b_t6_desc / b_t8_desc | 300 / 160 / 60 / 300 | 6 h | - | descents (units = fit x run, contiguous blocks) |
  | c_t1_boot / c_t5_boot / c_t6_boot / c_t8_boot | 105 / 60 / 30 / 105 | 2 h | b_<t>_desc | null, 5000 realisations per fit in 15 parts |
  | d_t1_post / d_t5_post / d_t6_post / d_t8_post | 7 / 4 / 2 / 7 | 1 h | c_<t>_boot, a_prod_post | merge, collect null, posterior_lit; the check also writes runs/<T>/SUMMARY.md |
- **Login-node tests of the sbatch script [V]** (sandbox root HYPO_RUNS=runs/_sandbox, one run per fit = the run with
  the best production cell, one age; the sandbox was deleted afterwards): desc T1 (7 fits, 4-12 cells per (run, age),
  4-8 s each), T5 (6-30 cells; 30 for NGC 4147/5466, where the [M/H] table moves the start cell), T6, T8 (6-12 cells);
  boot T1 (all 7 fits, 2 parts x 2 realisations, ~1.5 s per realisation); post T1 (merge + collect + posterior_lit, rc 0);
  PROD post task 1 (M30_Y, real output, 34 s); the check command and hypo_summary.py run. All rc 0.
- **CPU estimate [I]:** ~5.5 min per (fit, run) unit for T1/T6/T8 (46 ages x ~9 cells x 0.8 s), ~8 min for T5:
  T1 ~190, T8 ~190, T5 ~160, T6 ~55, nulls 18 x 5000 x 1.6 s ~ 40, posteriors < 5: **~640 CPU-h** (cap 3000).
- **For HYPO2:** after d_<t>_post, read `runs/<T>/SUMMARY.md` (test vs PROD vs PRODLOCAL per fit: strict and prior ages,
  best z, per-age best z). A failed stage can be completed by resubmitting the same array (finished outputs are skipped).

## T3. Isochrone construction vs tracks vs colour transformation (login node) — first results
- **What is on disk [V]:** Ying's MC tracks are gone: `Catherine/{M30,M55,M15,NGC5466,47Tuc}/tracks/` are empty (his
  runner `Catherine/run/runmc.sh:62,196-199` tarred tracks there). His theoretical isochrones exist for M15 only
  (`Catherine/M15/outiso/feh227.<run>`: EEP, mass, log g, log Teff, log L, ..., V, V-I, F606W, F606W-F814W; 20,000 files
  incl. `feh227cmd.<run>`; M30/M55 outiso are empty). His isochrone code: `Catherine/dsep3/iso/iso2.f` (May 2022,
  "stripped down" iso code with PHOENIX/VandenBerg-Clem colours; its output header is exactly the format of his MC files,
  `iso2.f:1755,1797-1801`; whether this exact version made his 2024 MC isochrones is not documented [I]). So the direction
  "our pyeep on his tracks" is impossible; done instead: **his code on our DSEP4 M15 tracks** (which carry the DSEP `.iso`
  files his code reads), plus MIST BCs applied to his own theoretical isochrones.
- **Method [V]:** `t3/iso2` = `iso2.f` copied (md5 443256ae...) and compiled (`gfortran -std=legacy -O1`); `t3/run_iso2.sh RUN`
  feeds it our tracks `M15/tracks_dsep4mc/<run>/iso_m*.gz` (MC var header stripped; 23-24 tracks 0.20-1.15 Msun; PHOENIX
  tables of `Catherine/dsep3/iso/phx` linked read-only; REFZ/REFX of `iso.nml`), ages 12-16 Gyr -> `t3/out/iso2.<run>`.
  `t3/compare.py` -> `t3/compare.txt/.csv`. Sets: M15 10010 ([Fe/H] -2.29, [a/Fe] 0.4, alpha_MLT 1.60, KTTAU 5),
  10027 (-2.22, 0.4, 1.83, 0), 10011 (-2.34, 0.2, 1.47, 5): production DSEP4 MC runs, his cocoef >= 1.
  A = our tracks + pyeep + MIST (the m15_final_mc isochrones); B = our tracks + his iso2 (B1 its PHOENIX colours, B2 MIST
  on its L/Teff/g); C = his tracks + his code (C1 = his published colours = Zenodo; C2 = MIST on his L/Teff/g).
- **Result [V]** (median of 3 runs; 12 / 13 / 14 Gyr):

  | feature | iso code B2-A | tracks/build C2-B2 | his colours vs MIST C1-C2 | iso2 PHOENIX vs MIST B1-B2 | total ours-Ying A-C1 |
  |---|---|---|---|---|---|
  | RGB(M606 2.5)-TO colour | -0.0012 / -0.0010 / -0.0007 | -0.0018 / -0.0021 / -0.0020 | **-0.0233 / -0.0214 / -0.0211** | +0.0143 / +0.0136 / +0.0126 | **+0.0284 / +0.0256 / +0.0193** |
  | RGB(M606 1.5)-TO colour | -0.0015 / -0.0013 / -0.0009 | -0.0041 / -0.0037 / -0.0034 | -0.0256 / -0.0231 / -0.0231 | +0.0144 / +0.0140 / +0.0137 | +0.0330 / +0.0293 / +0.0225 |
  | TO colour | +0.0017 / +0.0015 / +0.0010 | +0.0023 / +0.0019 / +0.0015 | +0.0076 / +0.0055 / +0.0047 | +0.0344 / +0.0348 / +0.0352 | -0.0132 / -0.0107 / -0.0062 |
  | TO F606W | +0.036 / +0.032 / +0.036 | -0.009 / -0.011 / -0.013 | +0.060 / +0.024 / +0.080 | +0.042 / +0.040 / +0.041 | -0.094 / -0.044 / -0.104 |
  | SGB F606W | +0.006 / +0.005 / +0.005 | +0.015 / +0.017 / +0.023 | -0.035 / -0.023 / -0.037 | +0.048 / +0.045 / +0.050 | -0.001 / -0.004 / +0.010 |
  | TO-SGB gap | +0.030 / +0.027 / +0.036 | -0.024 / -0.028 / -0.034 | +0.091 / +0.046 / +0.118 | -0.000 / -0.003 / -0.005 | -0.105 / -0.045 / -0.113 |
  | MS colour (TO+0.6..1.4) | +0.001 / -0.003 / -0.007 | -0.001 / -0.001 / -0.002 | +0.008 / +0.004 / +0.008 | +0.037 / +0.038 / +0.039 | -0.010 / -0.002 / +0.002 |

  (15-16 Gyr: iso2 on our tracks becomes defective near the tracks' end, e.g. SGB jumps of 0.4-3 mag; ignore.)
  His published (Zenodo) colours equal the colour columns of his theory files exactly (C1theo - C1 = 0.0000).
- **Reading [V for the numbers]:** with the colour transformation held fixed (MIST on both), **his tracks and ours give the
  same isochrone to ~2 mmag in RGB-TO colour** (C2-B2 -0.002) and his isochrone code reproduces pyeep to ~1 mmag
  (B2-A -0.001). The ours-minus-Ying RGB-TO offset (+0.028 / +0.026 / +0.019; WHY.md 2c found +0.027 / +0.024 with 12 runs)
  is almost entirely (-0.023 / -0.021 / -0.021) **the colour transformation in his published magnitudes**. **[I] and a
  puzzle:** the PHOENIX tables his code reads (`dsep3/iso/phx/*.HST_ACSWF`) applied by that same code to our tracks give
  the opposite sign relative to MIST (B1-B2: TO +0.034, RGB-TO +0.014, consistent with `m15_isochrone_bc_test`'s
  PHOENIX - MIST +0.035 TO / +0.046-0.048 RGB base), whereas his published colours are only +0.005-0.008 redder than MIST
  at the TO and ~0.015 bluer on the RGB. So his published colours were not made by the on-disk iso2.f + phx tables at the
  set's own [Fe/H]/[a/Fe] as I ran them; next step: find which transformation reproduces them.

- **Identification of his colour transformation [V]** (`t3/colour_id.py` -> `t3/colour_id.txt`; `t3/run_iso2_vcs.sh`,
  `t3/vcs_check.py` -> `t3/vcs_check.txt`): no PHOENIX table of `dsep3/iso/phx` (any [Fe/H], [a/Fe]; nor the single
  `phx/F606-F814.dat`) reproduces his published colours from his own log Teff/log g (best rms 0.026-0.032, RGB residual
  -0.04); MIST is closer (rms 0.010; TO +0.006-0.008, RGB(2.5) -0.015-0.016). His code's other option, **LVCSCOL =
  VandenBerg & Clem (2003) BVRI at [Fe/H] + 0.5 [a/Fe], then Sirianni et al. (2005) V,I -> ACS F606W/F814W** ("GCTreasury",
  `iso2.f:2625-2700`), run on our tracks, gives B3 - C1 (his published) = TO colour -0.002 / -0.002 / -0.001, RGB(2.5)-TO
  +0.001 / +0.002 / +0.001, MS -0.003 / -0.003 / -0.006 at 12 / 13 / 14 Gyr (vs MIST B2: RGB(2.5)-TO -0.023). And a
  V&C table built from his subroutines (`t9/vcsbc` = his `iso2.f` lines 232-end + my main program `t9/vcsbc_main.f`;
  `t9/make_vcs_bc.py`) applied to his own theoretical isochrones reproduces his published F606W and F606W-F814W to
  **<= 0.0006 mag at every point** with M606 < 7 (3 sets x 12, 14 Gyr; `t9/validate_vcs.py` -> `t9/validate_vcs.txt`).
  **So Ying's 2024 Monte Carlo isochrones carry VandenBerg & Clem + Sirianni colours, not PHOENIX BCs** (WHY.md 2c/4 and the
  audit assumed PHOENIX; the "PHOENIX-vs-MIST BCs, wrong direction" ruling-out was about the wrong transformation).
- **W through his transformation [V]** (`t9/w_vs_ying.py 15` -> `t9/w_vs_ying.txt`; 15 sampled sets per cluster in Zenodo
  with cocoef >= 1, W isochrones with the run's V&C table vs the fit's MIST table, minus Ying's isochrone of the same set):

  | W - Ying | RGB(2.5)-TO MIST / V&C | RGB(1.5)-TO MIST / V&C | TO colour MIST / V&C | MS colour MIST / V&C | TO-SGB gap MIST / V&C |
  |---|---|---|---|---|---|
  | M30 12 / 14 Gyr | +0.0244 / **+0.0002**; +0.0217 / **+0.0003** | +0.0269 / +0.0003; +0.0228 / -0.0000 | -0.013 / -0.004; -0.010 / -0.005 | -0.011 / -0.011; -0.011 / -0.013 | -0.101 / -0.070; -0.110 / -0.077 |
  | M55 12 / 14 Gyr | +0.0228 / **+0.0018**; +0.0209 / **+0.0016** | +0.0262 / +0.0034; +0.0241 / +0.0020 | -0.012 / -0.004; -0.008 / -0.003 | -0.013 / -0.012; -0.006 / -0.012 | -0.115 / -0.085; -0.078 / -0.088 |
  | NGC 5466 12 / 14 Gyr | +0.0201 / -0.0020; +0.0177 / -0.0025 | +0.0239 / -0.0027; +0.0213 / -0.0027 | -0.013 / -0.006; -0.011 / -0.005 | -0.012 / -0.011; -0.012 / -0.012 | -0.097 / -0.071; -0.081 / -0.065 |

  **Reading [V]:** the whole W-vs-Ying RGB-relative-to-turnoff colour offset of WHY.md 2b (+0.020-0.027) is the colour
  transformation: in his transformation W's giant branch sits where his does (within 0-3 mmag). What remains W - Ying is a
  ~0.01 bluer MS (both transformations), a 0.004-0.006 bluer TO, and a 0.07-0.09 smaller TO-SGB gap (the W/our-code SGB
  offset of WHY 2a/2c and T3: isochrone code +0.03, tracks -0.02..-0.03; not the colours).
- **[I] Consequence:** Ying's 12 Gyr fits of M30/M55 rest on a colour transformation whose RGB is ~0.02 mag bluer
  relative to the turnoff than MIST's; our W/DSEP4 fits use MIST. Which transformation is right for these metal-poor
  giants is not settled here (the calibration-subdwarf test `m15_isochrone_bc_test` compared PHOENIX with MIST, not V&C).
  The rescoring test **T9** (below) measures how far the W ages move when only the colour transformation is changed to his.

## T9. W fits in Ying's colour transformation (Slurm; `jobs/b_t9_desc`, `c_t9_boot`, `d_t9_post`) — added by HYPO-prep
- **Why added:** T3 found the RGB-TO offset to be the colour transformation; this is the one-change test of whether that
  explains the M30/M55 W ages (a test, nothing in production changes; ~200 CPU-h).
- **Design:** as T5, with the per-run table = V&C + Sirianni at the run's var [Fe/H] and [a/Fe] (as his code passes them;
  `t9/bc/bc_vcs_feh<..>_afe<..>.npz`, 268 tables for the 1200 sampled runs, `t9/vcs_runs.csv`; grid log Teff 3.45-3.92 x
  log g -0.5..5.5, V&C values clamped to the nearest valid log g above log g 5.0 / in its undefined corners, all at M606 > 9
  or off the isochrones). Fits M30_W, M55_W, NGC4147_W, NGC5466_W (control). **One extra, stated change for M55 only:**
  the E grid floor is lowered from 0.08 to 0.06 (= the M55_yingiso refit's floor), because his transformation makes the
  turnoff ~0.008 redder, which moves the best E below the production floor (0.08) for the 12 Gyr cells; M30, NGC 4147 and
  NGC 5466 keep their grids (floor E = 0, which is physical).
- **Outcomes:** M30/M55 W ages fall to ~12-13 Gyr -> the old W ages are the MIST colour transformation of the giant branch
  (and Ying's young ages the V&C one); they stay old -> the remaining TO-SGB gap offset (or something else) drives them;
  NGC 5466 should move little or younger.

- **T9 job specs [V]:** `jobs/b_t9_desc` (160 tasks, 6 h), `c_t9_boot` (60), `d_t9_post` (4; after c_t9_boot and
  a_prod_post), READY 2026-12-14 02:55. Slice tests (`hypo_rescore.py slice T9 ...`, production null for z):
  M30 21098 12.0: KS 0.02560 (prod) -> start 0.03841 -> descent 3 steps to (14.85, 0.018) **0.02013**; M55 20636 12.0:
  0.02011 -> 0.03340 -> (14.04, 0.089) **0.01677**; M55 20329 12.0: 0.02534 -> 0.06503 -> (14.06, 0.114) **0.01848**;
  M55 20441 17.0 (W's best old cell, 0.01406 in production): -> (13.80, 0.079) **0.01878** (worse; mu at the grid floor).
  [I] i.e. in his colour transformation the W 12 Gyr cells improve and the old best cell degrades. Sandbox sbatch tests:
  desc (4 fits, 8-29 cells), boot (M55_W part), rc 0.
- **CPU total with T9 [I]:** ~640 + ~200 = ~840 CPU-h.

## T2. Do Ying's Monte Carlo inputs act as labelled? (login node)
- **Data [V]:** `t2/feat_sets.py` (feature code = `why/same_physics.py`, copied to `code/feat.py`) -> `t2/feat_ying_{M30,M55,M15}.csv`
  (all 10,000 Zenodo sets each, 12 and 14 Gyr, both cocoef halves), `t2/feat_w_{M30,M55}.csv` (the 1000 W sets of each
  cluster, the fit's MIST table), `t2/feat_d4_M15.csv` (DSEP4 real-track M15, 500 production runs; see below). Regression
  `t2/sens.py CL AGE` -> `t2/sens_<CL>_<AGE>.txt/.csv`: OLS of each feature on all 20 continuous inputs (+ KTTAU dummies)
  over the sets of one ensemble at fixed age; coefficients in mag per 1 sd of the input (sd of Ying's ensemble, so W and
  Ying use the same scale); his cocoef >= 1 sets (4972 M30, 5025 M55) vs W; his cocoef < 1 half in braces. Fit quality at
  12 Gyr: R^2 0.90-0.98 for colours/SGB in both codes (TO F606W 0.74/0.85, gap 0.54/0.71 are the noisy features). At
  14 Gyr the W regressions are degraded (R^2 0.03-0.14 for TO/SGB magnitudes: the known W defect blocks), so **12 Gyr is
  the comparison**; the 14 Gyr files are kept but not used for verdicts.
- **Results at 12 Gyr [V]** (`t2/sens_M30_12.txt`, `t2/sens_M55_12.txt`; per sd, Ying vs W [t]):
  - **alexcoef (low-T opacity) does nothing in Ying** in every feature, both clusters, both cocoef halves: e.g. M30 RGB
    colour +0.0001 [+0.9] vs W +0.0072 [+21.5], RGB(2.5)-TO +0.0001 vs +0.0041 [+14.4], TO colour +0.0000 vs +0.0030
    [+31.2]; M55 RGB(2.5)-TO -0.0002 vs +0.0043 [+15.4]. Confirms the alex.f "alexcoef = 1.5 when LMonteCarlo" hack
    (memory ying-dsep-code-bugs). Its response vector in W is anti-parallel to mixing length (cos -0.99): a fixed 1.5x
    low-T opacity in all his models acts like a fixed lower mixing length.
  - **KTTAU = 5 vs 0** (surface boundary condition): in W it brightens the TO by 0.016 [-13.6] and shrinks the TO-SGB gap by
    0.013 [-11.0] (M30); in Ying both are ~0 (-0.0025 [-2.5], -0.0004 [-0.3]): **the BC choice changes his TO/SGB
    magnitudes much less than W's**; on the RGB the two agree (RGB(2.5)-TO +0.0103 vs +0.0099). His ensemble also has
    KTTAU = 1 sets (absent from W's training: RGB(2.5)-TO +0.024, RGB colour +0.033, gap -0.022 per switch).
  - **He diffusion FGRY**: TO-SGB gap +0.0049 [+11.0] in Ying, -0.0005 [-0.8] in W (M30; M55 +0.0037 vs +0.0017 [+2.1]):
    acts on the subgiant only in his models; TO F606W x1.55 in Ying. Other features agree (x0.9-1.0).
  - **[Fe/H], [alpha/Fe] on the TO-SGB gap:** x2.7-3.2 larger in Ying for M30 (+0.0059 vs +0.0021), x0.5-0.6 for M55;
    on all colours they agree within 10-20 %. [Fe/H] and [alpha/Fe] have identical response vectors in both codes (cos
    +0.99), i.e. [alpha/Fe] acts like [Fe/H] (expected: Z), not like anything else.
  - **Mixing length, Y, nuclear rates (S1 pp, S3, S6 p+N14), FGRZ, ALPHAE:** same sign and size within ~10-35 %
    (CMIXLA: TO colour x0.84, SGB x1.01, RGB colour x0.99, RGB(2.5)-TO x1.10 (M30) / x1.17 (M55), gap x1.12/x1.40).
  - **Dead in both (as expected for these features):** opalcoef2 (high-T opacity), talphacoef, plascoef, cocoef slope
    (his cocoef acts only as the step at 1.0, a level shift; the sensitivities of the cocoef < 1 half equal the >= 1 half
    within ~10-20 %), ALPHAC (W's core overshoot is dead; his ALPHAC differs from ours, A6 F12).
  - **No input acts like another one** beyond the physical degeneracies (best-match cosines: each input matches itself at
    +0.92..+1.00, `t2/sens_M30_12.txt` last block).
- **/montec/ test [V]** (`t2/sens.py montec` -> `t2/montec_M55.txt`; his M55 cocoef >= 1 sets with [a/Fe] = 0 (767) vs
  > 0 (4253)): the MC multipliers that the common-block mismatch would switch (alexcoef, opalcoef2, talphacoef, plascoef)
  are dead in BOTH families for these features (|t| < 2.1), and the live inputs (CMIXLA, FeH, FGRY, S1, S6) have the same
  sensitivities in both (e.g. RGB(2.5)-TO per sd CMIXLA -0.0283 vs -0.0294; FGRY -0.0038 vs -0.0036). **[I]** Whatever the
  /montec/ mismatch does, it does not show in TO/SGB/MS/RGB morphology at 12-14 Gyr; it cannot be what separates his
  isochrones from ours there.
- **Reading [I]:** his inputs act as labelled except alexcoef (dead, fixed at 1.5), the surface boundary condition's
  effect on the TO/SGB magnitudes (much weaker than in W), and He diffusion acting on the TO-SGB gap only in his models.
  None of these acts on the RGB-relative-to-turnoff colour with the size needed (0.02-0.08 mag): the fixed alexcoef 1.5 is
  worth +2.9 sd x 0.004 = **+0.012 redder RGB-TO** in W's sensitivity, the wrong direction to make his RGB bluer; and T3
  shows his and our tracks give the same RGB-TO colour (C2-B2 -0.002) once the colours are put on the same transformation.

## T7. What do the turnoff and subgiant demand? (login node)
- **Data [V]:** `t7/t7_cells.py FIT` -> `t7/cells_<FIT>.csv.gz`: best cell per (run, age) of the refined tables (all runs,
  all ages below the limits), z with the fit's own null (M30_W 0.01124 +- 0.00384, M55_W 0.01258 +- 0.00447, M30_Y
  0.01116 +- 0.00386, M55_Y 0.01248 +- 0.00444), var inputs, mu0 = mu - 2.68 E. `t7/t7_analyse.py FIT` -> `t7/t7_<FIT>.txt`.
- **(A) Passing cells (z <= 3) by age [V]:**
  - M30 W: no passing cell at 12-15 Gyr (one at 11.x: CMIXLA 1.20, [Fe/H] -2.03, [a/Fe] 0.6); 15-16 Gyr 170 cells/66 runs
    (CMIXLA 1.64, [Fe/H] -2.35, mu0 14.592); 16-17 Gyr 654/137 (CMIXLA 1.73 = prior median 1.72, [Fe/H] -2.41, mu0 14.579).
  - M55 W: 11-12 Gyr 95/23 (CMIXLA **1.30**, [Fe/H] **-1.77** vs prior -1.90, [a/Fe] 0.4, mu0 13.819); 12-13 41 runs (1.27,
    -1.79); 14-15 143 runs (1.49, -1.86); 15-16 235 (1.68, -1.89); 16-17 275 (1.76, -1.93, mu0 13.584): **the passing
    mixing length rises with age from 1.27 to 1.76 and [Fe/H] falls from -1.77 to -1.93**.
  - M30 Ying-iso: 11-12 Gyr 103 runs (CMIXLA 1.62, [Fe/H] -2.26), 12-13 154 runs (1.57, -2.28, mu0 14.764), 13-14 105 runs;
    >= 14 Gyr 3-7 runs. M55 Ying-iso: 10-17 Gyr all populated, 12-13 330 runs (1.54, -1.87, mu0 13.793). **With his
    isochrones the 12 Gyr passing sets have near-prior physics** (CMIXLA 1.54-1.57 vs prior 1.72; [Fe/H] at the prior).
  - NGC 5466 W (agrees with Ying): 11-12 Gyr 193 runs (CMIXLA 1.64, [Fe/H] -1.91 vs prior -2.01).
- **(B) At fixed age, which physics makes a cell better [V]** (regression of z over runs with z < 8, per prior sd [t]):
  M30 W 12 Gyr: CMIXLA **+0.52 [+7.2]** (higher = worse), [Fe/H] -0.67 [-9.2], [a/Fe] -0.65 [-10.1], FGRY -0.40 [-7.4],
  KTTAU 5 +0.38 [+6.8]; the 20 best runs have CMIXLA 1.42, [Fe/H] -2.21, [a/Fe] 0.6 (z +3.74..+4.92). M55 W 12 Gyr:
  CMIXLA +1.31 [+17.1], [Fe/H] -1.61 [-20.3], [a/Fe] -1.22 [-18.5], FGRY -0.50, KTTAU +0.95; best 20: CMIXLA 1.26, [Fe/H]
  -1.78. At 16 Gyr the CMIXLA coefficient is still positive (+0.94 M30, +1.20 M55) but the best runs sit at CMIXLA
  1.63-1.69 and [Fe/H] at the prior. Every input that lowers z at 12 Gyr (low CMIXLA, metal-rich, alpha-rich, strong He
  diffusion, KTTAU 0) makes the TO/MS redder and the SGB fainter at fixed age (T2 signs), i.e. **makes the 12 Gyr
  isochrone look older** [I].
- **(C) Degeneracy among passing cells [V]** (age regressed on inputs, Gyr per prior sd): M55 W CMIXLA **+1.49 [+89]**,
  [Fe/H] -0.44, [a/Fe] -0.38, FGRY -0.45, alexcoef -0.30; age vs mu0 -16.3 Gyr/mag. M30 W CMIXLA +0.48 [+19], FGRY -0.29.
  NGC 5466 W CMIXLA +0.77, [Fe/H] -0.68. With his isochrones the sign of the mixing-length term flips (M30_Y -0.44 [-9.0],
  M55_Y -0.37 [-11.0]) and the [Fe/H]/[a/Fe]/FGRY terms keep their sign. **[I]** In W (MIST colours) a younger age is
  reachable only through lower mixing length (plus metal-rich, alpha-rich sets); in his isochrones it is not mixing-length
  driven.
- **(D) Does a mixing length that makes the RGB match at 12 Gyr break the turnoff/SGB? [V]** (`t7/residuals.py` = copy of
  `why/residuals.py` writing to t7/; logs `t7/res_M30hiMLT.log`, `t7/res_M55hiMLT.log`; best 12 Gyr cell of runs in three
  mixing-length ranges; ridge = obs - model colour; count z > 0 = too few model stars; sub-window KS of the 20x model):

  | cell (12 Gyr) | CMIXLA, [Fe/H] | KS (z) | lower-RGB ridge | SGB ridge (count z) | TO / lower-MS count z | KS[MS+TO] | KS[MS only] | KS[RGB+SGB] |
  |---|---|---|---|---|---|---|---|---|
  | M30 21098 14.85/0.021 | 1.24, -2.02 | 0.0256 (+3.7) | -0.046 | -0.056 (-0.5) | +2.4 / -1.1 | 0.0250 | **0.0127** | 0.101 |
  | M30 20264 14.84/0.037 | 1.72, -2.16 | 0.0261 (+3.9) | -0.019 | -0.035 (+0.7) | +2.8 / -1.6 | 0.0243 | 0.0150 | 0.084 |
  | M30 20738 14.86/0.050 | **2.24**, -2.17 | 0.0331 (+5.7) | **-0.007** | -0.034 (+2.6) | +3.1 / -3.1 | 0.0326 | **0.0312** | 0.069 |
  | M55 21285 14.08/0.085 | 1.06, -1.74 | 0.0198 (+1.6) | -0.080 | -0.060 (-0.0) | +1.9 / -1.7 | **0.0142** | 0.0146 | 0.098 |
  | M55 20329 14.06/0.119 | 1.63, -1.77 | 0.0253 (+2.8) | -0.015 | -0.030 (+3.0) | +2.8 / -3.1 | 0.0224 | 0.0178 | 0.073 |
  | M55 20843 14.04/0.114 | **2.12**, -1.72 | 0.0271 (+3.3) | **-0.007** | -0.030 (**+3.4**) | +2.3 / -2.7 | **0.0266** | 0.0232 | 0.061 |

  **Yes:** in W/MIST at 12 Gyr, the mixing length that puts the lower RGB on the data (2.1-2.2, ridge -0.007) roughly
  doubles the MS+TO-only KS (M30 0.025 -> 0.033 and MS-only 0.013 -> 0.031; M55 0.014 -> 0.027) and leaves the model
  short of subgiants (SGB count z +2.6 / +3.4, lower MS over-populated z -3.1 / -2.7); the SGB ridge stays 0.03 too red at
  every mixing length. The low mixing length that fits the MS+TO leaves the lower RGB 0.046 / 0.080 too red. The 2D KS
  takes the compromise at old ages, where the RGB-TO colour has fallen by ~0.009 mag/Gyr and nominal mixing lengths
  (1.6-1.8) fit both. **[I] Why the best 12 Gyr sets are low-mixing-length and metal-rich:** the MS+TO shape (which
  carries most stars) wants them, and the giant-branch penalty is smaller than the MS+TO penalty of the alternative.
  Combined with T3/T9 [I]: in his V&C colours the RGB is ~0.02 bluer relative to the TO at fixed physics, which is about
  what the M30 conflict needs (0.046 at CMIXLA 1.24 vs 0.019 at 1.72) and part of M55's; T9 measures it in the pipeline.

- **M15: Ying vs our real-track DSEP4 [V]** (`t2/sens_M15_12.txt`; his 4969 cocoef >= 1 sets vs the 500 production DSEP4 MC
  runs, both on the same Table-1 priors, both with KTTAU 0/1/5): every live input agrees within ~5-40 % (CMIXLA x0.99-1.40,
  FeH x0.91-1.00, FGRY x0.96-1.34, S6 x0.92, KTTAU=1 x0.96-1.02, KTTAU=5 x0.93-1.08, including KTTAU=5 on the TO F606W
  and gap, which are ~0 in both), except **alexcoef and opalcoef2, both dead in Ying and live in DSEP4** (alexcoef:
  RGB(2.5)-TO +0.0062 [+13.9], RGB colour +0.0090 [+20.7]; opalcoef2: TO colour +0.0044 [+22.6], RGB(2.5)-TO -0.0030
  [-6.4] per sd). So the W-vs-Ying differences in the KTTAU=5 TO/SGB response and the FGRY gap response above are
  W-specific (DSEP4 behaves like Ying there) [V for M15 vs M30/M55, I across clusters].
- **[I] Tension with the alexcoef 1.5 hack:** with DSEP4's sensitivity (+0.036 RGB(2.5)-TO per unit alexcoef), a fixed
  1.5 in his models would make his tracks' RGB-TO +0.010 / +0.018 / +0.021 redder than ours for the three T3 sets (our
  alexcoef 1.227 / 1.006 / 0.910 for 10011 / 10027 / 10010); T3 measured C2-B2 = -0.002 / -0.004 / +0.003. A fixed value
  near 1.0 (+-0.1) predicts -0.008 / -0.000 / +0.003 (+ opalcoef2 terms of a few mmag), close to what is seen. So his
  effective low-T opacity multiplier looks ~1, not 1.5 (3 sets only; the alex.f hack may not be active in the build that
  made the Zenodo isochrones). Test 4 (DSEP4 with alexcoef 1.5, run by the driver) measures the 1.5 effect directly.

## Summary (HYPO-prep, 2026-12-14)
1. **The RGB-relative-to-turnoff offset between our models and Ying's isochrones is his colour transformation [V].**
   His published Monte Carlo isochrones use VandenBerg & Clem (2003) colour-Teff relations at [Fe/H] + 0.5 [a/Fe] with the
   Sirianni et al. (2005) V,I -> ACS transformation (his iso2.f "GCTreasury" option), not PHOENIX: a table built from his
   own subroutines reproduces his F606W and F606W-F814W to <= 0.6 mmag (T3, `t9/validate_vcs.txt`). With the colours held
   fixed (MIST on both), his tracks and ours give the same RGB-TO colour to 2 mmag and his isochrone code matches pyeep to
   1 mmag (T3). Relative to MIST, his transformation makes the RGB 0.021-0.023 mag bluer relative to the TO at 12-14 Gyr,
   the whole of the +0.020-0.028 offset (WHY.md 2b/2c; W through his transformation: +0.000 / +0.002 in M30/M55, T3/T9).
   WHY.md and the audit assumed PHOENIX BCs; the "PHOENIX vs MIST BCs, wrong direction" ruling-out does not apply to V&C.
   **The memory note / WHY.md / README statements that his isochrones carry PHOENIX BCs should be corrected by the main
   session** (this agent writes only in lit_fits/hypo).
2. **His inputs act as labelled except** alexcoef and opalcoef2 (dead), and in M30/M55 the KTTAU=5 TO/SGB magnitude
   response and the He-diffusion gap response differ from W (but agree with real-track DSEP4 in M15, so they are W's).
   No input acts like another; the /montec/ mismatch leaves no trace in 12-14 Gyr morphology (T2).
3. **What the turnoff/subgiant demand (T7):** in W/MIST at 12 Gyr, the mixing length that puts the lower RGB on the data
   (2.1-2.2) doubles the MS+TO KS and depletes the subgiants, while the low mixing length (1.1-1.3) + metal-rich/alpha-rich
   sets that fit the MS+TO leave the lower RGB 0.046 (M30) / 0.080 (M55) too red; the old ages are the compromise. With his
   isochrones the 12 Gyr passing sets have near-prior physics.
4. **Pending on Slurm (job specs READY):** T1 (giant branch excluded from the KS), T5 (BCs at [M/H]; login-node size check
   says <= 1.3 mmag RGB-TO, expect <~ 0.15 Gyr), T6 (M55 HUGS membership; only 8 of 6206 fit stars are non-members, expect
   no change), T8 (independent per-filter AST errors), and the added **T9 (W fits in Ying's V&C colour transformation; the
   decisive one-change test of point 1; slices already show M55/M30 12 Gyr cells improving and the old best cell degrading)**.
   Results land in `runs/<T>/SUMMARY.md` for HYPO2.

Files (all in `lit_fits/hypo/`): `code/hypo_rescore.py`, `code/hypo_task.sbatch`, `code/hypo_summary.py`, `code/feat.py`;
`jobs/<stage>/job.json` + READY (16 stages); `runs/<T>/<FIT>/` (setup, runs, start cells), `runs/PROD*/`, `runs/_prod_rows/`;
`t2/` (feat_sets.py, sens.py, feat_*.csv, sens_*.txt/.csv, montec_M55.txt, run_all.sh/.log); `t3/` (iso2.f copy, iso2,
run_iso2.sh, run_iso2_vcs.sh, out/, work/, compare.py/.txt/.csv, colour_id.py/.txt, vcs_check.py/.txt); `t5/` (make_bc_mh.py,
bc/, mh_runs.csv, bc_effect.py/.txt/.csv); `t6/` (match_hugs.py/.log, m55_hugs_match.csv, count_nonmembers.py,
nonmembers.txt); `t7/` (t7_cells.py, cells_*.csv.gz/.json, t7_analyse.py, t7_*.txt, residuals.py, res_*.log, resid_*);
`t9/` (vcsbc_main.f, vcsbc.f, vcsbc, run/ (links to his vdb/phx), make_vcs_bc.py, bc/, vcs_runs.csv, validate_vcs.py/.txt,
w_vs_ying.py/.txt/.csv); `work/` (timing and posterior_lit tests). Download: `lit_fits/dl/hugs_ngc6809/`. Nothing outside
lit_fits was written; no Slurm job was submitted; no git commit (CONTEXT.md rule; the driver backs up code).
END OF REPORT
