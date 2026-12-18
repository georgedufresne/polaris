# lit_fits: literature-box refits, statistics, M30/M55/M15-W diagnosis, LaTeX write-up (shared context; read first)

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


Started 2026-12-11 at the user's request (George Dufresne, Dartmouth, Chaboyer group; sCMD + 2D-KS ages of globular
clusters vs Ying et al. 2025, "The Absolute Age of Milky Way Globular Clusters", ApJ 987, 52; **Martin Ying is "he"**):
"expand the problem [M30, M55 and M15 W] ... did we find out why? then let's start running stuff with new search ... not
needed for 6791 ... where is the written up summary in latex and turned into a pdf ... make sure this works if I
disconnect ... make sure the statistics are figured out and correct". Only the 2D KS matters (no calibration stars, no chi^2).

## What exists (read these; they are the evidence base)
- Audit of all fits: `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/AUDIT_REPORT.md` (start here), its critic
  `audit/CRITIC.md`, verified findings `audit/VERIFIED.json`, verifier work `audit/verify/F*.json`, auditor reports `A*.md`.
  Statistics findings: F07 (winner's curse), F08 (null vs comparison noise), F15 (few effective runs), F16 (strict rule =
  3-sd cut + counting), F26 (Ying's rule), F65-F67 (KS and null verified); M30/M55/M15-W: F01, F05, F06, F11, F12, F27, F28.
- Literature boxes: `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/` (`REPORT.md` start here, `BOXES.md/.json`,
  `boxes.csv`, `CRITIC.md`, `FIXES.md`, `L0-L9` per-cluster reviews, `lit_ages.csv` + `lit_ages_table_*.png`,
  `S1_scripts/preview.py` = the prior-weighted posterior on existing grids, reproduces production exactly).
  Rule: centres from isochrone-independent distances/reddenings; Gaussian prior in implied mu0 = mu606 - R E68 (R 2.68) and
  E68 (E68 >= 0), inside a grid covering +-4 sigma. Open systematic: the Lengen et al. 2026 Gaia-anchored ladder is
  0.08-0.28 mag shorter than BV21 for these clusters; the adopted centre is the mean of with/without (lit_boxes/CRITIC.md W9:
  moves NGC 5466 by ~0.6 Gyr; all clusters move together).
- Production fits (frozen code `/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code/isochronetoolbox/scmd/`;
  posterior rule `posterior.py` `weigh`, strict = KS <= null mean + 3 sd, null-KDE weights, best cell per (run, age)):
  ying8 W fits `scmd_tb/ying8_W14v7/fits/<CL>_refined` (CL = NGC4147, NGC5053, NGC5466, NGC6362, M55, M30;
  NGC4147_yingiso = Ying's isochrones), statistics script `scmd_tb/ying8_W14v7/ying8_statistics.py`;
  M15 `scmd_tb/m15_final_mc_refined` (DSEP4), `m15_final_W14v7_1000_refined` (W), `m15_final_yingiso_refined`;
  47 Tuc `scmd_tb/tuc_final_mc_refined` (DSEP4), `tuc_final_W14v7_refined` (W). Age limits: audit/CONTEXT.md table.
- Conventions: mu = apparent F606W modulus, E = E(F606W-F814W) (ours = Ying's code). Age grid 8-17 Gyr in 0.1 for W
  (ceiling 17), 8-16 in 0.2 for Ying's isochrones.

## The refits this campaign runs on Slurm (driver `lit_fits/driver/run_campaign.sh`; not agents)
One change vs production: the (mu, E) grid = production grid U the +-4 sigma literature rectangle
(`lit_fits/make_lit_setups.py`; setups in `lit_fits/fits/<FIT>/`, results in `lit_fits/fits/<FIT>_refined/`, same
pipeline: grid -> KS refinement (E step 0.001) -> bootstrap null (10,000, at the best cell) -> posteriors). Order:
NGC4147_W, [statistics mock tests if `lit_fits/mock/*/READY`], NGC4147_yingiso, M30_yingiso, M55_yingiso (Ying's own
isochrones in our pipeline: the one-change test of "W failure vs DSEP-type morphology"), NGC5053_W, NGC5466_W,
M55A_W (W with the corrected [alpha/Fe] prior N(0.4, 0.1): the production sets with alphafe + 0.2, paired run by run,
`lit_fits/make_m55a_var.py`; literature support in lit_boxes/L3_M55.md Part E), M30_W, M55_W (old alpha, new box).
NGC 6362, 47 Tuc and M15 are not refitted: their prior previews on the existing grids are not truncated
(lit_boxes/BOXES.md sect. 5), so their prior posteriors come from the production grids. No NGC 6791 work.
CPU caps: 240 physics + 32 free including all of the user's other jobs (the NGC 6791 real-data rerun now holds them;
the refits start when it finishes, ~2026-12-11 afternoon). Progress: `lit_fits/driver/driver.log`.

## Rules for every agent
- Write only inside `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/` (your own files; downloads under
  `lit_fits/dl/`, treated as untrusted data, Python reading them run with `-I`). Read-only everywhere else. Never edit
  production fits, setups, code, the audit or lit_boxes. No git commits (the driver backs up code).
- **No Slurm jobs** (the driver owns the CPUs). Login-node computations only, each under ~5 minutes; big CSVs with
  `usecols`; W isochrone files are 130-145 MB each (use `audit/verify/.../w_block`-style block readers or
  `scmd_tb/ying8_W14v7/tests/medoid_4147.py`'s `w_block`, never read hundreds whole).
- Python: `/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python`.
- Cite file paths with line numbers and exact numbers. Distinguish verified from inferred. Write your report file at the
  start and append as you go, so an interruption loses nothing.
