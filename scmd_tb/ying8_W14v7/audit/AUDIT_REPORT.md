# Audit report: sCMD 2D-KS ages of M15, M30, M55, NGC 4147, NGC 5053, NGC 5466, NGC 6362, 47 Tuc and NGC 6791

Written 2026-12-10 from the eight auditor reports (`audit/A1_*.md` to `audit/A8_*.md`), the merged and verified
findings (`audit/VERIFIED.json`: 95 findings, of which 26 confirmed, 4 disputed, 2 uncertain, 3 refuted and 60
low/info items checked only by their own auditor) and the verifier work in `audit/verify/`.

Conventions:
- Paths are relative to `/dartfs-hpc/scratch/f007058/`; `audit/` means `scmd_tb/ying8_W14v7/audit/`; `~` is
  `/dartfs-hpc/rc/home/8/f007058`; `Catherine/` is `/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/`.
- Ages in Gyr. "Strict" = our strict posterior, mean +- sd. "Ying" = Martin Ying's Table 7 2D-KS value (Ying,
  Chaboyer et al. 2025, ApJ 987, 52). Only the 2D KS is used. "BV21" = Baumgardt & Vasiliev 2021 mean distances.
- mu is the apparent F606W modulus and E = E(F606W-F814W) (our `reddening="evi"`, the same as Ying's code);
  mu0 = mu - 2.815 E.
- F-numbers are the finding ids in `VERIFIED.json`. Status words: **confirmed** = a fact check and an impact check
  both agreed (the numbers below are the verifiers' corrected numbers, not the auditors' first numbers);
  **disputed** = the fact holds but the claimed effect on the ages was refuted; **uncertain**; **refuted**.

---------------------------------------------------------------------------------------------------------------------

## 1. Executive summary

**Short answer.** The globular-cluster pipeline is sound as code and as configuration. No bug or setting moves a
reported age by more than ~0.05 Gyr, every strict posterior reproduces to 4 decimals from the raw tables, and the
binary fractions and mass-function slopes are correct copies of the original papers (for the six ying8 clusters
they are also exactly Ying's). The one wrong input in our GC fits is the M55 [alpha/Fe] prior, inherited from
Ying's var files.

The large disagreements with Ying do not come from the inputs or from the KS statistic. They come from three things:
1. W isochrones whose fit keeps improving toward the oldest ages, so the M55, M30 and M15 W fits stop at the age
   ceiling and the box corner.
2. A flat age-distance valley with flat prior boxes. With the same data, box and statistics, W settles near the BV21
   distances, while Ying's isochrones settle ~0.1 mag farther. Across the 8 W fits the age gap follows the distance
   gap at -19.4 Gyr per mag (r = -0.92).
3. Reference values that are wrong (NGC 5053) or cannot be reproduced from his files (M15, 47 Tuc, NGC 6362).

NGC 6791 is separate. Every current NGC 6791 number is a recovery of the 8.3 Gyr DSEP mock, not the cluster's age,
and the real-data pipeline has real errors: bolometric corrections for [Fe/H] = -3.0, no core overshoot, Monte
Carlo physics off in the OG isochrones, and no binaries.

### 1.1 Glaring mistakes, ranked by likely effect on the ages (all confirmed)

| rank | mistake | fits affected | effect on the age | F |
|---|---|---|---|---|
| 1 | Ages quoted from fits that sit on the age ceiling and box corners. Best cells: M55 17.0 Gyr, mu 13.80, E 0.080 (age ceiling plus both box floors); M30 16.7 Gyr at the mu floor 14.60; M15 W 15.7-16.0 at its 16 Gyr ceiling, with 100% of the Ying-box weight in the top Gyr, carried by 5 runs. | M55 W, M30 W, M15 W; partly M15 DSEP4 (77% of its Ying-box weight in its top Gyr) | These are not measurements. Each Gyr of ceiling moves them by 0.56-0.85 Gyr. M55 and M15 W are lower limits of a W preference for old ages; M30 W has a real W minimum at 16.5-16.7. Gaps to Ying +2.2 to +3.8 Gyr. | F01, F06 |
| 2 | Flat priors on a flat age-distance valley: the box edges and the weighting, not the data, pick the distance. W lands within 0.06 mag of BV21 (NGC 5466 +0.09); Ying's Table 7 fits lie 0.09-0.12 mag beyond BV21 in M15, M30, M55, NGC 4147, NGC 6362 (and NGC 5053 in his real 2D-KS file). | NGC 4147, NGC 6362, M55, NGC 5053 | Held at Ying's distance, W gives his ages: NGC 4147 12.52 (Ying 12.48), NGC 6362 11.46-11.79 (11.61), M55 12.15-12.91 (12.22). For NGC 4147 and NGC 6362 the KS minimum is the same at both distances. At BV21, W gives 14.40 / 12.68 / 15.41 and Ying's own isochrones in our pipeline give NGC 4147 13.50. Worth 1-3 Gyr. | F05, F06, F12 |
| 3 | M55 [alpha/Fe] sets drawn from N(0.2, 0.1) instead of Table 4's N(0.40, 0.1). The error is in Ying's Zenodo var files; `emul_W14/gc_v7/make_ying8_var.py` copied them verbatim. | M55 (ours and Ying's) | Ours about -1.4 +- 0.4 Gyr (15.47 -> ~14.05; importance-reweighting estimate on 27 effective runs). Ying's -0.12. | F28 |
| 4 | NGC 6791 real-data models: MIST [Fe/H] = -3.0 bolometric corrections for a [Fe/H] ~ +0.3 cluster; no leg has core overshoot although the prior samples ALPHAC 0-0.2 Hp; the OG isochrones were built with Monte Carlo physics off; no binaries anywhere. | NGC 6791 real data: the paper's 8.37 +- 0.70 (2025-12-30 run) and the `scmd_ngc6791_real` rerun now running, which inherits all four | Real-data age too young: BCs ~0.4-0.8 Gyr (crude curve-matching estimate); overshoot up to +1.0-1.3 (upper-side TAMS estimate, probably much less); MC off +0.05; binaries <= 0.3, sign uncertain. The mock-recovery numbers are unaffected. | F34, F32, F09, F10 |
| 5 | W-vs-Ying "same physics" comparisons use 12% less Z on the W side (our gs98getz; Martin's getz is 1.121x ours). | every W fit compared with Ying | W 0.06-0.46 Gyr older than it would be with Ying's Z: NGC 5053 0.46, NGC 4147 0.40, M55 0.32, NGC 6362 0.21, NGC 5466 0.12, M15 0.08, M30 0.06, 47 Tuc 0.07-0.43. Our Z is the calibrated one, so by this lever Ying's ages are young by the same amounts. | F22 |
| 6 | No PSF-mismatch scatter in any production fit (`extra_sigma_v/i` = 0, `extra_sigma_table` = []), although the 47 Tuc preset (`pipeline.py:171-174`) carries a calibrated table. The sCMDs are 0.005-0.009 mag (in quadrature) too narrow in colour in every cluster. | all GC fits; matters for 47 Tuc | 47 Tuc DSEP4 11.72 +- 0.66 -> ~11.4 +- 0.76. Others <= 0.5 Gyr and within seed noise; M30 and M55 are pushed older, not younger. | F13, F20 |
| 7 | Posterior widths read as uncertainties. The strict rule is a 3-sd goodness-of-fit cut plus counting of (run, age) cells; the large-N posteriors rest on 3-20 effective runs. | M15 (DSEP4 and W), NGC 4147, NGC 5053, NGC 5466 | M15 DSEP4 sd 0.18 is 2-5x too small (13.89 +- 0.84 with the shifted null). M15 W 15.83 +- 0.14 is a 5-run artefact (14.77 +- 1.52 shifted). NGC 4147 W moves 12.8-13.9 with the weight width. | F15, F16 |
| 8 | M15 fits read a truncated copy of the ACS catalogue (14.3% of rows, 8.2% of fit stars missing, all at r > 800 px); the 12-run DSEP4 Ying-box posterior is fragile against the PDMF slope. | M15 (all three fits; Ying's M15 fit stars come from the same truncated file) | Full catalogue <= 0.1-0.2 Gyr younger. A forced slope of -0.5 would make the posterior bimodal near 13.2 Gyr, but the 2D KS prefers -1.0. | F21, F14 |

Mistakes on Ying's side (they move the reference, not our ages):
- **NGC 5053**: his Table 7 "2D KS" row (13.14 +- 0.54) is reproduced to a few hundredths by his fiducial-line fit
  file; his complete 2D-KS file gives **11.93 +- 0.53**. Our W "agreement" (13.27) was an accident: W is 1.3 Gyr
  older, the same pattern as NGC 4147 (F03).
- **M15, 47 Tuc, NGC 6362**: his published 2D-KS ages cannot be reproduced from anything on disk (F25, F24, F30).
  Only M30, M55, NGC 4147 and NGC 5466 reproduce from his files.
- **M55**: his published age is set by his E >= 0.08 floor. Opening his own box gives 14.12 +- 1.61 (F06).
- **Table 5**: the M15 binary fraction 0.013 is M2's (M15's is 0.017); his 47 Tuc slope -0.84 is Paust 2010's, not
  Ebrahimi 2020's (-0.45); his M15 slope -1.00 is Ebrahimi's, and Paust has no M15 (F31).
- **Synthetic-star errors**: anchored at the short/long-exposure boundary instead of the SGB in M55 and NGC 5466, and
  at M15's value in 47 Tuc (F29). Correcting it moves his NGC 5466 age by -0.3 to -0.45 Gyr.
- **His 2024 isochrones**: only the cocoef >= 1 half ever fits (a step at cocoef = 1.00). This halves his effective
  sample but does not bias his ages (F02, disputed).

### 1.2 What checked out
- **Binary fractions.** Every GC setup uses Milone et al. 2012's WFC-field f(q>0.5). That is the right quantity for
  our recipe and Ying's, which are identical (a fraction f of all systems are binaries with q flat in 0.5-1); f_TOT
  would be wrong. `scmd_tb/literature/milone2012_binary_fractions.csv` matches Milone Table 2 (224 rows, 0
  mismatches).
- **PDMF slopes.** Exact copies of Ebrahimi et al. 2020 / Sollima & Baumgardt 2017. dN/dm ~ m^alpha in every paper,
  setup and code, with no sign error; both samplers are correct inverse CDFs.
- **Conventions.** Our `evi` reddening and Ying's KS use the same mu and E, so copying his Table 4 boxes as (mu, E)
  was correct.
- **Data.** The 47 Tuc and ying8 photometry and AST files are complete byte copies of the ACS catalogues (M15 is the
  exception). AST row matching, zero points, short/long boundaries, the radial/completeness model, the blue-straggler
  box and the SGB window are fine. Our ridge cut keeps 99.8-100% of Ying's fit stars plus 1-3% more. NGC 6362's
  71,000-star AST run is an unbiased subsample, and Ying used the same file.
- **Isochrone provenance.** M15 DSEP4 has Monte Carlo physics on in 500/500 runs and 47 Tuc DSEP4 in 996/996. The W
  generator settings check out in every log. Every posterior used the right var files.
- **Statistics.** The 2D-KS implementation is correct. The bootstrap null sits at the best cell, scales as 1/sqrt(N)
  and does not depend on the isochrones. Out-of-hull handling is negligible at the 95th percentile, and the
  common-random-number replay is exact. On the NGC 6791 mock the rule recovers the input age within 0.1-0.25 Gyr.
- **Not the cause of any disagreement.** N, the null width, the passing fractions, the binary fraction, the PDMF
  slope, the MS-width deficit, the Z convention, the W-Ying turnoff-subgiant gap and box-edge weight as such all fail
  to separate the clusters that agree with Ying from those that do not (F01, F11, F18, F20, F22, F23).

---------------------------------------------------------------------------------------------------------------------

## 2. Per-cluster matrix

### 2.1 Matrix

| cluster | our fit(s), strict | Ying reference | gap | confirmed issues that touch this fit | likely direction and size on our age |
|---|---|---|---|---|---|
| **M15** | DSEP4 14.21 +- 0.18 (Ying box; whole grid 13.75 +- 0.43). W 15.83 +- 0.14 (Ying box; grid 15.55 +- 0.43). Ying's isochrones in our pipeline 12.57 +- 0.78 | 13.39 +- 0.39, not reproducible from his files (F25). A replica of his code gives 13.2 | DSEP4 +0.8 (t = 1.9 strict, ~0.5 with the shifted null); W +2.4 | F01/F06: W ceiling and corner; DSEP4 has 77% of its weight in the top Gyr, and its E >= 0.08 floor adds +0.46. F15: sds 2-5x too small. F12: W needs E68 0.031 against literature 0.10, while Ying's isochrones fit at E 0.06-0.09 with the same BCs and photometry. F14: PDMF fragility. F21: truncated catalogue. F22: Z <= 0.08. F31: his f_bin is M2's (negligible) | W: not an age (ceiling-set W isochrone failure; the OPAL MC scaling is dead in W's training code). DSEP4: mean stable to 0.3 Gyr, true width ~0.6-0.8; full catalogue -0.1 to -0.2. A BV21 distance prior moves DSEP4 by only -0.1 to +0.3, but moves Ying's isochrones by +0.6 to +0.9 (F04, disputed) |
| **M30** | W 16.36 +- 0.39 (986 runs, 159 with weight) | 12.57 +- 0.54, reproduced from his files | +3.8 | F01: best cell 16.7 Gyr at the mu floor 14.60; 78% of the weight in the top Gyr; no 11-14 Gyr cell passes anywhere in the box. F06: 60% of the weight on box edges. F12: passing cells sit on the E floor (0.002-0.006); no passing cell at literature mu + E. F05: his (mu, E) cell fails our cut. F27: his own fiducial-line fit gives 14.1, open at his 16 Gyr ceiling. F22 -0.06; F20 pushes older | No input or statistic moves it toward 12.6. Opening the mu box would make it older (~+1). This is a W isochrone failure, partly shared by DSEP-type morphology (F27) |
| **M55** | W 15.47 +- 1.20 | 12.22 +- 0.56, reproduced, but set by his E >= 0.08 floor; his open box gives 14.12 +- 1.61 | +3.3 (+1.4 against his open-box value) | F28: [alpha/Fe] prior, -1.4 +- 0.4. F01/F06: best cell at the ceiling plus the mu and E floors; 33% of the weight on edges. F05: at his mu0 W gives 12.91 (12.15 in his exact cell), with KS ~1 null sd worse but passing. F22 -0.32. F12: at SFD-based E 13.1-13.7 (2-7 runs). F27: his fiducial fit gives 15.3. F29: his anchor moves his age only +0.02-0.06 | Rough corrected W ~13.7-13.8 (-1.4 [alpha/Fe], -0.3 Z; not tested as a sum), still against the corner. Within ~0.5 sd of his open-box age. The remaining gap is box choice on both sides plus a real W preference for old ages |
| **NGC 4147** | W 13.89 +- 1.59; Ying's isochrones in our pipeline 12.55 +- 0.79 | 12.48 +- 0.54, reproduced | W +1.4 (0.8 sigma) | F01: best cell 12.1 Gyr (his age), with a flat old tail to 17 Gyr (z <= 1.1); the ceiling is worth 0.4 per Gyr (16 Gyr top: 13.48). F05: at his mu0 W gives 12.52; his mu0 is +0.11 beyond BV21; the KS minimum is the same at both distances. F06: 29% of W's weight on edges (mu top 16.50, E = 0); 51% for Ying's isochrones. F16: rule-dependent, 12.8 (Gaussian, sd/sqrt2) to 13.9 (strict). F22 -0.40. F07 (disputed) <= 0.5 | Best fit already agrees. The mean is pulled old by W's flat tail plus the permissive cut, the 17 Gyr ceiling and Z. One-change test: same data, N, null and rule give W 13.89 (13.48 with a 16 Gyr top) against Ying's isochrones 12.55, so the W isochrone landscape decides |
| **NGC 5053** | W 13.27 +- 1.68 (best cell 11.3, mode 11.8, median 12.66) | Published 13.14 +- 0.54 is his fiducial-line fit; **his 2D-KS file gives 11.93 +- 0.53** (F03) | +1.3 (0.76 sigma) | F03; F06: 31% on edges, 17% at E = 0; F22 -0.46 (the largest); F07 (disputed) about -0.4; F16: rule-dependent +0.10 to -2.15 | Same pattern as NGC 4147: best cell at his age, mean pulled old by a broad tail. His real 2D-KS mu0 lies +0.094 beyond BV21, so W - Ying = -0.075 mag; the -19.4 Gyr/mag relation predicts +1.5, and +1.34 is observed |
| **NGC 5466** | W 11.36 +- 0.83 | 11.82 +- 0.73 (his file gives 11.64-11.75) | -0.5 (agrees) | F06: 20% on edges; opening the box gives about -0.7 for ours and -0.2 for his. F16/F08: sharper rules give 10.0-10.9, away from Ying. F22 -0.12. F29: fixing his anchor moves his age -0.3 to -0.45, toward ours | Agreement holds to ~0.5 Gyr. It partly reflects the permissive cut (k = 1 gives 10.43) |
| **NGC 6362** | W 12.47 +- 1.31 | 11.61 +- 0.98, not reproducible (no code or results; the Zenodo isochrones are one repeated model) (F30) | +0.9 (0.53 sigma) | F30: our SGB 18.24 against his 18.19, worth -0.2. F05: at his mu0 W gives 11.46-11.79; the KS is flat along the valley. F22 -0.21. F07 (disputed) +0.07-0.10. F01: no ceiling effect; the profile is flat from 10.5 to 14 Gyr | Not really discrepant. The posterior carries no age information within 10.5-14 Gyr, so the distance choice decides |
| **47 Tuc** | DSEP4 11.72 +- 0.66; W 11.87 +- 0.61 | 11.76 +- 0.76, not reproducible: his on-disk 2D-KS run is 15% complete and uses a non-paper setup; his Voronoi value is 11.89 (F24) | ~0 (agrees) | F13/F20: PSF term about -0.3 and a wider posterior. F06/F39: the D17 mu <= 13.45 cut adds +0.52 (DSEP4) / +0.23 (W); whole grid DSEP4 11.20. F17: our -0.45 is right; his -0.84 is too steep for these stars. F15: 17/36 runs, but robust to the rule (11.7-12.05). F22 -0.07 to -0.43 | ~11.4 with the PSF term. The agreement survives the rule but depends partly on the D17 box. The published reference itself is unverified |
| **NGC 6791** | All current numbers fit the **8.3 Gyr DSEP mock**: OG 8.50 +- 0.62, New 8.53 +- 0.65, W14feh 8.39 +- 0.67. The paper's real-data OG run gives 8.37 +- 0.70 | not in Ying 2025 | mock recovery +0.1 to +0.2 | F33: mock fit edge-truncated (input E(B-V) 0.20 = grid top; 46% of passing cells on an edge). F34: [Fe/H] = -3 BCs. F32: no overshoot or OPAL scaling. F09: OG MC off. F35: IMF -1.02. F10 (disputed): no binaries | Mock: an untruncated grid would probably give older and wider results (+0.1 to +0.5), so the "no bias" conclusion is not yet secure. Real data: biased young (BCs +0.4-0.8, overshoot up to +1, MC +0.05, IMF +0.03-0.05, binaries <= 0.3 of uncertain sign) |

### 2.2 Why 47 Tuc and NGC 5466 agree with Ying, and NGC 4147, M55, M30, M15 (W) and NGC 6362 do not

The decisive quantity is where each fit lands along the age-distance valley. Numbers are from
`audit/verify/F05_impact_work/summary.txt` and `matched_distance.txt` and F12. The NGC 5053 line uses his 2D-KS file
(mu 16.337, E 0.008), which is my arithmetic from the F03 numbers.

| cluster | Ying mu0 - BV21 | W mu0 - BV21 | W - Ying mu0 | W - Ying age | W age at Ying's mu0 (+-0.05) | W in Ying's (mu, E) cell | reading |
|---|---|---|---|---|---|---|---|
| 47 Tuc | +0.068 | +0.038 | -0.03 | +0.11 | 11.65 | 11.74, passes | same distance, interior fit: agrees |
| NGC 5466 | +0.047 | +0.092 | +0.045 | -0.46 | 11.59 | 11.48, passes | same distance: agrees |
| NGC 5053 (his 2D-KS file) | +0.094 | +0.019 | -0.075 | +1.34 | n/a | n/a | W shorter, so W older |
| NGC 4147 | +0.112 | +0.030 | -0.082 | +1.41 | 12.52 | 12.40, KS as good | distance choice only |
| NGC 6362 | +0.103 | +0.022 | -0.081 | +0.86 | 11.46 | 11.79, KS as good | distance choice only |
| M55 | +0.108 | -0.038 | -0.145 | +3.25 | 12.91 | 12.15, ~1 null sd worse but passes | distance + box corner + [alpha/Fe] |
| M30 | +0.089 | -0.054 | -0.144 | +3.79 | 15.48 (1 run) | fails the cut | W cannot fit young |
| M15 W (grid) | +0.116 | -0.019 | -0.135 | +2.16 | 15.12 (needs E 0.022) | fails the cut | W cannot fit young |
| M15 DSEP4 (grid) | +0.116 | +0.152 | +0.036 | +0.36 | 13.71 | 14.07 | isochrone age scale |

What the table shows:
1. **Agreement happens where W and Ying choose the same distance.** Across the 8 W fits, age gap =
   -19.4 x mu0 gap + 0.07 Gyr (r = -0.92, residual sd 0.56). With the same data, box and statistics, W lands within
   +-0.06 mag of BV21 everywhere except NGC 5466 (+0.09). Ying's isochrones land 0.09-0.12 mag beyond BV21: NGC 4147
   with his isochrones in our pipeline lands at mu0 16.440, against his 16.452. So the long distance comes from his
   isochrones, not his pipeline. 47 Tuc (+0.068) and NGC 5466 (+0.047) are the two clusters where his distance is
   close to W's.
2. **NGC 4147, NGC 6362 (and NGC 5053) are distance-choice disagreements, not model failures.** Held at his distance,
   W reproduces his ages within 0.1-0.2 Gyr, and the KS minimum there is as good as at W's preferred distance. The
   flat valley lets box edges and weighting choose. In addition, the W posterior mean is pulled old by a flat old tail
   that the permissive 3-sd cut and the 17 Gyr ceiling keep (F01, F16), and by the Z convention (+0.2 to +0.46, F22).
   The best W cells already sit at his ages (NGC 4147 12.1, NGC 5053 11.3, NGC 6362 11.6).
3. **M55 is mostly priors on both sides.** Our W fit sits in the box corner and at the age ceiling. His published age
   is held young by his E >= 0.08 floor (his open box gives 14.12 +- 1.61, with an old mode at 15.65). Both use the
   wrong [alpha/Fe] prior, and ours is far more sensitive to it (-1.4 Gyr). At his distance W gives 12.2-12.9. A real
   W preference for old ages remains: 17 Gyr beats 12 Gyr at ~2.7 sigma of the comparison noise.
4. **M30 and M15 W are W isochrone failures.** No W cell younger than 15 Gyr passes in M30 at any mu or E, his
   (mu, E) cell fails our cut, and the passing cells sit on the E floor. In M15, W needs E68 0.03 against literature
   0.10, while Ying's isochrones fit at E 0.06-0.09 with the same BCs and photometry. Their ages are ceiling-set. For
   M30 part of the old pull is in DSEP-type morphology too: his own fiducial-line fit gives 14.1, open at his ceiling
   (F27).
5. **47 Tuc agrees robustly but against an unverifiable reference.** Large N, a steep old side (z 3.3 at the grid
   top), an interior fit and the same D17 box on both sides. The agreement holds for every weighting rule
   (11.7-12.05). But his published 2D-KS number cannot be reproduced, the D17 cut adds +0.5 to DSEP4, and his steeper
   slope (-0.84) would bias our fit young.
6. **NGC 5466 agrees, but loosely.** Same distance, no ceiling effect, an old side that rises (z 3.3 at the grid
   top). Sharper (likelihood-like) rules move our age to 10.0-10.9, away from him, while fixing his error anchor moves
   his age toward ours.
7. **Ruled out as the separator:** N and null width (Spearman rho with |tension| +0.17 / -0.11), passing fractions,
   n_eff, edge weight as such, binary fraction (same values as Ying), PDMF (same values, except 47 Tuc which agrees
   anyway), MS-width deficit (same in both groups), Z (same sign everywhere) and the W-Ying turnoff-subgiant gap
   (NGC 5466 +108 mmag agrees; NGC 4147 +77 mmag disagrees).

---------------------------------------------------------------------------------------------------------------------

## 3. Inputs: binary fraction and PDMF slope per cluster

### 3.1 Binary fraction

Definition in the original paper (Milone et al. 2012, A&A 540, A16, Table 2; `audit/A1_pdf/m12.txt` l.1158-1394):
f(q>0.5) = N(systems with q > 0.5) / N(all MS systems), counted for primaries 0.75-3.75 F814W mag below the MSTO,
completeness-corrected and net of chance blends (from artificial stars) and field stars. f_TOT = 2 f(q>0.5) assumes
flat q below 0.5. Milone finds no magnitude dependence (Sect. 5.4) and a flat q-distribution above 0.5. The "WFC
field" row covers r > R_min. Our `ast.py:507-511` and Ying's `MakeTestCMD.f90:184-208` both make a fraction f of all
systems binaries with q flat in 0.5-1, so **f(q>0.5) is the matching input, not f_TOT**.

| cluster | ours (setup.json) | Ying Table 5 / his code | original paper: Milone+12 WFC field f(q>0.5) [R_min]; other samples | f_TOT | recommended |
|---|---|---|---|---|---|
| M15 (NGC 7078) | 0.017 | 0.013 / 0.013. This is **M2's** (NGC 7089) WFC value; M15 has no 0.013 entry | 0.017 +- 0.003 [0.83']; r_c-r_hm 0.010 +- 0.005; r > r_hm 0.018 +- 0.003 | 0.034 | **0.017**. 64% of the fit stars lie inside R_min, where f is unmeasured, so carry 0.017-0.034 as a systematic. 0.013 vs 0.017 changes KS by <= 0.001 |
| 47 Tuc (NGC 104) | 0.009 | 0.009 / 0.009 | 0.009 +- 0.003 [0.83']; r_c-r_hm 0.009 | 0.018 | **0.009** (45% of fit stars inside R_min; 0.009 and 0.018 give the same KS) |
| M30 (NGC 7099) | 0.012 | 0.012 / 0.012 | 0.012 +- 0.003 [0]; core 0.035 +- 0.015 | 0.024 | **0.012** |
| M55 (NGC 6809) | 0.040 | 0.04 / 0.04 | 0.040 +- 0.003 [0] | 0.080 | **0.040** |
| NGC 4147 | 0.029 | 0.029 / 0.029 | 0.029 +- 0.005 [0]; core 0.131 +- 0.047 | 0.058 | **0.029** |
| NGC 5053 | 0.073 | 0.073 / 0.073 | 0.073 +- 0.005 [0] | 0.146 | **0.073** |
| NGC 5466 | 0.066 | 0.066 / 0.066 | 0.066 +- 0.004 [0] | 0.132 | **0.066** |
| NGC 6362 | 0.046 | 0.046 / no code on disk | 0.046 +- 0.003 [0] | 0.092 | **0.046** |
| NGC 6791 | **none**: `binary_fraction = 0.0` sits in `simulate_stars()`, which is never called; `quota_sample_stars()` has no binary step; the "2%" comment is stale | not in Ying 2025 | Not in Milone (open cluster). Chi et al. 2026 (ApJ 1003, 180): 54.3 +- 2.8% "high-q" (q >~ 0.5), photometric (Delta G > 0.15 above the ridge), Gaia DR3, 17.4 < G < 18.8, triples included, before any ridge cleaning. Bedin+08 ~30% as cited by Chi (not checked in the original). Dufresne+26 used fb = 0.25 only as a robustness test | - | **Add a binary step**: f(q>0.5) ~ 0.25 with q flat 0.5-1, apply the same |d_perp|norm <= 0.05 ridge cut to the sCMD as to the data, and test 0 and 0.54 as the range |

Measured sensitivity: within Milone's +-1 sigma the KS changes by <= 0.0009, below the per-cell seed noise
(0.003-0.006 W; 0.0007-0.002 DSEP4). The data themselves prefer f near Milone's value over 0 or f_TOT in NGC 4147 and
NGC 5053 (A1 Finding 5.1).

### 3.2 PDMF slope (alpha in dN/dm ~ m^alpha; Salpeter = -2.35)

Definitions in the original papers (`audit/A2_mass_functions.md` sect. 1):
- Ebrahimi et al. 2020 (MNRAS 494, 4226; `H_Ebrahimi.tex` table l.703-751): global single power law over
  0.2-0.8 Msun, from King-Michie multimass models fitted to the central ACS Treasury field plus parallel fields at
  6-12'.
- Sollima & Baumgardt 2017 (SB17; MNRAS 471, 3668): global, m > 0.2 Msun, central ACS field only, realistic error
  ~0.3.
- Paust et al. 2010 (AJ 139, 476, Table 3): global, from the MSTO down to 0.2-0.35 Msun; 17 clusters only (no M15,
  NGC 4147 or M55).
- Baumgardt et al. 2023 (MNRAS 521, 3991): alpha_Tot is a single power law; alpha_Med is the m > 0.4 Msun segment.

The fit stars are 0.57-0.93 Msun in the central field, so no published value is the local slope (F19); the last data
column gives what the MS luminosity function at the best cell says.

| cluster | ours | Ying Table 5 (cited) / his code | Ebrahimi+20 | SB17 | Paust+10 | Baumgardt+23 alpha_Tot / alpha_Med | local, from the fit field | recommended |
|---|---|---|---|---|---|---|---|---|
| M15 | -1.0 | -1.00 (cites Paust, which has no M15; it is Ebrahimi's) / -0.99 | -1.00 +- 0.04 | -1.16 +- 0.07 | none | -0.97 +- 0.12 / -1.36 +- 0.15 | MS-LF unusable (an alpha-independent misfit); the 2D KS at the bootstrap cell prefers -1.00 (0.0137; -0.5 gives 0.0147) | **-1.0**; test -1.36 and -0.5 as a systematic |
| 47 Tuc | -0.45 | -0.84 (cites Ebrahimi; it is **Paust's**) / -0.84 | -0.45 +- 0.12 | none | -0.84 +- 0.12 | -0.65 +- 0.12 / -1.33 +- 0.26 | -0.45 +- 0.17 (DSEP4), 0.0 +- 0.2 (W, 2 seeds); -0.84 rejected at 2-3 sigma | **-0.45** |
| M30 | -0.80 | -0.80 (Ebrahimi) / -0.80 | -0.80 +- 0.03 | -0.72 +- 0.02 | -0.92 +- 0.06 | -0.76 +- 0.13 / -1.12 +- 0.16 | -1.08 +- 0.40 | **-0.80** |
| M55 | -0.83 | -0.83 (Ebrahimi) / -0.83 | -0.83 +- 0.07 | -0.89 +- 0.05 | none | -0.93 +- 0.13 / -0.86 +- 0.24 | -0.69 +- 0.26 | **-0.83** |
| NGC 4147 | +0.03 | +0.03 (SB17) / +0.03 | excluded | +0.03 +- 0.05 | none | -0.05 +- 0.13 / -0.09 +- 0.22 | +0.40 +- 0.59 | **+0.03** |
| NGC 5053 | -1.26 | -1.26 (Ebrahimi) / -1.26 | -1.26 +- 0.04 | -1.29 +- 0.03 | -1.46 +- 0.22 | -1.09 +- 0.14 / -2.03 +- 0.38 | +0.2 +- 1.2 (4 seeds; A2's -0.45 +- 0.36 was single-seed noise) | **-1.26** |
| NGC 5466 | -1.14 | -1.14 (Ebrahimi) / -1.14 | -1.14 +- 0.06 | -1.68 +- 0.09 (flagged unphysical) | -1.15 +- 0.03 | -0.86 +- 0.12 / -0.97 +- 0.25 | -1.9 +- 1.0 (4 seeds) | **-1.14** |
| NGC 6362 | -0.58 | -0.58 (Ebrahimi) / no code | -0.58 +- 0.07 | none | -0.49 +- 0.04 | -0.49 +- 0.15 / -0.69 +- 0.23 | lnL flat | **-0.58** |
| NGC 6791 | -1.02 (M92's local slope, 0.274-0.71 Msun, from the `MakeTestCMD.f90` header l.7-11) | not in Ying | none | none | none | none | Martinez-Medina et al. 2017 fit to King et al. 2005: alpha = -0.2 (lower MS) | **-0.2** for real-data fits (effect only +0.03-0.05 Gyr) |

Sensitivity: for the ying8 clusters +-0.5 in alpha moves the KS-minimum age by <= 0.8 Gyr (NGC 6362 with -1.08),
typically 0.0-0.3; M55 and M30 stay at the ceiling for every alpha. Carry +-0.5 as a systematic. All entries for the
ying8 clusters equal Ying's, so the slopes cannot produce a gap from his ages.

Hygiene: `scmd_tb/literature/gc_mass_functions.csv` is Ebrahimi et al. 2020 (32/32 rows), mislabelled as Sollima &
Baumgardt 2017 (also in `scmd_cluster_inputs.csv`).

---------------------------------------------------------------------------------------------------------------------

## 4. Findings in full

### 4.1 Confirmed issues (26)

#### A. Our globular-cluster fits

**C1 (F01, high). The M55, M30 and M15 W ages are set by the age ceiling and the box corners.**
- Evidence: `audit/verify/F01_work/f01_check.log`, `f01_prof.log`, `tests/edge_check.txt`.

  | fit | strict | grid top | best cell (age/mu/E) | weight in top Gyr | shift if top -1 Gyr | top at 16 | top at 14 |
  |---|---|---|---|---|---|---|---|
  | M55 W | 15.47 +- 1.20 | 17 | 17.0/13.80/0.080 | 0.37 | -0.60 | 14.87 | 12.78 (94 runs, 11% of the weight) |
  | M30 W | 16.36 +- 0.39 | 17 | 16.7/14.60/0.009 | 0.78 | -0.56 | 15.80 | 11.80 (1 cell; meaningless) |
  | M15 W grid | 15.55 +- 0.43 | 16 | 16.0/15.26/0.063 | 0.87 | -0.85 | - | 13.85 (13 runs) |
  | M15 W Ying box | 15.83 +- 0.14 | 16 | 15.7/15.31/0.081 | 1.00 (5 runs) | undefined | - | no cell |
  | M15 DSEP4 Ying box | 14.21 +- 0.18 | 15 | 14.4/15.55/0.094 | 0.77 | -0.24 | - | - |
  | NGC 4147 W | 13.89 +- 1.59 | 17 | 12.1/16.41/0.002 | 0.13 | -0.41 | 13.48 | 12.70 |
  | NGC 6362 W | 12.47 +- 1.31 | 17 | 11.6/14.69/0.074 | 0.007 | -0.03 | 12.44 | 12.15 |
  | NGC 5466, 47 Tuc | - | - | - | <= 0.05 | <= 0.05 | - | - |

  Per-age KS profiles (z = null sd above the null mean): M55 is still falling at 17 Gyr (z 0.33). M30 has an interior
  minimum at 16.5-16.7 (z 1.3) and sits at 3.3-4.3 for 11.5-14.5 Gyr. M15 W falls from 3.5 at 12 Gyr to 0.95 at the
  16 Gyr top. NGC 4147 W has its minimum at 12 Gyr (-0.38) and stays <= 1.1 to 17 Gyr. NGC 6362 is flat (0.2-0.4)
  from 10.5 to 14 Gyr. With data-resampled comparison noise, M55 W prefers 17 Gyr over 12 Gyr at ~2.7 sigma
  (`audit/A5_work/diff_noise_M55_W.log`), so the old preference is real given W.
- Effect: M55 W and M15 W are lower limits of the W preference. M30 W is a genuine W minimum near 16.5 Gyr that the
  ceiling trims. Even Ying's own 16 Gyr ceiling leaves M55 14.87, M30 15.80, NGC 4147 W 13.48 and M15 W 15.55
  (+2.6, +3.2, +1.0, +2.2 from him). NGC 4147 W is inflated by ~0.4 Gyr per ceiling Gyr. NGC 6362, NGC 5466 and
  47 Tuc are insensitive. N, null sd, best z, passing fractions, n_eff and edge weight do not track the disagreement;
  the ceiling measures do (rho +0.69 for weight in the top Gyr).
- Fix: report the per-age profile, best cell and edge/ceiling weights with every posterior and flag ceiling fits.
  Capping the grid is not a fix: the cap would then set the age. Fix or replace the isochrones for these clusters.

**C2 (F06, high). Posteriors, ours and Ying's, pile on the prior-box edges.**
- Evidence: `audit/verify/F06_fact_work/edges.txt`, `ying_edges.txt`; `audit/verify/F06_impact_work/m55_wide_*.txt`,
  `widen.txt`. Weight on an exact box edge: M30 W 0.60 (0.587 at mu 14.60); M15 W Ying box 0.44 (0.261 at mu 15.30,
  0.327 at E 0.080, plus 0.264 at the 16 Gyr age ceiling); M55 W 0.33 (0.255 at mu 13.80, 0.107 at E 0.080); NGC 4147
  with Ying's isochrones 0.51 (0.423 at mu 16.50); NGC 5053 0.31; NGC 4147 W 0.29; NGC 5466 0.20; M15 DSEP4 Ying box
  0.12; 47 Tuc D17 0.115 (DSEP4) / 0.098 (W); NGC 6362 0.095. E = 0 shares: NGC 4147 0.15, NGC 5053 0.17, NGC 5466
  0.07. corr(age, mu) is -0.79 to -0.95 where the age is data-driven, but -0.30 (M30) and about 0 (M15) where mu is
  pinned. Ying's files, weighted with his rule: within 0.01 of his mu top NGC 4147 0.57, M55 0.22, NGC 5053 0.16,
  M30 0.13, NGC 5466 0.08; within 0.002 of his E floor NGC 4147 0.25, NGC 5053 0.21; his M15 E 0.08 is his box floor.
- Measured box effects (same run, only the box changed): 47 Tuc D17 cut 11.20 -> 11.72 (DSEP4) and 11.64 -> 11.87
  (W). M15 DSEP4 E >= 0.08 floor 13.75 -> 14.21. Ying's M55 (his wide run): narrow box 12.55 +- 0.48; opening E only
  13.01 +- 1.09; mu only 12.47; both 14.12 +- 1.61, with 44% of the weight in a mode at mu 13.75, E 0.059, age
  15.65 +- 0.38 (min KS 0.0192 against 0.0183, inside the ~0.0035 per-cell noise). His M55 age is held young by his
  E floor, not by his mu top.
- Effect: the strict sds of edge-dominated fits understate the uncertainty. The direction follows corr(age, mu):
  mu-floor pile-ups (M30, M55, M15 W) would go older if opened; mu-top pile-ups (NGC 4147, 5053, 5466; Ying's
  NGC 4147, M30) younger. Extrapolated for 0.1 mag of widening (indicative only, the method fails when there is a
  second mode): M30 +0.95, M55 +1.07, NGC 4147 W -1.01, NGC 4147 Ying-iso -1.28, NGC 5466 -0.72, NGC 6362 -0.36,
  NGC 5053 -0.21.
- Fix: flag fits with > 20% of the weight on an edge; widen the boxes that are hit (M55 mu to 13.6 and its E floor
  down, M30 mu to 14.4, NGC 4147 mu to 16.6, NGC 5053/5466 mu top +0.1) or replace the flat boxes by independent
  priors (C3, C4).

**C3 (F05, high). Ying's distances are 0.07-0.12 mag beyond BV21, and at his distance W reproduces his ages.**
- Evidence: Table 7 (`main.tex` l.445-505) converted with mu0 = mu - 2.815 E against BV21 (`findis_tab.tex`, mean
  distances): M15 +0.116, M30 +0.089, M55 +0.108, NGC 4147 +0.112, NGC 6362 +0.103, 47 Tuc +0.068, NGC 5466 +0.047,
  NGC 5053 +0.002 (published row; +0.094 for his real 2D-KS file). The values change by <= 0.02 for R = 2.615-2.86.
  Each is only 1-2.6 sigma on its own, but all have the same sign. For 47 Tuc and NGC 6362 the offset comes from his
  lower E (E 0.02-0.03 below Harris at a literature apparent modulus). Matched-distance refits
  (`audit/verify/F05_impact_work/matched_distance.py`, output `summary.txt`): see the table in section 2.2.
- Effect: for NGC 4147, NGC 6362 and M55 the whole W-Ying gap is a distance gap. W at his mu0 gives 12.52 / 11.46 /
  12.91 (12.40 / 11.79 / 12.15 in his exact cell). Ying's isochrones in our pipeline at BV21: NGC 4147 12.55 -> 13.50
  (13.23-13.29 if E is also held at Harris); M15 12.57 -> 13.66 with E free (E drops to 0.058), but only 12.74-12.82
  at literature E. The distance gap explains none of M30, M15 W or M15 DSEP4.
- Caveat: BV21 has no Gaia-parallax term for M15, NGC 4147, NGC 5053 or NGC 5466; allow ~0.05 mag systematic.
- Fix: compare with Ying only at matched distances; add an independent distance prior (BV21, sd 0.04-0.05). That
  would move these clusters' ages more than any other input audited.

**C4 (F12, medium). W ages under independent distance and reddening: priors are not why W is old.**
- Evidence: `audit/A3_distance_reddening_data/distance_prior_part1-4.txt`, rerun in `audit/verify/F12_work/rerun_A3_v2.txt`.
  W implied mu0 - BV21: M15 -0.060 (Ying box) / -0.019 (grid), M30 -0.054, M55 -0.038, 47 Tuc +0.038, NGC 4147
  +0.030, NGC 6362 +0.022, NGC 5053 +0.019, NGC 5466 +0.092 (M30, M55 and the M15 Ying box are bounds, since they
  pile on the mu floor). With |mu0 - BV21| <= 0.05: NGC 4147 14.40 +- 1.07, NGC 5053 13.29 +- 1.02, NGC 5466
  12.01 +- 0.54, NGC 6362 12.68 +- 0.76, M55 15.41 +- 0.85, M30 16.29 +- 0.39, 47 Tuc W 12.14 +- 0.51, M15 W 15.53.
  The sds shrink by 33-42% for NGC 4147, 5053 and 6362. Swapping to SF11 extinction coefficients changes these by
  <= 0.21.
- Key facts: M30 has no passing 11-14 Gyr W cell anywhere in the box, and its passing cells sit at E 0.002-0.006.
  M15 W needs E68 ~0.031 at every passing age against literature 0.10, while Ying's isochrones fit at E 0.06-0.09
  with the same MIST ACS BCs and photometry, so the offset is in W. M55 passes at 12-17 Gyr at BV21 + Harris E and
  ranks old; at SFD-based E(B-V) ~0.115 it drops to 13.1-13.7 Gyr with only 2-7 runs passing.
- Fix: report the BV21 + literature-E posteriors next to the flat-box ones. Treat M30 and M15 W as W model failures.

**C5 (F28, medium; rank 3 for M55). The M55 [alpha/Fe] prior is N(0.2, 0.1), not N(0.40, 0.1).**
- Evidence: Ying's 10,000 Zenodo M55 sets have [alpha/Fe] mean 0.200, sd 0.113 (0.0: 1557, 0.2: 6882, 0.4: 1537);
  our 1000 W var files (`emul_W14/gc_v7/m55_1000/var`) 0.0: 149, 0.2: 685, 0.4: 163, 0.6: 3. Ying 2025 Table 4
  (`main.tex` l.153-154) gives Normal 0.40 +- 0.1 (Rain et al. 2019). All other clusters match Table 4 (NGC 6362 has
  the right mean but sd 0.086 instead of 0.03). Our strict posterior by [alpha/Fe]: 0.0 -> 16.05, 0.2 -> 15.58,
  0.4 -> 14.27 +- 1.60. Our 2D KS barely discriminates [alpha/Fe], so the weights follow the prior shares.
  (`audit/verify/F28_work/reweight.txt`, `ying_reweight.txt`.)
- Effect: reweighting our W M55 to N(0.4, 0.1) gives 14.05 +- 1.80 (shift -1.43; run bootstrap -1.37 +- 0.37; scaled
  and shifted variants -1.47 to -1.48), with the effective number of runs falling from 237 to 27. Ying's own result
  moves only 12.27 -> 12.16, because his KS already favours 0.4. The shift is entangled with the ceiling and corner.
- Fix: regenerate the M55 var files with [alpha/Fe] from N(0.40, 0.1), build W isochrones and refit (cheap with W).

**C6 (F22, medium). The W sets model 12% less Z than Ying's isochrones for the same var file.**
- Evidence: `emul_W14/gc_v7/gen_gc_iso.py:205` (default `--z-factor 1.121`) and :241-245; every generation log
  prints z-factor 1.121. Ying's 2024 `outiso` headers (e.g. `Catherine/NGC5466/outiso/feh200.10000`) equal Martin's
  getz to 4 digits (ratio to ours 1.1208-1.1213; 0.0496 dex).
- Effect (`audit/verify/F22_work/feh_age_reweight.txt`; method A = exact reweighting of each posterior to a [Fe/H]
  prior shifted by +0.0496 dex, method B = per-run OLS): W(Ying's Z) - W(ours) = NGC 5053 -0.46 / -0.26, NGC 4147
  -0.40 / -0.33, M55 -0.32 / -0.15, NGC 6362 -0.21 / -0.35, NGC 5466 -0.12 / -0.26, M15 grid -0.08 / -0.03, 47 Tuc
  -0.07 / -0.43, M30 -0.06 / -0.20. That is 25-40% of the NGC 4147 and NGC 6362 gaps and <= 10% of M15 W, M30 and
  M55. It has the same sign in every cluster, so it does not separate them.
- Fix: quote W-vs-Ying comparisons with both Z conventions, or refit a subset with `--z-factor 1.0` to confirm the
  reweighting.

**C7 (F13, medium). 47 Tuc: the missing PSF term changes which cells pass.**
- Evidence: `tuc_final_mc_refined/setup.json` and `tuc_final_W14v7_refined/setup.json` have `extra_sigma_table: []`.
  The preset at `pipeline.py:171-174` defines a table calibrated on 2026-10-25 (F606W 16.0: 0.0074, 17.8: 0.0031,
  18.2: 0.0040, 18.6: 0.0049, 18.9: 0.0059), applied by `ast.py:523-532`. Null 0.00538 +- 0.00174, so the cut is
  0.01059. With the table the 12 Gyr best KS falls from 0.0098 to 0.0070. A stratified rescore of 209 cells
  (`audit/verify/F13_work/analyse.txt`) gives 11.84 -> 11.52 +- 0.72 on the sample; the weight at 9.5-10.5 Gyr goes
  from 0 to 8% and the runs with weight triple. A constant 0.0059 per band fits worse everywhere and says nothing.
- Effect: 47 Tuc DSEP4 ~11.72 +- 0.66 -> ~11.4 +- 0.76 (-0.32 +- ~0.1). W is probably similar (not tested). The
  shift could be larger if (mu, E) were re-optimised or the D17 mu ceiling lifted (whole-grid optimum 10.3 Gyr at mu
  13.49). Still agrees with Ying.
- Fix: refit (or rescore the passing and near-cut cells with re-optimised mu, E) using the preset table, and
  regenerate the null with the same model.

**C8 (F20, medium). The sCMDs are too narrow in colour in every GC fit.**
- Evidence: `audit/A7_work/A7_ctx_width_<CL>.txt` (obs / sCMD / quadrature excess): M15 0.0148/0.0121/0.0084,
  47 Tuc 0.0121/0.0088/0.0084, M30 0.0089/0.0061/0.0064, NGC 4147 0.0095/0.0080/0.0050, M55 0.0077/0.0050/0.0059,
  NGC 6362 0.0086/0.0056/0.0065, NGC 5466 0.0084/0.0058/0.0061, NGC 5053 0.0113/0.0073/0.0087. Seed-averaged, the
  excess is ~0.0005-0.001 smaller. Real stars fit the PSF 1.2-4.6x worse than artificial stars (`A7_qfit_psf.txt`),
  as Ying 2025 sect. 4.1 says. Every refined setup has `extra_sigma_v = extra_sigma_i = 0`, `extra_sigma_table = []`.
  The bootstrap nulls are drawn from the same generator and share the deficit.
- Effect at the per-age best cells (constant scatter, seed-averaged): M30 KS rises more at 12-15 Gyr than at 16, and
  the minimum stays at 16; M55's minimum moves 16 -> 17; NGC 4147 is unchanged at 12; NGC 6362 12 -> 13 and NGC 5466
  10 -> 11, both within noise; M15 DSEP4 stays at 14. Expected shifts <~ 0.5 Gyr, and older for M30/M55. It is the
  same size in agreeing and disagreeing clusters.
- Fix: add a per-cluster, magnitude-dependent `extra_sigma_table` from the measured excess (a constant per-band
  sigma overshoots the observed MS width). Rebuild the nulls with it.

**C9 (F15, medium). The large-N posteriors rest on a handful of runs; the M15 sds are underestimated.**
- Evidence: `audit/verify/F15_work/f15_check.log`. Best cell z: +2.53 (M15 DSEP4), +2.26 (M15 W), +2.17 (47 Tuc
  DSEP4), +1.44 (47 Tuc W). Runs passing: 12/500, 5/988, 17/996, 36/687; n_eff 11.0, 2.9, 10.4, 19.8. Stability against
  the cut k: M15 DSEP4 14.21 +- 0.18 (k 3), 14.23 +- 0.33 (k 4), 14.12 +- 0.59 (k 5); shifted null 13.89 +- 0.84; scaled
  13.32 +- 0.94. M15 W 15.83 +- 0.14 (k 3), 15.56 +- 0.74 (k 4), 15.09 +- 1.36 (k 5), shifted 14.77 +- 1.52, scaled
  13.81 +- 1.52. 47 Tuc 11.70-11.72 (DSEP4) and 11.87-12.05 (W) for every rule.
- Effect: the M15 DSEP4 tension with Ying falls from 1.9 sigma (strict) to ~0.5 (shifted); M15 W from 5.9 to ~0.9.
  47 Tuc is robust, because each top run passes over a 1.5-2.5 Gyr range.
- Fix: report best z and n_eff; quote M15 with the shifted-null or k-scan width.

**C10 (F16, medium). The strict rule is a goodness-of-fit cut plus counting of (run, age) cells.**
- Evidence: `posterior.py:129-144` (frozen copy): keep cells with KS <= null mean + 3 sd and weight them by the null
  KDE density (`audit/verify/F16_work/f16.log`). The density is non-monotone below the null mode, but capping it
  changes every age by <= 0.001. Equal weights change ages by -0.14 to +0.40. Monotone alternatives: a Gaussian with
  sigma = sd/sqrt2 gives NGC 4147 W 12.82, NGC 5466 10.92, NGC 5053 12.89, NGC 6362 12.52, M55 15.70, M30 16.36, M15 W
  box 15.44; sigma = sd/4 gives NGC 4147 11.88 and NGC 5466 10.05; the bootstrap p-value gives 13.86, 11.87, 13.37,
  12.50, 15.42, 16.24.
- Effect: the size depends entirely on an uncalibrated weight width. A sharp rule brings NGC 4147 W within 0.3-0.6
  Gyr of Ying but pushes the agreeing NGC 5466 0.9-1.8 Gyr below him. M55, M30, M15 W and NGC 6362 stay discrepant
  under every rule.
- Fix: a likelihood built from the noise of KS differences (see U1), keeping the null only as a goodness-of-fit
  check.

**C11 (F14, medium). The M15 DSEP4 Ying-box posterior depends on the PDMF slope.**
- Evidence: `audit/A2_scripts/age_impact.csv` (label `M15_DSEP4_yingbox`). Paired seed-7 shifts for alpha -0.5 minus
  -1.0: 12.0 Gyr -0.0022, 13.0 -0.0019, 13.5 -0.0032, 14.0 +0.0020, 14.5 +0.0015 (trend +1.20 +- 0.43 e-3 per Gyr).
  At -0.5 none of 8 tested 14 Gyr draws passes the cut 0.01536. On seed 7 the -0.5 minimum stays at 14 Gyr, and over
  both seeds 12.5 and 14.0 tie. At the whole-grid bootstrap cell the 2D KS is minimised at alpha -1.00 (0.0137;
  -0.5 gives 0.0147; -0.25 gives 0.0163).
- Effect: up to ~1 Gyr if a flatter slope were imposed (crude propagation: bimodal, mean ~13.1-13.2, width ~1), but the
  KS does not support -0.5. Ying used -0.99, so the slope is not the cause of 14.21 vs 13.39.
- Fix: refit with alpha as a nuisance parameter, or rescore the top few thousand cells at -0.5 and -1.36.

**C12 (F21, medium). The M15 fits read a truncated copy of the ACS catalogue.**
- Evidence: `Files_from_Martin/M15_data/M15.dat` (41,500,672 bytes = 10,132 x 4096) is byte-identical to the start of
  `scmd_tb/ying8_W14v7/inputs/acs/NGC7078.M15/final/REAL/NGC7078R.RDVIQ.cal.adj.zpt` (48,451,725 bytes): 231,845
  complete rows of 270,678 (14.3% missing, mostly y > 4000). Fit stars 32,085 against 34,938 (8.2% missing, none
  within 800 px). It is the `obs_raw` of all six M15 setups, and Ying's `M15_fitstars_2dKS.dat` comes from the same
  truncated file.
- Effect (`audit/verify/F21_work/F21_fineE_*.txt`, E in 0.001 steps): the KS minima change by -0.0008 to +0.0008
  (seed noise ~0.001); the best E moves by -0.001 to -0.002; the strict cut would scale to ~0.0147. Estimated <= 0.1-0.2
  Gyr younger. A7's coarse full-catalogue valley was an artefact of 0.002 E steps. The KS changes by ~0.007 per 0.001
  in E, so the 0.001 refinement step itself adds a few 0.001 of quantisation noise.
- Fix: use the full catalogue in any M15 refit.

**C13 (F17, medium; our value is right). 47 Tuc: Ying's -0.84 is too steep for the central-field fit stars.**
- Evidence: -0.84 is Paust 2010 Table 3 (`p.txt:346`); Ebrahimi gives -0.45 +- 0.12 (`H_Ebrahimi.tex:714`). With E
  re-optimised, the -0.84 penalty at the best cells is +0.0015 (11-12 Gyr) and +0.0031 (13 Gyr); no -0.84 cell
  reaches the cut 0.01059, and the penalty grows with age. MS-LF best alpha -0.45 +- 0.17 (DSEP4), -0.22 +- 0.14 (W);
  faint-MS bins -4.2/-3.5/-3.0 sigma at -0.84 against -3.2/-1.0/-0.1 at -0.45.
- Effect: none on our ages. A fit with his slope would tilt young and empty the strict posterior. Part of the 47 Tuc
  agreement may therefore be coincidental (his isochrones at -0.45 might fit older; untested).
- Fix: keep -0.45; note the slope difference in any comparison.

#### B. Ying's side (the reference values)

**C14 (F03, high for the comparison). The published NGC 5053 "2D KS" row is his fiducial-line fit.**
- Evidence: Table 7 (`main.tex` l.483): 13.14 +- 0.54, [Fe/H] -2.31, mu 16.25, E 0.01. His
  `Catherine/NGC5053/utiles/NGC5053_chi2_simple_iso.csv` (iso_fit.py chi2 against the fiducial line, 2024-07-04)
  reproduces it with the rule that reproduces his M30, M55, NGC 4147 and NGC 5466 rows: 13.16 +- 0.57, -2.33, 16.257,
  0.008. His complete 2D-KS file `NGC5053_chi2_2dKS.csv` (400,344 rows = every file in `outchi2/`) gives 11.93 +- 0.53,
  -2.18, 16.337, 0.008. Best KS by age: 11 Gyr 0.0158, 12 Gyr 0.0149, 13 Gyr 0.0211, 14 Gyr 0.0308. The same rule
  on the other clusters' simple_iso files does not reproduce their rows (M30 14.08, M55 15.32, NGC 5466 12.74), so the
  coincidence is specific to NGC 5053.
- Effect: no change to our ages. The reference becomes ~11.9 +- 0.5 (11.4-12.5 for other widths), so our W 13.27 is
  +1.3 Gyr (0.76 sigma) older; our best cell (11.3) and mode (11.8) are at his age. An unsaved 2D-KS run cannot be
  excluded; the four-number match plus the negative controls point to a file mix-up.
- Fix: use ~11.9 +- 0.5 as the NGC 5053 reference. Telling Martin Ying and Brian Chaboyer is outward-facing and your
  call.

**C15 (F24, medium). The 47 Tuc published 2D-KS age cannot be reproduced.**
- Evidence: `Catherine/47Tuc/outchi2` holds 38,264 2D-KS cells from 1,529 of 10,000 runs (102 complete), run with
  `obs_type 'fitstars.dat'` (78,435 stars, SGB +- 3.5 mag; the paper says +- 2) and M15's SGBartStar. Under his rule it
  gives 13.3-13.5 +- 0.8, mu 13.37. No 47 Tuc 2D-KS combined CSV exists. His Voronoi file gives 11.72 only with a
  tuned width (n_eff 11).
- Effect: none on our fits. The 47 Tuc 2D-KS reference is unverified; our fits agree with his Voronoi value (11.89)
  either way.
- Fix: ask him for the complete 47 Tuc 2D-KS output.

**C16 (F25, medium). The M15 published 2D-KS row cannot be checked.**
- Evidence: three on-disk M15 2D-KS outputs: `outchi2_2dks_rerun` (218,911 cells; 73% at the box corner mu 15.6,
  E 0.08; rule gives 14.2-14.35), `outchi2_temp` (14.3-14.8; 72% at the corner), `outchi2_kde_update` (wider box;
  11.3-11.5 at mu 15.69-15.72). None gives 13.39 / mu 15.49. The replica of his code
  (`scmd_tb/m15_martin_replica/README.md:139-152`) gives 13.2, mu 15.43, E 0.080, but with M55's SGBartStar and
  deltaMag 2.0.
- Effect: none on ours. Use 13.2-13.4 as the M15 reference; our gaps are the same either way.

**C17 (F30, medium). NGC 6362: nothing of his fit can be checked.**
- Evidence: there is no `Catherine/NGC6362`. His Zenodo `NGC6362_MC_iso.h5` holds one isochrone for every set. His
  notebooks give SGB 18.19 and zp 31.6087/30.88; ours are 18.24 (our rule, `make_setups.py:65`) and 31.6287/30.9003.
  Our zp is 0.02 mag above his in every ying8 cluster, NGC 5466 included, so that offset is common. The 71,000-star
  AST file is the one he used.
- Effect: his SGB in our fit moves 12.47 to ~12.25-12.3 (`audit/verify/F30_work/analyse.txt`); his zp alone +0.03.
- Fix: optional rerun with SGB 18.19 for like-for-like.

**C18 (F31, medium as literature, negligible for ages). Ying 2025 Table 5 input errors.**
- Evidence: Milone Table 2 (`m12.txt` l.1383-1390): NGC 7078 WFC f(q>0.5) 0.017 +- 0.003; the next row, NGC 7089
  (M2), is 0.013 +- 0.003, which is what his Table 5 and every `global_var.py` (`Catherine/M15/simulateCMD/global_var.py:15`)
  carry for M15. PDMF: his 47 Tuc -0.84 is Paust's, and Ebrahimi gives -0.45; his M15 -1.00 attributed to Paust is
  Ebrahimi's (Paust has no M15); his code uses -0.99 for M15. All his other Table 5 entries are exact copies.
- Effect: 0.013 vs 0.017 changes the M15 KS by -0.0009 / +0.0004, within seed scatter.
- Fix: keep our 0.017 and -0.45; note the slips when comparing.

**C19 (F29, medium). His synthetic-star errors are anchored to the wrong magnitude in M55, NGC 5466 and 47 Tuc.**
- Evidence: `Catherine/<CL>/simulateCMD/define_errors.f90:5` (the copy `TestCMDPAR.sh` compiles) sets SGBartStar to
  the short/long boundary for M55 (-14.08/-14.14) and NGC 5466 (-14.173/-14.147), and to M15's value for 47 Tuc. The
  right AST-frame SGB values are M55 -13.70/-13.553, NGC 5466 -13.373/-12.980 and 47 Tuc -13.554/-13.228 (offsets
  -0.38/-0.59, -0.80/-1.17, +0.54/+0.40 mag). A replica of his code with the wrong anchor reproduces his recorded KS
  values.
- Effect: on his ages, M55 +0.02 to +0.06 and NGC 5466 -0.28 to -0.44 (toward ours); 47 Tuc untested. Ours: zero (our
  code has no SGBartStar). It does not explain his M55 width argument either.

**C20 (F26, medium). His weighting is relative to the best fit, so his errors are rule- and box-conditional.**
- Evidence: a Gaussian in KS - KS_min with s = 0.003-0.004 reproduces his M30, M55, NGC 4147 and NGC 5466 rows. His
  null (`Files_from_Martin/Analysis_code/cmd_fitting/vorbin_chi2.py:1251-1340`) has no (mu, E) search; the paper gives
  no weight formula. His M55 null, digitised from his figure, has sd 0.0012, so s ~ 2.5 null sd; in the M15 replica
  the best fit sits 9.4 null sd above the null.
- Effect: none on our fits. His rule applied to our grids (s = our null sd) gives M30 16.25, M55 15.50, NGC 4147 13.54,
  NGC 5053 13.34, NGC 5466 11.42, NGC 6362 12.48, so the rule does not explain the gaps. Our sds (1.2-1.7) against his
  (0.45-0.73) differ partly by rule; do not read them as precision differences.

**C21 (F27, medium, context). His own fiducial-line fits put M30 and M55 at 14-15 Gyr.**
- Evidence: his rule on `Catherine/M30/utile/M30_chi2_simple_iso.csv` gives 14.08 +- 0.74 (mu 14.696) and on M55
  15.32 +- 0.55 (mu 13.809, our W M55 best-cell mu). Both still improve at his 16 Gyr ceiling. The statistic has no
  error model, and 12 vs 16 Gyr differ by only 1-2 mmag rms. His fiducial ages exceed his 2D-KS ages in every cluster
  (NGC 5466 12.74 vs 11.64; NGC 5053 13.16 vs 11.93), but only M30 and M55 run to the ceiling.
- Effect: none on any age. The old pull in M30 and M55 is at least partly in DSEP-type morphology, not W only.
- Fix: compare KS residual maps of the best old and best ~12 Gyr cells for M30 and M55.

#### C. NGC 6791

**C22 (F34, medium; rank 4). Every NGC 6791 leg uses MIST [Fe/H] = -3.0 bolometric corrections.**
- Evidence: `scmd_noco_pipeline/scmd_grid_red_dist_chaboyer_g_err_3err_test_noco.py:57-74` takes
  `os.listdir(~/.fidanka/bol/MIST/UBVRIplus)[3]` = `fehm300.UBVRIplus`. The same holds in the emul, W14 and W14feh
  copies (W14feh hard-codes the same md5 copy), the frozen `pipeline.py:61` default and the three `scmd_ngc6791_real`
  legs now running. The referee mock was made with the same table, so the mock recovery is self-consistent.
- Effect: on iso 22098 at 8.3 Gyr, fehm300 - fehp025 is dBP-RP -0.050 and dG +0.150 at the turnoff, -0.058/+0.050 at
  the SGB. That is not a uniform shift, so DM and E cannot absorb it. Curve matching (`audit/verify/F34_work/bc_feh_effect2.out`)
  puts a fehm300 fit 0.4-0.8 Gyr too young on real data. The paper's real-data run has 37.8% of its best cells at the
  E(B-V) ceiling 0.20 and 37.7% at DM <= 13.24, consistent with this. No effect on mock numbers or GC fits.
- Fix: rerun a few real-data runs with BCs at [Fe/H] +0.25/+0.5 (fehp025/fehp050); use the metal-rich table in all
  real-data fits.

**C23 (F32, medium). No NGC 6791 leg includes core overshoot or the OPAL Monte Carlo scaling.**
- Evidence: `~/mcdsep/MC_var` ALPHAC uniform 0-0.2 Hp (16/50/84%: 0.032/0.100/0.168). OG (`~/dsepX`, MC off) never reads
  it (namelist default 0). New is fed `MC_var_noco`, which differs only by ALPHAC = 0. In Catherine's code (W's
  training) LOVSTC is local in `mread`, so ALPHAC never reaches the model. The OPAL scaling is dead in `dsepX_fixed`.
- Effect: real-data age too young by an untested amount. The upper-side estimate from a TAMS-lifetime track test is
  +1.0-1.3 Gyr on 8.4; with a Demarque-type mass ramp the 1.07-1.10 Msun turnoff stars would get only ~0-0.05 Hp. The
  OPAL scaling adds +-0.4-0.6 Gyr of spread. Leg-to-leg offsets cannot measure it. No GC effect (no convective cores).
- Fix: state the omission with every NGC 6791 age; a DSEP4 MC-on grid with ALPHAC from the var files, and a decision
  on the mass ramp, is the only real test.

**C24 (F33, medium). The NGC 6791 mock recovery is edge-truncated.**
- Evidence: the grid is DM 13.23-13.50 and E(B-V) 0.10-0.20 (`..._noco.py` l.1053-1054); the mock input is DM 13.28,
  E 0.20, on the E top edge. Passing cells: 31.4% at E 0.20, 17.9% at DM 13.23, 46.3% on either edge; ages rise toward
  both edges (OLS age = 8.67 - 9.6 (DM - 13.28) + 7.4 (E - 0.20)). Sets whose best cell is interior give 8.27 Gyr
  (truth 8.3); edge-best sets give 8.7-9.5.
- Effect: the recovered E 0.181 is mostly truncation, and an untruncated grid would probably give an older, wider
  mock posterior (+0.1 to +0.5, inferred). The paper's "no significant age bias" is not secure until this is rerun.
  Also, the paper's "DM offset -0.094" for the DSEP mock is an arithmetic slip: 13.251 - 13.280 = -0.029 (-0.094 is
  the MIST mock's offset).
- Fix: rerun the mock recovery with E(B-V) 0.10-0.30 and DM 13.0-13.6, or put the mock at the box centre.

**C25 (F09, high for the paper's description, low for the age). The NGC 6791 OG isochrones were built with Monte Carlo physics off.**
- Evidence: `/dartfs-hpc/rc/lab/C/ChaboyerB/Isochrones_Only_July_10` came from `~/dsepX` with LMonteCarlo never set
  (`grep -il lmontecarlo ~/nml/*` finds nothing; `~/mcdsep/run/runmc_2.sh:32,37,40`). Only [Fe/H], [a/Fe], Y and
  CMIXLA varied. KTTAU = 5, diffusion at 1.0, no overshoot and the namelist S-factors were fixed for every run;
  plasma-neutrino losses x0. Data test: diffusion (FGRY) is dead in OG (rho +0.07) and live in New (rho -0.80). The
  paper's real-data run (`~/combined_2d_ks_results_20251230_000335.csv`, 1182 stars) read `sCMD_July_11`, generated
  from these isochrones.
- Effect: New - OG = +0.05 +- 0.03 Gyr on the mock; the posterior sd grows by ~0.02. The paper's text implies diffusion,
  overshoot, KTTAU, nuclear rates and opacities were varied; in OG they were not. (Your standing rule says MC must
  always be on: this set should be treated as legacy.)
- Fix: use New (`Isochrones_noco`, MC on) as the DSEP3 baseline; report OG as legacy.

**C26 (F35, low). The NGC 6791 pipelines use imf_slope -1.02, an M92 slope.**
- Evidence: every NGC 6791 path (`..._noco.py:296, 837, 1101`) and the `pipeline.py:72` default; the value comes from
  the `MakeTestCMD.f90` header (l.7-11). The referee mock used the same slope (`~/scmd_grid_red_dist_chaboyer_g_err_3err_test_for_referee.py:950`).
- Effect: a -1.02 vs -0.2 mismatch shifts the age by +0.03 to +0.05 Gyr (`audit/verify/F35_work/slope_age_test.out`):
  the quota sampler fixes the counts, and the sampled mass range spans only a factor ~1.14.
- Fix: use -0.2 in real-data fits and state the origin of the slope.

### 4.2 Disputed (4) and uncertain (2): both sides

**D1 (F02). Ying's 2024 isochrones: a step at cocoef = 1.0; only the cocoef >= 1 half ever fits.**
- Fact side (confirmed): in his Zenodo HDF5 the cocoef < 1 sets are 27-31 mmag redder at the turnoff, 33-55 mmag on the
  MS and 54-64 mmag on the RGB, and 0.05-0.07 mag fainter at the turnoff and ~0.09 at the SGB, with a step fitted
  exactly at 1.00. Within each half cocoef has no effect. His weighting puts >= 0.9996 of the weight on cocoef >= 1 in
  all five ying8 clusters checked; our runs with his isochrones put 0.9998 (M15) and 0.9984 (NGC 4147) there. The
  rejected half gives +0.28 to +1.06 Gyr older ages when ranked against its own best. alexcoef has no effect in his
  isochrones (`dsepX_stable/src/alex.f:117-118` sets 1.5).
- Impact side (refuted): the cocoef >= 1 half is the normal one; it agrees with DSEP4 (M15 turnoff colour +10, SGB
  -5 mmag) and W within ~10 mmag. Conductive opacity has no effect on the MS or turnoff, so dropping the broken half
  halves the sample without biasing the age. Our runs with his isochrones are unchanged (12.57, 12.55). The defect is
  the same in every cluster, so it cannot separate agreeing from disagreeing ones.
- Reading: a real build defect in his isochrones; no age systematic. Use only cocoef >= 1 sets when comparing
  isochrone shapes, otherwise the W-Ying colour offset nearly doubles.

**D2 (F04). The M15 DSEP4 fit needs a modulus 0.14 mag beyond BV21.**
- Fact side (confirmed): the DSEP4 posterior sits at mu0 15.291 +- 0.020 (Ying box) / 15.301 (grid), against BV21
  15.149 +- 0.019 and Bhardwaj et al. 2021 15.196 +- 0.047. No DSEP4 cell passes in the BV21 window (best 0.01646
  against the cut 0.01536), but it misses by 0.0011, less than the per-cell noise (~0.0035). BV21 has no Gaia
  parallax for M15; with a ~0.05 systematic the gap is ~2.7-3 sigma.
- Impact side (refuted): the DSEP4 age hardly depends on the distance. A BV21 prior moves it by -0.1 to +0.3
  (13.6-14.2). Ying's isochrones in our pipeline land at mu0 15.27 and his own Table 7 at 15.265, so the long modulus
  is shared by all DSEP-type sets on these data: a common data, zero-point or reddening cause, not a DSEP4 defect. The
  bigger DSEP4 caveat is its poor best fit (min KS 0.0134, 2.2 null sd above the null mean, at every distance).
- Reading: a caveat to quote with the M15 DSEP4 age, not a correction. The distance prior moves Ying's isochrones
  (+0.6-0.9) far more than DSEP4.

**D3 (F07). Winner's curse: grid minima are biased low against a null that is not minimised.**
- Fact side (confirmed): each (run, age) KS is the minimum over (mu, E) of one common-seed surface
  (`pipeline.py:108-109, 256-260`; `ks_refine/refine.py:92`), while the null is scored at one fixed cell
  (`bootstrap.py:65-101`). Re-scored with 30 other seeds, the best cell is +1.13 null sd worse (NGC 4147 W), +1.06
  (NGC 4147 with Ying's isochrones), +1.59 (NGC 6362), +0.54 (NGC 5053), +0.21 (NGC 5466), +0.08 (M55). Adding these
  biases to every grid KS: NGC 4147 W -0.31 to -0.46, NGC 5053 -0.38 to -0.47, NGC 5466 -0.12, NGC 6362 +0.07 to
  +0.10, M55 +0.01 to +0.10.
- Impact side (refuted): the large gaps belong to the single overall best cell, the winner among ~10^4-10^5 cells. At
  the near-cut cells that decide the posterior the bias is -0.5 to +0.7 sd, with a cluster-dependent sign, because
  each seed shifts the whole surface by ~0.3-0.8 sd. The equivalent cut is k ~2.3-3.5. Removing the seed noise moves
  ages 0-0.9 Gyr older, not younger.
- Reading: the mechanism is real (the null does not match the profiled statistic, and the common seed adds an
  offset outside the error budget). The effect on the means is <= 0.5 Gyr, with an unsettled sign. Not a cause of any
  disagreement. Fix with K x N sCMDs or a null built with the same (mu, E) optimisation.

**D4 (F10). The NGC 6791 pipelines contain no binaries.**
- Fact side (confirmed): `binary_fraction = 0.0` sits in `simulate_stars()`, which is never called
  (`..._noco.py:296, 330-331`); `quota_sample_stars()` (:837, :1101) has no binary step; the referee mock is
  binary-free too. With the data's 0.05 ridge cut applied to A1's toy, binary-free models inflate the KS by +0.023
  (f = 0.25) and +0.082 (f = 0.54).
- Impact side (refuted): measured with the production code (`audit/verify/F10_impact_work/analyse_fine.txt`), the
  penalty at the minimum KS is +0.003 to +0.005 (f = 0.25) and +0.022 (f = 0.54). A binary-free model fitted to a
  cleaned binary mock comes out 0.1-0.35 Gyr younger. On the real data, adding fb = 0.10-0.25 to the models moves the
  cut-passing age by only +0.01-0.05. Also, the paper's own binary test (`~/scmd_grid_red_dist_chaboyer_g_err_3err_test_binaries_imf.py:854-855`)
  hard-codes imf_slope = 0.0, so its "fb = 0.25 shifts KS by ~1e-3" was confounded by a flat IMF.
- Reading: no effect on the mock numbers; a secondary real-data systematic (<~0.3 Gyr, sign uncertain, probably
  young). Add the binary step anyway, with the same ridge cleaning applied to the model.

**U1 (F08, uncertain). The null sd is wider than the noise of a model comparison.**
- For: the null measures the absolute noise of one cell, most of it data noise common to all cells. For NGC 4147 the sd
  of KS(cell) - KS(best) under data resampling is 0.0005-0.0016 against a null sd of 0.0053 (3-10x). The 13 vs 12.1 Gyr
  preference survives model noise at ~5 sigma.
- Against: the factor is only 1-3x for M55 and NGC 5466, and NGC 5053 and NGC 6362 were not measured. Rescoring the
  15-20 best runs per age on K x N sCMDs (`audit/verify/F08_impact_work/kxn_weights.log`) leaves NGC 4147 W bimodal
  (56-80% at 12.0-12.1, 19-35% at 16-16.5; mean 12.9-14.0). NGC 5466 goes to 10.6-10.75 (away from Ying), M55 to
  ~17.0, NGC 6362 to 12.5-12.9. The sharpening cannot be done on the existing one-seed grids (per-cell model noise
  ~0.0035).
- Reading: a real weakness for future fits (use K x N scoring and a difference-based likelihood). It does not explain
  any disagreement.

**U2 (F11, uncertain). W's turnoff-to-subgiant gap is smaller than DSEP4's and Ying's.**
- For: at the same var set and age, Ying's isochrones (cocoef >= 1) have a turnoff 59-88 mmag fainter, 7-12 mmag
  redder and a TO-SGB F606W gap 77-113 mmag larger than W in all six metal-poor clusters (reproduced). A smaller gap
  makes W look younger, so W needs older ages to match.
- Against: W - DSEP4 in M15 is +12.5 mmag (range -3 to +33) when interpolated, not +22 (A6 sampled DSEP4's sparse
  points). The gap changes by ~-19 mmag/Gyr, not 10. The offset does not rank with the age gap across clusters
  (NGC 5466 +108 mmag agrees; NGC 4147 +77 disagrees). The link to the dead OPAL scaling is weak (rho -0.36), and
  the proposed test cannot be run (`m15_code_diff_test` has only 9 tracks).
- Reading: plausibly part of why W runs old (0.6-1.2 Gyr for W vs DSEP4 in M15), but not a discriminator.

### 4.3 Refuted (3): do not re-chase

- **R1 (F18) "The sCMDs over-produce MS stars at every best cell."** The count offset exists at the 9 cells tested
  (z +0.5 to +4.9), but it is mainly a 10-16% shortage of model stars on the SGB and lower RGB plus SGB-shape
  structure, not a smooth MS excess. The 2D KS prefers the slope used, not the flatter count-matching one; the offset
  is as large in the agreeing fits (47 Tuc W +4.9) as in the failing ones; flattening alpha by 0.5 moves the
  KS-minimum age by <= 0.15 Gyr.
- **R2 (F19) "Global slopes are wrong for the central-field stars; the local slopes are flatter."** The premise is
  right (global 0.2-0.8 Msun slopes, fit stars 0.57-0.93 Msun), but the flatter local slopes for NGC 5053 and NGC 5466
  were single-seed artefacts (4 seeds, 20x model: +0.2 +- 1.2 and -1.9 +- 1.0). Only 47 Tuc's data prefer a flat slope
  (W 0.0 +- 0.2), and our -0.45 is already close to it; a slope of 0.0 might raise 47 Tuc W by +0.3-0.8 (crude test).
- **R3 (F23) "More binaries favour older cells in every cluster."** True in NGC 4147, NGC 5053, M55 and M15 DSEP4;
  absent in M30; opposite sign in 47 Tuc. Within Milone's errors the KS changes by <= 0.0009, below seed noise. The
  ying8 values equal Ying's, so the binary fraction cannot explain any gap.

### 4.4 Low-severity items checked only by their auditor (for the record)

| F | item | effect |
|---|---|---|
| F36 | MS-width deficit moves the ying8 and M15 valleys only within seed noise | <~0.5 Gyr |
| F39 | 47 Tuc: D17 mu cut and E(B-V) choice | 0.2-0.5 Gyr each; agreement holds |
| F40 | M15/47 Tuc fit stars lie mostly inside Milone's R_min (see 3.1) | none measurable |
| F41 | one MIST BC node per cluster at [Fe/H], not [M/H]; Ying used PHOENIX | few mmag; small |
| F43 | DSEP4 fits include KTTAU 1 sets that W cannot emulate | <= 0.05 Gyr |
| F45 | 1-2% of W runs dropped when a ridge trace crashes (`ridge.py:229`); biased to low mixing length | << 0.05 Gyr |
| F46 | W files contain broken age blocks (0.04-0.28% of (run, age) pairs missing, mostly >= 14 Gyr); `age_limits_W.py` misses them | < 0.01 Gyr |
| F49 | undocumented colour zero-point map (ZPCR) in five of his fits, not in M15/47 Tuc | unquantified |
| F51/F52 | M15/47 Tuc AST zero points 0.012/0.004 below the rule; `zp_mag_frac` 0.57 copied to ying8 | < 0.01 Gyr |
| F53 | [alpha/Fe] histograms drop the 0.6/0.8 runs (`posterior.py` bin edges) | reported [alpha/Fe] biased low; ages none |
| F54/F55 | four statistics scripts lack the age-limit filter; `tucf_statistics.py` reads an emptied var directory | hygiene |
| F56 | NGC 6791 W14 leg is Z-mismatched; W14feh is the like-for-like W leg | use W14feh |
| F57 | NGC 6791 DM is an apparent G modulus but reported as (m-M)_V | labelling |
| F59 | memory note `scmd-reddening-convention-m15.md`: the 0.78 factor is in range (0.76-0.82) but must not be applied to Ying's E(B-V)-based boxes | note fix |
| F60/F61 | swapped [Fe/H] codes in some of his `global_var.py` copies; small inconsistencies in his paper | harmless |

---------------------------------------------------------------------------------------------------------------------

## 5. Next steps, cheapest decisive first

| # | step | cost | expected effect |
|---|---|---|---|
| 1 | **Change what is reported (no new runs).** Stop quoting the M55 W, M30 W and M15 W strict means as ages; for every fit show the per-age KS profile, best cell, weight in the top Gyr and on each box edge. Reclassify NGC 5053 (Ying's real 2D-KS 11.93 +- 0.53). Mark Ying's M15, 47 Tuc and NGC 6362 rows as unverifiable (use 13.2-13.4 for M15). Quote M15 DSEP4 with the shifted-null width (13.89 +- 0.84) or the k-scan, not +-0.18. Quote W-vs-Ying gaps with the Z lever of C6. | none | The picture changes: NGC 5053 joins NGC 4147 (best cell at his age, mean +1.3); M55/M30/M15 W become "W cannot fit young" rather than ages; M15 DSEP4 is ~0.5 sigma from Ying. |
| 2 | **Like-for-like distance posteriors (login node, minutes; scripts exist):** `audit/verify/F05_impact_work/matched_distance.py` and `audit/A3_scripts/distance_prior_test_v2.py`. Report each fit at a Gaussian BV21 mu0 prior (sd 0.05) with literature E (sd 0.015), and at Ying's mu0, next to the flat-box value. | minutes | NGC 4147, NGC 6362 and M55 gaps disappear at his distance; at BV21, W gives NGC 4147 14.4, NGC 5466 12.0, 47 Tuc 12.1-12.3, and Ying's isochrones give NGC 4147 13.5. This settles which distance each published age assumes. |
| 3 | **NGC 6791 BC check (time-sensitive):** the `scmd_ngc6791_real` rerun now running uses fehm300 BCs and binary-free models. Decide whether to stop it; refit a few real-data runs with fehp025/fehp050 BCs. | small | +0.4-0.8 Gyr on the real-data age (crude estimate); fewer best cells at the E ceiling and DM floor. Decisive for the published 8.37. |
| 4 | **M55 [alpha/Fe] fix:** new M55 var files with [alpha/Fe] from N(0.40, 0.1), W isochrones, refit. In the same run widen the box (mu to 13.6, E floor down to ~0.04). Keep the 17 Gyr ceiling unless W's age head is validated above it (unverified above 14 Gyr). | small Slurm job (the M30 grid is finished) | -1.4 +- 0.4 Gyr from [alpha/Fe]; then the open box moves it the other way (~+1, indicative). Tells whether M55 remains a W failure. |
| 5 | **Widen the boxes the posteriors hit** and rerun only the affected units: M30 mu to 14.4; NGC 4147 mu to 16.6; NGC 5053 and NGC 5466 mu top +0.1; NGC 4147 with Ying's isochrones likewise. | moderate | Indicative: NGC 4147 -1.0, NGC 5466 -0.7, NGC 5053 -0.2, NGC 6362 -0.4; M30 about +1 older. Removes the box as the hidden prior. |
| 6 | **Z check:** regenerate ~50 NGC 4147 W runs with `--z-factor 1.0` and refit. | small | -0.3 to -0.4 Gyr, confirming the C6 reweighting so all W-vs-Ying numbers can be quoted at matched Z. |
| 7 | **PSF term:** refit or rescore 47 Tuc with the preset `extra_sigma_table` (re-optimising mu, E) and rebuild its null; then add per-cluster magnitude-dependent tables from `audit/A7_work/A7_ctx_width_<CL>.txt` to all fits. | moderate | 47 Tuc ~-0.3 Gyr and sd x1.15; others <= 0.5 Gyr (M30/M55 older). |
| 8 | **M15 refit with the full catalogue** (`scmd_tb/ying8_W14v7/inputs/acs/NGC7078.M15/final/REAL/NGC7078R.RDVIQ.cal.adj.zpt`). | moderate (500-1000 runs) | <= 0.1-0.2 Gyr younger; removes a known data defect. |
| 9 | **Statistics upgrade for future fits:** K x N sCMDs (K >= 20) or a bootstrap null with the same (mu, E) optimisation; a monotone likelihood built from the noise of KS differences; PDMF as a nuisance parameter for M15 and 47 Tuc. | large | Means move <= 0.5 Gyr; widths shrink for M55, NGC 5466, NGC 6362; NGC 4147 stays bimodal (12 / 16-16.5); NGC 5466 ~10.6 (away from Ying); M55 ~17. |
| 10 | **Is W the culprit for M30/M55?** KS residual maps of the best >= 15 Gyr and best ~12 Gyr cells (W and Ying's isochrones), SGB/lower-RGB separately from MS density; then a DSEP4 MC-on M30 grid (LMonteCarlo = .TRUE. for every [alpha/Fe]; check the "triple-alpha luminosity reached 1%" log line) to see whether DSEP4 also runs to the ceiling. | residual maps small; DSEP4 grid large | Decides between "W failure" and "DSEP-type morphology prefers old ages for these clusters" (his fiducial fits point partly to the latter). |
| 11 | **NGC 6791 before any real-data claim:** widen the grid to E(B-V) 0.10-0.30 and DM 13.0-13.6 and redo the mock recovery; add the binary step with the same ridge cleaning; IMF -0.2; New (MC on) instead of OG; a DSEP4 MC-on grid with ALPHAC from the var files and a decision on the overshoot mass ramp. | moderate to large | Mock +0.1-0.5 older and wider; real data older by the BC and overshoot amounts; binaries <= 0.3. |
| 12 | **Outward-facing (your call):** tell Martin Ying and Brian Chaboyer about the NGC 5053 Table 7 row, the Table 5 slips, the M55 [alpha/Fe] prior, the SGBartStar anchors and the cocoef step; ask for the M15, 47 Tuc and NGC 6362 2D-KS outputs. Note that the Dufresne+26 NGC 6791 real-data fit used physics-off OG isochrones and [Fe/H] = -3 BCs, and that its binary test also changed the IMF. | email | Correct references; possibly a paper erratum. |
| 13 | **Housekeeping:** relabel `gc_mass_functions.csv` as Ebrahimi+20; fix the [alpha/Fe] histogram edges, the hole detection in `age_limits_W.py` and the var path in `tucf_statistics.py`; fix the memory note on the 0.78 factor. These audit notes are not yet backed up (audit rule: no commits); run `polaris/push_code.sh` once you accept them. | minutes | hygiene |

END OF REPORT
