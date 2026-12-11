# WHY.md: why the W fits of M30, M55 and M15 fail (W failure vs DSEP-type morphology)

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
