# A2 audit: present-day mass-function (PDMF) slopes of every cluster fit

Auditor A2_mass_functions, 2026-12-10 (resumed from the cut-off 2026-12-09 attempt; its partial work in A2_lit/ and
A2_scripts/ was re-checked before reuse). Read-only on everything except files under this audit folder.
Convention throughout: alpha means dN/dm proportional to m^alpha (Salpeter = -2.35), unless stated otherwise.

## 1. Literature: what the papers actually say (verified from the LaTeX sources / PDF text on disk)

Sources (downloaded by the first attempt, re-read here):
- Ebrahimi, Sollima, Haghi, Baumgardt & Hilker 2020, MNRAS 494, 4226, "New insight into the stellar mass function of Galactic
  globular clusters": `A2_lit/ebrahimi2020/x/H_Ebrahimi.tex`. Table "Parameters of the best-fitting models" (label table_main,
  lines 703-751). Definition (lines 73-75, 988-990): "single power law mass functions F(m) proportional to m^alpha ... in the
  mass range 0.2 < m/Msun < 0.8". GLOBAL MF from King-Michie multimass models fitted to the central ACS Treasury field plus
  69 ACS parallel fields at 6-12 arcmin (lines 469, 517-520). Kroupa 2001 in this range has alpha = -1.567 (line 995), so
  Salpeter is -2.35: same sign convention as ours. NGC 4147 excluded (no parallel field, line 501).
- Sollima & Baumgardt 2017, MNRAS 471, 3668, "The global mass functions of 35 Galactic globular clusters: I":
  `A2_lit/sb2017/x/SollimaR1_plain.tex`, table "Parameters of the best-fit models" (lines 211-262; Table 1 of the paper).
  GLOBAL MF from the central ACS Treasury field only + multimass models; alpha fitted for m > 0.2 Msun (line 647-649);
  "In the scale adopted here a Salpeter (1955) MF has alpha=-2.35" (line 652-653). Realistic error sigma_alpha ~ 0.3
  (line 669); NGC 5466 solution unphysical (M_lum > M_dyn, line 672).
- Paust et al. 2010, AJ 139, 476 (ACS Survey VIII): `A2_lit/paust2010/p.txt`. Table 3 "Derived Cluster Parameters", column
  "PDMF Slope" (lines 342-364): GLOBAL MF (multimass King models), "The power law is given by the form N ~ M^alpha"
  (Fig. 19 caption, line 746), mass range MSTO (~0.8) down to 0.2-0.35 Msun (lines 758-762); Salpeter = -2.35 in
  their convention (line 819-820). 17 clusters only (Table 2): NGC 104, 288, 362, 1261, 3201, 5053, 5272, 5286, 5466,
  5904, 5927, 6093, 6205, 6341, 6362, 6541, 7099. **NGC 7078 (M15), NGC 4147 and NGC 6809 (M55) are NOT in Paust's
  sample.** The only M15 number in Paust is the literature compilation of Fig. 2 (line 273-275: "on a scale where
  Salpeter = 2.3, range from alpha ~ -0.3 ... to alpha = 2.2 for M15"), a LOCAL, uncorrected slope with the opposite sign
  convention.
- Baumgardt, Henault-Brunet, Dickson & Sollima 2023, MNRAS 521, 3991, "Evidence for a bottom-light IMF in massive star
  clusters": `A2_lit/baumgardt2023/x/restab.tex` (Table 2 = table:main). N(m) ~ m^alpha, GLOBAL (N-body grid fitted to
  HST star counts in radial annuli); alpha_Tot = single power law over [m_Low, m_High]; alpha_Low (m < 0.4) and
  alpha_Med (m > 0.4 Msun) for the two-stage fit, which the paper prefers ("two-stage power-law mass functions provide
  significantly better fits", paper.tex line 563).

### Table A2-1: exact entries (alpha, dN/dm ~ m^alpha) for the fitted clusters

| cluster | Ebrahimi+20 (global, 0.2-0.8) | SB17 Table 1 (global, >0.2) | Paust+10 Table 3 (global, MSTO-0.2/0.35) | Baumgardt+23 alpha_Tot [m range] | Baumgardt+23 alpha_Med (m>0.4) | Ying Table 5 (cited source) | our setup |
|---|---|---|---|---|---|---|---|
| NGC 104 (47 Tuc) | -0.45 +- 0.12 | (not in sample) | -0.84 +- 0.12 | -0.65 +- 0.12 [0.22-0.86] | -1.33 +- 0.26 | -0.84 (Ebrahimi) | -0.45 |
| NGC 4147 | (excluded) | +0.03 +- 0.05 | (not in sample) | -0.05 +- 0.13 [0.20-0.77] | -0.09 +- 0.22 | +0.03 (SB17) | +0.03 |
| NGC 5053 | -1.26 +- 0.04 | -1.29 +- 0.03 | -1.46 +- 0.22 | -1.09 +- 0.14 [0.23-0.78] | -2.03 +- 0.38 | -1.26 (Ebrahimi) | -1.26 |
| NGC 5466 | -1.14 +- 0.06 | -1.68 +- 0.09 (flagged unphysical) | -1.15 +- 0.03 | -0.86 +- 0.12 [0.21-0.78] | -0.97 +- 0.25 | -1.14 (Ebrahimi) | -1.14 |
| NGC 6362 | -0.58 +- 0.07 | (not in sample) | -0.49 +- 0.04 | -0.49 +- 0.15 [0.21-0.80] | -0.69 +- 0.23 | -0.58 (Ebrahimi) | -0.58 |
| NGC 6809 (M55) | -0.83 +- 0.07 | -0.89 +- 0.05 | (not in sample) | -0.93 +- 0.13 [0.16-0.67] | -0.86 +- 0.24 | -0.83 (Ebrahimi) | -0.83 |
| NGC 7078 (M15) | -1.00 +- 0.04 | -1.16 +- 0.07 | (not in sample) | -0.97 +- 0.12 [0.18-0.73] | -1.36 +- 0.15 | -1.00 (Paust) | -1.0 |
| NGC 7099 (M30) | -0.80 +- 0.03 | -0.72 +- 0.02 | -0.92 +- 0.06 | -0.76 +- 0.13 [0.20-0.77] | -1.12 +- 0.16 | -0.80 (Ebrahimi) | (see sec. 2) |

Exact source lines: Ebrahimi H_Ebrahimi.tex lines 714 (104), 723 (5053), 726 (5466), 737 (6362), 744 (6809), 745 (7078),
747 (7099); SB17 SollimaR1_plain.tex lines 228 (4147), 232 (5053), 235 (5466), 253 (6809), 255 (7078), 257 (7099);
Paust p.txt lines 346 (104), 351 (5053), 354 (5466), 360 (6362), 362 (7099); Baumgardt restab.tex lines 15, 23, 28, 32, 57,
98, 103, 105.

## 2. Values used, and the citation check

| fit | slope used | where | literature check |
|---|---|---|---|
| M15 (DSEP4, W, Ying-iso) | -1.0 | m15_final_mc_refined/setup.json, m15_final_W14v7_1000_refined/setup.json, m15_final_yingiso_refined/setup.json `"imf_slope": -1.0` | = Ebrahimi+20 NGC 7078 -1.00 +- 0.04 (global) |
| 47 Tuc (DSEP4, W) | -0.45 | tuc_final_mc_refined/setup.json, tuc_final_W14v7_refined/setup.json; preset comment `code/isochronetoolbox/scmd/pipeline.py:161-163` "(Ebrahimi et al. 2020, Table 2 ...; M. Ying's global_var.py has -0.84)" | = Ebrahimi+20 NGC 104 -0.45 +- 0.12 (global) |
| NGC 4147 (W, Ying-iso) | +0.03 | ying8_W14v7/fits/NGC4147*/setup.json; make_setups.py:36 | = SB17 Table 1 +0.03 +- 0.05 (global) |
| NGC 5053 | -1.26 | make_setups.py:37 | = Ebrahimi -1.26 +- 0.04 |
| NGC 5466 | -1.14 | make_setups.py:38 | = Ebrahimi -1.14 +- 0.06 |
| M55 | -0.83 | make_setups.py:39 | = Ebrahimi -0.83 +- 0.07 |
| NGC 6362 | -0.58 | make_setups.py:40 | = Ebrahimi -0.58 +- 0.07 |
| M30 | -0.80 | make_setups.py:41 | = Ebrahimi -0.80 +- 0.03 |
| NGC 6791 (all pipelines) | -1.02 | pipeline.py:72 default `imf_slope: float = -1.02`; CONTEXT | see finding F8 |

Ying's code (`/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/<CL>/simulateCMD/global_var.py`, `sCMD_vars`): M55 -0.83 (line 8),
NGC 3201 -1.22, M15 **-0.99** (line 16), M30 -0.80 ("#pdmf from Ebrahimi et al (2020)"), NGC 4147 0.03 ("#pdmf from
Sollima, A. and Baumgardt, H. 2017"), NGC 5053 -1.26, NGC 5466 -1.14, 47Tuc -0.84 (47Tuc/simulateCMD/global_var.py,
`elif GC_name == '47Tuc'`: binary 0.009, pdmf -0.84). No NGC 6362 entry exists in any of his global_var.py copies
(there is no Catherine/NGC6362 directory). runsCMD.py:52 reads `self.pdmf` and passes `str(self.pdmf)` unchanged as
argument 3 of TestCMDPAR.sh (runsCMD.py:11,13), which passes `$pdmf` as `MassFunction_power_law_exponent` to MakeTestCMD.

### F1 (info, verified OK): scmd_tb/literature/gc_mass_functions.csv is Ebrahimi et al. 2020, not Sollima & Baumgardt 2017
- Claim: all 32 rows of the csv (alpha +- err and every other column) are identical to Ebrahimi+20's "Parameters of the
  best-fitting models" table (H_Ebrahimi.tex:703-751). None of the 28 clusters it shares with SB17 has SB17's alpha.
  The csv's provenance note (`gc_mass_function_table_raw.txt` lines 2-3: "look like Sollima & Baumgardt (2017 ...),
  Table 2; confirm before citing") and every "likely Sollima & Baumgardt 2017 Table 2" in
  `literature/scmd_cluster_inputs.csv` are wrong attributions; the numbers themselves are correct copies.
- Evidence: `A2_scripts/check_csv_vs_papers.py` (re-run 2026-12-10): "csv alpha+-err vs Ebrahimi Table 4: 32 of 32
  identical ... csv rows also in SB17: 28; with identical alpha: 0". Columns (log M_lum, log M_dyn, r_h, f_remn, t_rh in
  Gyr, M/L_V, r_J) are Ebrahimi's; SB17 gives log t_rh in yr and log rho_0/rho_h instead.
- Impact on ages: none (values right, label wrong). The make_setups.py:15 note "slopes as Sollima & Baumgardt 2017 /
  Ebrahimi et al. 2020" is fine for the GCs (Ebrahimi) and NGC 4147 (SB17).
- Fix: relabel the csv/raw file as Ebrahimi, Sollima, Haghi, Baumgardt & Hilker 2020, MNRAS 494, 4226 (table of
  best-fitting model parameters; global alpha over 0.2-0.8 Msun, dN/dm ~ m^alpha).

### F2 (medium, verified): Ying 2025 Table 5 mis-cites two of its slopes; 47 Tuc -0.84 is Paust 2010, not Ebrahimi 2020; M15 -1.00 is Ebrahimi 2020, not Paust 2010
- Claim: Ebrahimi+20 gives NGC 104 alpha = -0.45 +- 0.12 (H_Ebrahimi.tex:714). Ying's -0.84 for NGC 104, attributed to
  Ebrahimi, is Paust+10 Table 3's NGC 104 value -0.84 +- 0.12 (p.txt:346; also Fig. 19 caption line 744). Conversely
  Paust+10 has no M15 (NGC 7078 is not among its 17 clusters, Table 2/3, p.txt:207-226, 342-364); Ying's "-1.00, Paust
  et al. 2010" for M15 is Ebrahimi's NGC 7078 -1.00 +- 0.04 (line 745). The two citations are swapped. In his code M15
  is -0.99 (global_var.py:16), see F4.
- So: for 47 Tuc we (-0.45, Ebrahimi) and Ying (-0.84, Paust) used different but both published global slopes;
  ours is the newer one, with the outer parallel fields; Baumgardt+23 gives alpha_Tot -0.65 +- 0.12 between them.
  Paust's global MFs are on average steeper than Ebrahimi's (Ebrahimi text lines 1156-1158; Baumgardt+23 paper.tex
  lines 569-572: Paust's "lower-mass limits are usually higher, causing their mass functions to be more strongly
  dominated by stars with masses m>0.4 Msun which have a steeper mass function slope").
- All other Table 5 entries (NGC 4147 SB17 +0.03; NGC 5053 -1.26, 5466 -1.14, 6362 -0.58, 6809 -0.83, 7099 -0.80 from
  Ebrahimi) are exact copies of the cited tables (verified, info).
- Impact: a citation error in his paper; for the ages, only the 47 Tuc difference (-0.45 vs -0.84) matters; its effect
  is estimated in section 5.
- Ying 2025 Table 5 and its note, verbatim (`A1_dl_ying2025/ying2025_layout.txt:327-340`): "NGC 7078 (M15) -1.00 ...
  NGC 104 (47 Tuc) -0.84 ... We use PDMF from Ebrahimi et al. (2020) for NGC 104, 5053, 5466, 6362, 6809, and 7099. We
  use PDMF from Sollima & Baumgardt (2017) for NGC 4147. We use PDMF from Paust et al. (2010) for NGC 7078." The paper
  labels the column "PDMF (alpha)" without stating the convention; his code (F4) uses dN/dm ~ m^alpha, consistent with
  the cited papers.
- Fix: cite Ebrahimi+20 for M15 and either Paust+10 (if -0.84 is kept) or Ebrahimi+20 with -0.45 for 47 Tuc.

### F3 (info, verified OK): sign convention and mass range of the papers
- All four papers use dN/dm ~ m^alpha with Salpeter = -2.35 (Ebrahimi line 995 via Kroupa -1.567; SB17 line 652-653;
  Paust p.txt:819-820 and Fig. 19 "N ~ M^alpha"; Baumgardt+23 N(m) ~ m^alpha, paper.tex line 104 "alpha=-2.35"). Same as
  both codes (section 3). No sign flip anywhere in the chain paper -> csv -> setup -> code.
- All are GLOBAL slopes over a range dominated by low-mass stars (Ebrahimi 0.2-0.8; SB17 > 0.2; Paust MSTO to
  0.2-0.35; Baumgardt alpha_Tot ~0.2 to ~0.8), not the local slope of 0.55-0.85 Msun stars in the central ACS field.
  See section 4.
- The only opposite-sign number in this literature is Paust's Fig. 2 compilation ("on a scale where Salpeter = 2.3 ...
  alpha = 2.2 for M15", p.txt:273-275: local, uncorrected, literature). Nobody used it.

## 3. Code conventions

### F4 (info, verified OK): both samplers draw dN/dm ~ m^alpha correctly; Ying's -0.99 for M15 avoids a division by zero
- Ours: `scmd_tb/m15_final_W14v7_1000/code/isochronetoolbox/scmd/ast.py:486-498`: masses sorted, `win` = isochrone points
  with F606W in [lo - pad, hi + pad], m_lo/m_hi = min/max mass of that contiguous index range; e = imf_slope + 1;
  m = (r (m_hi^e - m_lo^e) + m_lo^e)^(1/e), r uniform [0,1), and m = m_lo (m_hi/m_lo)^r for e = 0. This is the exact
  inverse CDF of p(m) ~ m^alpha on [m_lo, m_hi]. `pipeline.py:381` passes `s.imf_slope` unchanged.
- Ying: `Catherine/M15/simulateCMD/MakeTestCMD.f90:163-175` (identical md5 8d18f2ee... in all 8 cluster folders):
  m1 = maxmass^(IMFslope+1) - minmass^(IMFslope+1); m2 = minmass^(IMFslope+1); powmass = 1/(IMFslope+1);
  mass = (m1 xx + m2)^powmass, with minmass/maxmass from findFitPoints (SGB +/- deltaMag, 2.0 or 3.0 mag,
  runsCMD.py:11,13). Same formula, same convention; but no alpha = -1 branch: with -1.00 powmass = 1/0 and m1 = 0, so
  every mass would be 0^Inf/NaN. That is why his code uses -0.99 for M15 while his Table 5 says -1.00 (difference
  irrelevant: N(m<0.70)/N(m>=0.70) 1.289 vs 1.286 on 0.58-0.81).
- Test (`A2_scripts/check_sampling.py`, re-run 2026-12-10, 2e6 draws on 0.58-0.81 Msun, maximum-likelihood truncated
  power-law fit): input -2.35 -> -2.355 (both codes); -1.36 -> -1.363; -1.00 -> -0.994 (ours; Ying unusable);
  -0.99 -> -0.988/-0.989; -0.84 -> -0.844; -0.45 -> -0.444; +0.03 -> +0.026. Agreement to the 2e6-draw noise.
- Binary companions: both codes draw q uniform in [0.5, 1] for a fraction f of the primaries (ast.py:505-509,
  MakeTestCMD.f90:186-189); the primaries follow the PDMF; consistent. (Binary fractions are A1's area.)
- Impact: none; no sign or convention error in either code.

## 4. Which slope fits the fit stars? (mass range, mass segregation, what the data say)

### F5 (medium, verified): the published slopes are global 0.2-0.8 Msun slopes; the fit stars are 0.6-0.93 Msun in the central ACS field, where the right slope differs
- Mass range of the drawn stars (isochrone masses whose F606W is within the window +- pad, at each fit's bootstrap
  cell; `A2_scripts/slope_lf.csv`, columns m_lo, m_hi, m_faint, m_to): M15 DSEP4 0.620-0.793 (faint window edge 0.691,
  turnoff 0.770); 47 Tuc DSEP4 0.680-0.932 (0.746, 0.883); 47 Tuc W 0.648-0.915; NGC 4147 W 0.607-0.821 (0.697, 0.791);
  NGC 5053 W 0.624-0.830; NGC 5466 W 0.639-0.864; NGC 6362 W 0.621-0.866 (0.708, 0.829); M55 W 0.570-0.736 (0.645,
  0.715). The stars inside the KS window are 0.65-0.93 Msun; the main-sequence part spans only a factor 1.1-1.2 in mass.
- The literature slopes are global single power laws over 0.2-0.8 Msun (Ebrahimi, SB17; Paust ~0.2-0.35 to MSTO).
  Two effects pull the slope relevant here in opposite directions:
  (a) above 0.4 Msun the global MF is steeper than the 0.2-0.8 fit: Baumgardt+23 alpha_Med (m > 0.4) vs alpha_Tot:
      47 Tuc -1.33 vs -0.65, M15 -1.36 vs -0.97, NGC 5053 -2.03 vs -1.09, M30 -1.12 vs -0.76, NGC 6362 -0.69 vs -0.49,
      NGC 5466 -0.97 vs -0.86, M55 -0.86 vs -0.93, NGC 4147 -0.09 vs -0.05 (restab.tex lines 15-105);
  (b) mass segregation makes the MF in the central ACS field (inside ~1.7 arcmin) flatter than the global one, most
      for dense, dynamically old clusters (Ebrahimi section on radial alpha gradients, H_Ebrahimi.tex:1205-1240: the
      observed alpha changes by up to ~6 dex across radius in NGC 5286; denser GCs are "over-segregated" relative to
      the King-Michie models).
  Neither the global slope nor alpha_Med is the local central-field slope; the local slope has to come from the data.
- Test (data-driven local slope; `A2_scripts/slope_lf.py`, frozen code, the fit's setup, common random numbers, at
  each fit's bootstrap cell): likelihood of the observed main-sequence F606W luminosity function (>= 0.5 mag below the
  turnoff, inside the KS window, 0.1-mag bins, sCMD with 5 x n_target stars) vs alpha; and f_MS, the fraction of
  KS-window stars on that MS part; and the 2D KS (3 seeds) vs alpha at the same cell:

| fit | alpha used | MS-LF preferred alpha | alpha that matches f_MS | KS-minimising alpha at the cell (KS) | KS at alpha used |
|---|---|---|---|---|---|
| M15 DSEP4 | -1.00 | -2.80 +- 0.17 (at grid edge, unreliable: see F6) | -0.21 | -1.00 (0.0137 +- 0.0003); -0.75: 0.0139 | 0.0137 |
| 47 Tuc DSEP4 | -0.45 | -0.45 +- 0.17 | -0.18 | -0.50 (0.0094 +- 0.0009) | 0.0096 |
| 47 Tuc W | -0.45 | -0.22 +- 0.14 | -0.02 | -0.45 (0.0084 +- 0.0004) | 0.0084 |
| NGC 4147 W | +0.03 | +0.40 +- 0.59 | +0.98 | 0.00 (0.0169 +- 0.0034) | 0.0175 |
| NGC 5053 W | -1.26 | -0.45 +- 0.36 | -0.26 | -0.75 (0.0334 +- 0.0117, noise-dominated) | 0.0366 |
| NGC 5466 W | -1.14 | -0.35 +- 0.25 | -0.94 | -0.75 (0.0188 +- 0.0033) | 0.0195 |
| NGC 6362 W | -0.58 | -0.53 (lnL flat; no curvature) | see slope_lf.csv | see run_slope_lf2.log | |
| M55 W | -0.83 | -0.69 +- 0.26 | see slope_lf.csv | see run_slope_lf2.log | |

  (The KS-minimising alpha at the bootstrap cell is biased towards the alpha used, because age, mu and E were fitted
  with it; the MS-LF slope and f_MS are not fitted quantities.)
- Reading: for 47 Tuc the central-field data prefer a flat slope, -0.45 or flatter, and reject Ying's -0.84: the
  luminosity function at the best DSEP4 cell (`A2_scripts/lf_table_47Tuc_DSEP4.txt`, 0.25-mag bins, (obs-model)/sigma)
  in the three faintest MS bins (0.76-1.26 mag below the turnoff) is -3.2/-1.0/-0.1 for -0.45, -4.2/-3.5/-3.0 for
  -0.84 and -5.5/-6.0/-6.3 for -1.33. This is what mass segregation predicts for the dense 47 Tuc core. For the
  low-density clusters (NGC 5053, NGC 5466; half-mass relaxation times 10.3 and 8.6 Gyr, Ebrahimi table) the MS-LF
  preferences (-0.45 +- 0.36, -0.35 +- 0.25) are flatter than the used global slopes (-1.26, -1.14) by 2.2 and 3.2
  sigma respectively, but with only 1150-1830 MS stars the KS is insensitive (KS noise 0.003-0.012 per cell); for
  NGC 4147 +0.4 +- 0.6 agrees with +0.03; M55 -0.69 +- 0.26 agrees with -0.83.
- Impact: the slope used is right for 47 Tuc (ours), wrong-direction for Ying's 47 Tuc (-0.84 too steep for the
  central field); for the faint clusters the used global slopes are probably 0.5-0.9 too steep, but section 5 shows
  whether that moves the ages.
- Fix/test: take the slope from the fit field itself (fit alpha as a nuisance parameter, or measure the MS LF slope
  below the fit window, 1-3 mag under the turnoff, where it is not degenerate with age), or at least run the fit with
  the global slope and with alpha_Med/local slope as a systematic.

### F6 (low, verified; flag for the AST/data auditors): the M15 main-sequence luminosity function misfit is not a mass-function effect
- At the M15 DSEP4 bootstrap cell (run 10043, 13.2 Gyr, mu 15.44, E 0.054) the observed LF in 0.25-mag bins
  (`A2_scripts/lf_table_M15_DSEP4.txt`) is -5.2 and -8.2 sigma below the model at 0.43-0.93 mag under the turnoff
  (F606W 19.64-20.14) and +6.7 sigma above it in the faintest bin (20.39-20.64), for alpha = -1.0. Changing alpha to
  -2.0 or 0.0 leaves the two deficit bins at -4.9/-9.4 and -5.9/-7.6 sigma. The "preferred alpha -2.80" (F5 table) is
  driven by the last bin alone, sits at the edge of the tested alpha grid, and contradicts the f_MS-matching alpha
  (-0.21). An alpha-independent dip-and-excess just above the faint window edge points to completeness, the ridge
  cut or the photometry (the truncated M15.dat), not the PDMF. The SGB region also shows +2 to +4 sigma excesses.
- Impact: none from the PDMF; listed so the AST/selection auditors can check the faint-edge excess.

Additional slope_lf rows (2026-12-10, `A2_scripts/run_slope_lf2.log`): NGC 6362 W (run 10326, 11.6 Gyr, mu 14.69,
E 0.074): MS-LF lnL flat (best -0.53, no curvature), f_MS-matching alpha +0.45, KS minimum -0.25 (0.0170 +- 0.0033) vs
0.0179 at -0.58. M55 W (20441, 17.0, 13.80, 0.080): MS-LF -0.69 +- 0.26, f_MS-matching +0.58, KS minimum -0.50
(0.0146 +- 0.0023) vs 0.0150 at -0.83. M30 W (20814, 16.7, 14.60, 0.009): MS-LF -1.08 +- 0.40, f_MS-matching +0.57,
KS minimum -0.75 (0.0155 +- 0.0016) vs 0.0157 at -0.80. Masses drawn: M30 0.574-0.728 (turnoff 0.710).

### F7 (medium, verified; cause not established): at every best-fit cell the sCMD has too many main-sequence stars relative to turnoff/SGB/RGB stars
- f_MS = fraction of KS-window stars >= 0.5 mag below the turnoff; model from a 5 x n_target sCMD with the alpha used;
  z = (model - observed) / binomial sigma (x sqrt(1.2) for the model's own noise) (`A2_scripts/slope_lf.csv`):

| fit | n | f_MS observed | f_MS model | z | d f_MS / d alpha | alpha shift that matches f_MS |
|---|---|---|---|---|---|---|
| 47 Tuc DSEP4 | 47418 | 0.5220 | 0.5288 | +2.7 | -0.028 | +0.25 |
| 47 Tuc W | 47418 | 0.5416 | 0.5538 | +4.9 | -0.027 | +0.45 |
| M15 DSEP4 | 32085 | 0.5618 | 0.5750 | +4.4 | -0.017 | +0.8 |
| M30 W | 8441 | 0.5863 | 0.6053 | +3.2 | -0.014 | +1.4 |
| M55 W | 6206 | 0.5691 | 0.5946 | +3.7 | -0.018 | +1.4 |
| NGC 4147 W | 4203 | 0.5349 | 0.5544 | +2.3 | -0.023 | +0.85 |
| NGC 5053 W | 2014 | 0.5730 | 0.5955 | +1.9 | -0.023 | +1.0 |
| NGC 5466 W | 3215 | 0.5701 | 0.5751 | +0.5 | -0.022 | +0.2 |
| NGC 6362 W | 6300 | 0.5554 | 0.5783 | +3.3 | -0.024 | +0.95 |

- All nine are positive (sign test p = 0.002); seven exceed 2 sigma. A flatter local PDMF (mass segregation in the
  central field, F5) is the natural explanation, but the same excess could come from MS completeness in the ASTs, the
  ridge/fiducial cut removing more real than synthetic MS stars, blends, or evolved-phase lifetimes in the isochrones;
  this test cannot separate them. The 2D KS (95th percentile of the ECDF difference) partly absorbs it through age, mu
  and E; with 30,000-47,000 stars (M15, 47 Tuc) a 1-1.3 percentage-point count offset is comparable to the KS null
  (47 Tuc DSEP4 strict cut 0.0106, M15 0.0153).
- Impact: a count-ratio misfit that the age may be absorbing; quantified in section 5.
- Fix/test: (1) fit alpha as a free nuisance parameter per cluster (or a 3-value grid), (2) compare the observed and
  AST-predicted completeness on the faint MS, (3) refit with alpha = f_MS-matching value and compare ages.

### F8 (medium for real-data use; none for the published mock test): NGC 6791 uses -1.02, an M92 slope from a code comment
- Claim: all NGC 6791 pipelines draw masses with slope -1.02 (`scmd_noco_pipeline/scmd_grid_red_dist_chaboyer_g_err_3err_test_noco.py`
  lines 296, 837 and 1101 `quota_sample_stars(..., imf_slope=-1.02)`; sampler lines 1218-1221 is the same inverse-CDF
  dN/dm ~ m^alpha as ours; our frozen `pipeline.py:72` default `imf_slope: float = -1.02`). The number comes from the
  MakeTestCMD.f90 header (lines 7-11): "Paust et al. 2010 found -1.23 for M92 ... Figure 2 shows the HST ACS GC
  treasury program mass fuction. Taking points with 0.274 < M < 0.71 one finds a slope of -1.02, so let's use that
  value". It is a local slope of the metal-poor globular cluster M92 (Paust 2010 Table 3 gives M92 (NGC 6341) global -1.23 +- 0.08,
  p.txt:359), not anything measured for NGC 6791.
- Literature for NGC 6791 (Martinez-Medina, Gieles, Pichardo & Peimbert, arXiv:1709.01079v2, MNRAS 2018 (journal volume not re-checked); `A2_lit/ngc6791_mf/mb2017.txt`
  lines 597-603, 874-880): King et al. (2005) MF "is rather flat implying that the cluster has lost a large number of
  its low-mass stars"; "Assuming a Kroupa IMF, alpha0 = 1.3 in the mass range 0.1 < m/Msun < 0.5, while a linear fit
  to the data from King et al. (2005) returns the present-day slope alpha = 0.2" (their sign convention: Kroupa = +1.3,
  i.e. dN/dm ~ m^-0.2 in ours). So the measured PDMF is ~ -0.2, five times flatter than -1.02; for the fitted stars
  (Gaia G 16.25-18.0, near-turnoff masses ~1.0-1.15 Msun at 8 Gyr) nothing better is known.
- Impact: the published NGC 6791 numbers are a mock-recovery test (CONTEXT, already confirmed); if the mock
  (`NGC6791_referee_isochrones_sCMDs/chaboyer_DM13.280_EBV0.200_age8.3Gyr_001.csv`, columns BP_RP, Gmag only) was made
  with a different slope from the fit, the recovery includes a slope mismatch; its generator and slope are not on disk
  in that folder (not verified). For a real-data fit the slope would matter less than for the GCs because the G
  16.25-18.0 window spans a narrow mass range around the turnoff, but it should be a cluster-appropriate value
  (about -0.2) or a nuisance parameter.
- Fix: state the slope and its origin; for the real Gaia fit use the NGC 6791 value or test -1.02 vs -0.2.

### F9 (info, verified OK): every fit ran the same sampler, with the alpha = -1 branch
- `code/isochronetoolbox/scmd/ast.py` has md5 208ddb95 in all fit directories checked (m15_final_mc(_refined),
  m15_final_W14v7_1000(_refined), m15_final_yingiso(_refined), tuc_final_mc(_refined), tuc_final_W14v7_refined and all 14
  ying8_W14v7/fits/* folders) and contains the `abs(e) < 1e-9` log-uniform branch, so the M15 fits with
  imf_slope = -1.0 did not divide by zero. (The 2026-11-04 test `scmd_tb/literature/impact/impact_10785378.out` crashed
  with "ZeroDivisionError: float division by zero" at alpha = -1.0 in the older m15_grid_d4 code; that copy now has the
  branch too, md5 188a5ce6.)
- Earlier fixed-cell test (`scmd_tb/literature/impact/impact_m15_10785428.out`, 6 seeds, old m15_grid_d4 cells): KS at
  alpha -1.00 vs -0.45: run 10145 0.02243 vs 0.02284; 10286 0.02335 vs 0.02220; 10387 0.02603 vs 0.02180; 10392 0.01791
  vs 0.01732 (sd 0.0005-0.003). Differences <= 0.004, mostly within the seed scatter; it did not test ages.

## 5. Impact of the slope on the 2D-KS ages

Method (`A2_scripts/age_impact.py`, driver `run_age_impact2.sh`, log `run_age_impact2.log`, rows in `age_impact.csv`,
summary `age_impact_summary.py`): for each integer age, the 6 lowest-KS production cells (at most 2 per MC run; M15
and 47 Tuc: 4 cells, inside the prior box of the reported posterior) are re-drawn with the frozen code and setup for the
alpha used and two alternatives, with the production seed (crn_seed; reproduces the production KS to <= 9e-14 for
every fit, printed in the log) and an independent seed (crn_seed+7). Since the cells were chosen on the production seed at
the alpha used, only the independent seed is used for comparisons. Caveat: the cells were optimised (mu, E) for the
alpha used; an alternative alpha could prefer other cells, so its KS is an upper bound, and the age shifts below are
lower limits on the movement of the best-fit cell but fine for the landscape shape. The cells at one age share one
random stream, so the quoted s.e. across cells understates the seed noise.

### F10 (low, verified): for the six W-fitted ying8 clusters, a +-0.5 change in alpha barely moves the 2D-KS age landscape
Independent-seed mean KS of the 6 best cells per age (full table `A2_scripts/age_impact_summary_ying8.txt`), age of the
minimum (parabola through the lowest integer age and its neighbours; 17 Gyr = grid ceiling), and the paired-difference
trend with age over the ages within 0.01 of the minimum:

| fit | alpha used / alternatives | age of KS minimum (used; alt1; alt2) | d(KS_alt - KS_used)/d(age), 1e-3 per Gyr | KS change at the minimum | strict cut |
|---|---|---|---|---|---|
| NGC 4147 W | +0.03 / -0.47, +0.53 | 12.12; 12.16; 12.04 | -0.17 +- 0.20; +0.03 +- 0.17 | -0.0007; +0.0024 | 0.0314 |
| NGC 5053 W | -1.26 / -2.03 (B23 alpha_Med), -0.76 | 11.45; 11.43; 11.46 | -0.17 +- 0.20; -0.22 +- 0.27 | -0.0031; 0.0000 | 0.0450 |
| NGC 5466 W | -1.14 / -1.68 (SB17), -0.86 (B23 alpha_Tot) | 10.91; 10.60; 11.05 | +1.24 +- 0.37; -0.96 +- 0.37 | -0.0005; +0.0021 | 0.0356 |
| NGC 6362 W | -0.58 / -1.08, -0.08 | 13.16; 12.38; 13.08 | +0.46 +- 0.15; -0.05 +- 0.13 | -0.0003; +0.0046 | 0.0255 |
| M55 W | -0.83 / -1.33, -0.33 | 17.0 (ceiling); 16.49; 17.0 | -0.97 +- 0.24; +0.83 +- 0.18 | -0.0005 (16-17 Gyr); +0.0026 | 0.0260 |
| M30 W | -0.80 / -1.12 (B23 alpha_Med), -0.30 | 17.0 (ceiling); 16.39; 17.0 | +0.04 +- 0.15; +0.45 +- 0.14 | +0.0014; +0.0024 | 0.0228 |

- Every alternative changes the best-cell KS by <= 0.005, well below the strict-cut margins and comparable to the
  per-cell seed noise (sd 0.0035 per cell for NGC 4147; 0.003-0.012 at the best cells, section 4 table). The minimum
  moves by <= 0.8 Gyr (NGC 6362, steeper slope -> younger), typically 0.0-0.3 Gyr, against posterior sd of 0.8-1.7 Gyr.
  Steeper slopes tend to move the minimum younger (NGC 5466, NGC 6362, M55, M30), flatter ones leave it or move it older.
- The large discrepancies with Ying (M55 15.47 vs 12.22; M30 16.36 vs 12.57; NGC 4147 13.89 vs 12.48) are not mass-
  function effects: no tested alpha (alpha_Med, alpha_Tot, +-0.5) produces a minimum near 12 Gyr for M55 or M30; both
  stay at the 16-17 Gyr ceiling. The ying8 slopes are the same as Ying's, so the slope cannot explain any us-vs-Ying
  difference for these six clusters.
- Caveats: one independent seed; the cells were selected at the alpha used (the alternative alpha's best cells could
  sit at other mu/E, which would lower its KS and could move its minimum a little more); s.e. across cells understates
  the seed noise. A fit with alpha as a nuisance parameter would settle it.
- Fix/test: none needed for the ages at the present precision; carry a +-0.5 alpha systematic (<= ~0.5 Gyr).

### F11 (medium, verified on 4 cells/age x 2 seeds): the M15 DSEP4 strict posterior (Ying box, 14.21 +- 0.18 Gyr, 12 runs) depends on the slope
- Cells: the 4 lowest-KS production cells per age (max 2 per run) inside mu 15.3-15.6, E 0.08-0.1225; alphas -1.00
  (used = Ebrahimi global), -1.36 (Baumgardt+23 alpha_Med), -0.50 (towards the f_MS-matching -0.21 of F7); strict
  cut 0.01536 (null mean + 3 sigma, bootstrap_summary.json). From `A2_scripts/age_impact.csv` (label M15_DSEP4_yingbox):

| age | mean KS seed 7: -1.36 / -1.00 / -0.50 | min KS (both seeds): -1.36 / -1.00 / -0.50 | cells <= cut (seed 0+7 of 8): -1.36 / -1.00 / -0.50 |
|---|---|---|---|
| 12.0 | 0.0222 / 0.0212 / 0.0190 | 0.0187 / 0.0186 / 0.0180 | 0 / 0 / 0 |
| 12.5 | 0.0218 / 0.0185 / 0.0182 | 0.0203 / 0.0174 / 0.0159 | 0 / 0 / 0 |
| 13.0 | 0.0226 / 0.0213 / 0.0194 | 0.0202 / 0.0189 / 0.0183 | 0 / 0 / 0 |
| 13.5 | 0.0238 / 0.0236 / 0.0204 | 0.0215 / 0.0198 / 0.0182 | 0 / 0 / 0 |
| 14.0 | 0.0163 / 0.0155 / 0.0175 | 0.0138 / 0.0142 / 0.0164 | 3 / 4 / 0 |
| 14.5 | 0.0159 / 0.0163 / 0.0179 | 0.0156 / 0.0148 / 0.0175 | 0 / 1 / 0 |
| 15.0 | 0.0204 / 0.0204 / 0.0213 | 0.0198 / 0.0195 / 0.0201 | 0 / 0 / 0 |

- Paired trend: d(KS(-0.50) - KS(-1.00))/d(age) = +1.20 +- 0.43 x1e-3 per Gyr; for -1.36: -0.80 +- 0.23 x1e-3 per Gyr.
  A flatter slope favours younger ages: at -0.50 the 12-13.5 Gyr cells improve by 0.002-0.003 and the 14-14.5 Gyr cells
  worsen by 0.001-0.002, so no 14-Gyr cell of this set passes the strict cut and the best cell moves to 12.5 Gyr
  (0.0159, just above the cut). The steeper alpha_Med keeps 14-14.5 Gyr.
- The M15 strict posterior has only 12 runs with weight, all just under the cut; a 0.002 shift in KS, the size a
  plausible slope change produces, decides which ages survive. With the slope that matches the observed MS/evolved
  count ratio (F7) the M15 DSEP4 age would plausibly move from ~14.2 towards 12.5-14 Gyr (direction verified; size not
  measured beyond these cells). This is the one cluster where the slope may matter at the level of the us-vs-Ying gap
  (14.21 vs 13.39). (Ying himself used -0.99, the same as us, so the slope is not the cause of that gap.)
- Fix/test: rerun the M15 stage-3/refine KS for the full grid (or the top few thousand cells) with alpha = -0.5 and -0.2
  and recompute the strict posterior; better, make alpha a nuisance dimension.

### F12 (medium, verified on 4 cells/age x 2 seeds; extra seeds below): our 47 Tuc slope (-0.45) is the right one for our fit; with Ying's -0.84 no tested cell passes our strict cut and the minimum moves young
- Cells: 4 lowest-KS production cells per age (max 2 per run) in the D17 box (mu 13.15-13.45, E 0-0.05) of
  tuc_final_mc_refined; strict cut 0.01059 (null mean 0.00538 + 3 x 0.00174). From `A2_scripts/age_impact.csv`:

| age | mean KS seed 7: -0.45 / -0.84 / -1.33 | min KS (both seeds): -0.45 / -0.84 / -1.33 | cells <= cut (of 8): -0.45 / -0.84 / -1.33 |
|---|---|---|---|
| 10.5 | 0.0117 / 0.0133 / 0.0200 | 0.0109 / 0.0119 / 0.0173 | 0 / 0 / 0 |
| 11.0 | 0.0104 / 0.0139 / 0.0213 | 0.0097 / 0.0118 / 0.0177 | 6 / 0 / 0 |
| 11.5 | 0.0107 / 0.0150 / 0.0213 | 0.0095 / 0.0129 / 0.0193 | 5 / 0 / 0 |
| 12.0 | 0.0113 / 0.0153 / 0.0235 | 0.0097 / 0.0113 / 0.0164 | 5 / 0 / 0 |
| 12.5 | 0.0112 / 0.0146 / 0.0218 | 0.0096 / 0.0114 / 0.0172 | 5 / 0 / 0 |
| 13.0 | 0.0118 / 0.0160 / 0.0238 | 0.0100 / 0.0130 / 0.0184 | 4 / 0 / 0 |
| 13.5 | 0.0124 / 0.0171 / 0.0251 | 0.0106 / 0.0146 / 0.0212 | 1 / 0 / 0 |

- Ying's -0.84 raises the KS by 0.0016 (10.5 Gyr) to 0.0048 (13.5 Gyr), i.e. 1-3 null sigma, with a significant age
  trend (d(KS(-0.84) - KS(-0.45))/d(age) = +0.72 +- 0.24 x1e-3 per Gyr; for -1.33: +1.13 +- 0.30): a steeper slope
  favours younger ages, and its seed-7 minimum sits at the youngest age tested (10.5 Gyr), while the young cells already
  sit at the mu ceiling of the box (13.44-13.45). The cells were optimised for -0.45, so re-optimised -0.84 cells could
  do a little better, but a 0.002-0.005 deficit everywhere is unlikely to vanish.
- This agrees with the data-driven tests (F5: MS-LF slope -0.45 +- 0.17; f_MS-matching -0.18; the faint-MS bins at
  -3 to -4 sigma for -0.84). Our -0.45 (Ebrahimi global) is close to what the central field wants; Ying's -0.84 (Paust
  global, mis-cited as Ebrahimi) is too steep for the fit stars. Ying's own 47 Tuc fit (his isochrones, his KS) agreed
  with ours in age (11.76 vs 11.72), so in his pipeline the steeper slope did not produce a visibly younger age, but in
  ours it would bias young and empty the strict posterior.
- Fix: keep -0.45 (or fit alpha); if comparing with Ying's 47 Tuc result, note the slope difference.

- Extra seeds (crn_seed+13, +21; `A2_scripts/age_impact_seeds.py`, `run_tuc_seeds.sh`, `age_impact_seeds.csv`; the
  ValueError lines in run_tuc_seeds.log come from the printout after the csv was written, they are harmless): 4 cells x
  2 seeds per age, -0.45 vs -0.84: mean KS 10.0 Gyr 0.0162 vs 0.0176; 11.0 0.0111 vs 0.0148; 12.0 0.0122 vs 0.0165;
  13.0 0.0124 vs 0.0171; paired difference +0.0014 +- 0.0006, +0.0037 +- 0.0003, +0.0043 +- 0.0007, +0.0046 +- 0.0003;
  cells passing the strict cut 0/0, 3/0, 2/0, 0/0; trend +1.05 +- 0.25 x1e-3 per Gyr. Confirms F12 on independent seeds.

## 6. Summary

| # | severity | finding |
|---|---|---|
| F1 | info | gc_mass_functions.csv = Ebrahimi+2020 table exactly (32/32 rows), mislabelled as Sollima & Baumgardt 2017 |
| F2 | medium | Ying 2025 Table 5 swaps citations: 47 Tuc -0.84 is Paust+10 (Ebrahimi gives -0.45); M15 -1.00 is Ebrahimi (Paust has no M15); other entries exact |
| F3 | info | all papers, both codes and the setups use dN/dm ~ m^alpha, Salpeter -2.35: no sign error anywhere |
| F4 | info | our ast.py and Ying's MakeTestCMD.f90 use the same correct inverse CDF (verified by 2e6-draw ML fits); Ying's -0.99 for M15 avoids his 1/(alpha+1) singularity |
| F5 | medium | published slopes are global 0.2-0.8 Msun; fit stars are 0.6-0.93 Msun in the central field; data-driven local slopes are flatter than the global ones for 47 Tuc, NGC 5053, NGC 5466 |
| F6 | low | M15 MS LF misfit (-8 sigma dip, +6.7 sigma faint-edge excess) is alpha-independent: not a PDMF issue (flag for AST/selection) |
| F7 | medium | at all 9 best cells the sCMD over-produces MS relative to evolved stars (z +0.5 to +4.9); a flatter slope (+0.2 to +1.4) would match; cause not established |
| F8 | medium | NGC 6791 pipelines use -1.02, an M92 local slope from a MakeTestCMD comment; NGC 6791's measured PDMF is ~ -0.2 |
| F9 | info | all fits ran ast.py md5 208ddb95 with the alpha = -1 branch |
| F10 | low | ying8 clusters: +-0.5 in alpha moves the KS-minimum age <= 0.8 Gyr (mostly <= 0.3); cannot explain M55/M30/NGC 4147 gaps; same slopes as Ying |
| F11 | medium | M15 DSEP4 strict posterior (14.2 Gyr) is fragile: alpha -0.5 removes all passing 14-Gyr cells and favours ~12.5 Gyr |
| F12 | medium | 47 Tuc: our -0.45 is data-preferred; Ying's -0.84 raises KS 0.0014-0.0048 everywhere, no cell passes the strict cut, trend favours younger ages |

Bottom line: no glaring sign or convention error in either code or in our inputs. The values in our setups are correct
copies of published global slopes (Ebrahimi 2020 / SB17). Ying's paper mis-cites two slopes, and his 47 Tuc slope (Paust)
is too steep for the central-field fit stars. For the faint ying8 clusters the slope hardly moves the ages. For M15 and
47 Tuc (30,000-47,000 fit stars) the slope changes the KS by 1-3 null sigma and the strict posterior with it; the
systematic MS-count excess in every fit (F7) suggests a flatter local slope (or a completeness/selection effect) that the
ages may be absorbing. The recommended test is a fit with alpha as a nuisance parameter (or alpha in {global, f_MS-matched}).
END OF REPORT
