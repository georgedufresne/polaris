# A1 audit: binary fractions of every cluster fit

Auditor A1 (2026-12-10). Read-only audit; my own files are `audit/A1_*`. Findings are appended as they are established.
Earlier partial run (2026-12-09) left `A1_scripts/binary_impact.py`, `A1_scripts/check_milone_csv.py`,
`A1_impact_ngc4147.csv`, `A1_impact_ngc5053.csv`, `A1_pdf/m12.pdf` (Milone et al. 2012 arXiv PDF) and the NGC 6791 papers
in `A1_dl_ngc6791/`. Each is re-checked before use below.

## 1. What each fit uses (verified)

| cluster (NGC) | our setup.json `binary_fraction` (all variants) | our `imf_slope` | Ying code `sCMD_vars` (global_var.py) | Ying Table 5 | Milone+12 Table 2, WFC field, f(q>0.5) | Milone WFC f_TOT | Milone R_min |
|---|---|---|---|---|---|---|---|
| M15 (7078) | 0.017 (m15_final_mc[_refined], m15_final_W14v7_1000[_refined], m15_final_yingiso[_refined]) | -1.0 | 0.013 (pdmf -0.99) | 0.013 | **0.017 +- 0.003** | 0.034 | 0.83' |
| 47 Tuc (104) | 0.009 (tuc_final_mc[_refined], tuc_final_W14v7[_refined]) | -0.45 | 0.009 (only in 47Tuc copy) | 0.009 | 0.009 +- 0.003 | 0.018 | 0.83' |
| M30 (7099) | 0.012 (fits/M30, M30_refined) | -0.8 | 0.012 | 0.012 | 0.012 +- 0.003 | 0.024 | 0.00 |
| M55 (6809) | 0.04 (fits/M55, M55_refined) | -0.83 | 0.04 | 0.04 | 0.040 +- 0.003 | 0.080 | 0.00 |
| NGC 4147 | 0.029 (fits/NGC4147[_refined], NGC4147_yingiso[_refined]) | +0.03 | 0.029 | 0.029 | 0.029 +- 0.005 | 0.058 | 0.00 |
| NGC 5053 | 0.073 | -1.26 | 0.073 | 0.073 | 0.073 +- 0.005 | 0.146 | 0.00 |
| NGC 5466 | 0.066 | -1.14 | 0.066 | 0.066 | 0.066 +- 0.004 | 0.132 | 0.00 |
| NGC 6362 | 0.046 | -0.58 | no NGC6362 folder in Catherine/ (not checked in his code) | 0.046 | 0.046 +- 0.003 | 0.092 | 0.00 |
| NGC 6791 | 0.0 hard-coded (see section 6) | -1.02 | not in Ying 2025 | - | not in Milone+12 (open cluster) | - | - |

Sources: setup.json of every fit dir listed in CONTEXT.md (python json read, 2026-12-10);
`/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/<CL>/simulateCMD/global_var.py` lines 1-35 (M15 copy: M55 0.04 l.5, NGC3201 0.061 l.11,
M15 0.013 l.15, M30 0.012 l.20, NGC4147 0.029 l.24, NGC5053 0.073 l.29, NGC5466 0.066 l.33; 47 Tuc 0.009 added only in
`47Tuc/simulateCMD/global_var.py`). The 8 copies (47Tuc, M15, M30, M55, NGC3201, NGC4147, NGC5053, NGC5466) differ only by which
clusters they contain and by their `define_range` boxes; **every copy that contains a cluster gives it the same binary
fraction** (md5 differ, but `diff` shows no binary-fraction change). Milone values from the arXiv PDF (below).

## 2. Milone et al. 2012 (A&A 540, A16; arXiv:1111.0552v1, only version on arXiv) — definitions and entries

Copy read: `audit/A1_pdf/m12.pdf` (arXiv PDF), text `A1_pdf/m12.txt` (pdftotext -layout). The A&A site blocks scripted
downloads (`A1_dl_aanda/doi.html` is a captcha page), so the journal version was not compared; arXiv has no v2.

Definitions (quotes, m12.txt):
- l.~560-575: "we estimated the fractions of high q binary stars in the F814W magnitude interval ranging from 0.75
  (mF814W,bright) to 3.75 (mF814W,faint) magnitudes below the MSTO" (NGC 6388/6441: 0.75-2.25).
- Eq. 1: f(q>0.5) = (N_REAL^B - N_FIELD^B)/(N_REAL^A - N_FIELD^A) - N_ART^B/N_ART^A, completeness-corrected counts.
  Region A = all MS stars (singles + MS-MS binaries of any q) with primary in the magnitude interval; region B = binaries
  with q > 0.5. The AS term removes chance blends; field stars removed by proper motions or Girardi models.
  So f(q>0.5) = (number of systems with q > 0.5) / (number of all MS systems), **net of blends and field**.
- "column 6 ... our best-estimate of the total binary fraction (i. e. the fraction of binaries in the whole range 0 < q < 1)";
  Sect. 5.2: assuming flat f(q) also below 0.5, "f_bin^TOT = 2.0 f_bin^q>0.5" (Fisher: 1.504x; random pairing: 4.167x).
- R_MIN: "for some GCs that have poor photometry in their central regions, we have measured the fraction of binaries
  only outside a minimum radius (R_MIN)"; the "WFC field" row covers r > R_MIN only.
- Radial samples: rC = r < r_c; rC-HM = r_c..r_hm; roHM = r > r_hm (Harris 1996 radii).
- Sect. 5.4 (l.~1455-1520): "we find no evidence for a significant trend in the fraction of binaries with magnitude
  (which is a proxy for primary mass)"; Fig. 32/33 "nearly flat in the analyzed magnitude range".
- Sect. 5.5 / Conclusions: "Binary stars are significantly more centrally concentrated than single MS stars";
  "the binary fraction typically decreases by a factor of ~2 at two core radii with respect to the core binary fraction.
  ... In the cluster envelope, the binary-fraction trend with radius tends to flatten."
- Abstract/Sect. 5.1: "The distribution of the mass ratio is generally flat (for mass-ratio parameter q>0.5)."

Table 2 entries for our clusters (m12.txt lines 1169-1394; columns f(q>0.5), f(q>0.6), f(q>0.7), f_TOT):

| cluster | r_c sample | r_c-r_hm | r > r_hm | WFC field (R_min) |
|---|---|---|---|---|
| NGC 104 (47 Tuc) | — | 0.009+-0.003, 0.007, 0.005, 0.018 | — | 0.009+-0.003, 0.007, 0.005, 0.018 (0.83') |
| NGC 4147 | 0.131+-0.047, 0.103, 0.044, 0.262 | 0.017+-0.011, 0.041, 0.036, 0.034 | 0.019+-0.006, 0.019, 0.012, 0.038 | 0.029+-0.005, 0.027, 0.020, 0.058 (0.00) |
| NGC 5053 | 0.072+-0.005, 0.058, 0.038, 0.144 | 0.093+-0.020, 0.072, 0.050, 0.186 | — | 0.073+-0.005, 0.059, 0.039, 0.146 (0.00) |
| NGC 5466 | 0.071+-0.004, 0.058, 0.041, 0.142 | 0.055+-0.008, 0.049, 0.029, 0.110 | 0.016+-0.035, 0.022, 0.009, 0.032 | 0.066+-0.004, 0.055, 0.038, 0.132 (0.00) |
| NGC 6362 | 0.060+-0.004, 0.044, 0.034, 0.120 | 0.021+-0.005, 0.020, 0.016, 0.042 | 0.032+-0.037, 0.023, 0.043, 0.064 | 0.046+-0.003, 0.037, 0.029, 0.092 (0.00) |
| NGC 6809 (M55) | 0.040+-0.003, 0.031, 0.023, 0.080 | — | — | 0.040+-0.003, 0.031, 0.023, 0.080 (0.00) |
| NGC 7078 (M15) | — | 0.010+-0.005, 0.012, 0.009, 0.020 | 0.018+-0.003, 0.014, 0.007, 0.036 | 0.017+-0.003, 0.014, 0.007, 0.034 (0.83') |
| NGC 7089 (M2) | — | 0.032+-0.006, 0.018, 0.009, 0.064 | 0.011+-0.003, 0.009, 0.005, 0.022 | **0.013**+-0.003, 0.009, 0.005, 0.026 (0.83') |
| NGC 7099 (M30) | 0.035+-0.015, 0.033, 0.010, 0.070 | 0.012+-0.003, 0.010, 0.008, 0.024 | 0.013+-0.003, 0.009, 0.007, 0.026 | 0.012+-0.003, 0.010, 0.008, 0.024 (0.00) |

### Finding 2.1 (info, high confidence): our literature csv is a faithful copy of Milone Table 2
`A1_scripts/check_milone_csv.py A1_pdf/m12.txt scmd_tb/literature/milone2012_binary_fractions.csv` (re-run 2026-12-10):
224 rows compared, **0 mismatches** in R_min, f(q>0.5), f(q>0.6), f(q>0.7), f_TOT and all errors. The csv lacks 3 clusters
(PALOMAR 12, TERZAN 7, TERZAN 8: page-break rows the parser missed); none is ours. f_TOT = 2 f(q>0.5) in every row (as the
paper defines). Effect: none. Fix: optional, add the 3 missing clusters.

### Finding 2.2 (info, high confidence): seven of eight GC fits use Milone's whole-field f(q>0.5), as they should
47 Tuc 0.009, M30 0.012, M55 0.040, NGC 4147 0.029, NGC 5053 0.073, NGC 5466 0.066, NGC 6362 0.046 in our setups =
Milone Table 2 "WFC field" q>0.5 column = Ying's Table 5 = his global_var.py. M15 uses 0.017 = Milone NGC 7078 WFC q>0.5.

### Finding 2.3 (low severity for us; documents an error in Ying 2025, high confidence): Ying's M15 0.013 is M2's (NGC 7089) value
No NGC 7078 entry in Table 2 equals 0.013 (q>0.5: 0.010 / 0.018 / 0.017; q>0.6: 0.012 / 0.014 / 0.014). The row printed
directly below NGC 7078 is NGC 7089 (M2), whose "WFC field" f(q>0.5) is **0.013+-0.003** (m12.txt l.1390). Ying's Table 5
and every global_var.py copy (`Catherine/M15/simulateCMD/global_var.py:15`) therefore carry M2's binary fraction for M15:
a one-row slip (cf. memory note: Martin's M15 ZPCR fit-star files are also M2 stars). Our 0.017 is the correct M15 value.
Effect on Ying's M15 age: 0.013 vs 0.017 is +-1.3 sigma of Milone's error and (section 5 below) far below the KS noise; it
does not explain the M15 age gap. Effect on our fits: none (we use 0.017). Fix: cite 0.017 for M15 and note the slip
when comparing with Ying; in a Ying-replica comparison either value is acceptable.

## 3. Is Milone's whole-field f(q>0.5) the quantity our sCMD needs?

Our generator (`m15_final_W14v7_1000/code/isochronetoolbox/scmd/ast.py:507-511`, `make_scmd_ast.draw`): every drawn
primary (power-law mass between the lowest and highest isochrone mass with F606W in the window +- pad) becomes a binary
with probability `binary_fraction`; m2 = (0.5 + 0.5 U) m1 (q uniform on [0.5, 1]); fluxes added in F606W and F814W
before the AST errors (which carry chance blends). No q < 0.5 binaries. The parameter reaches it unchanged from
setup.json (`pipeline.py:381`).

Ying's generator (`Catherine/<CL>/simulateCMD/MakeTestCMD.f90:184-208`, identical in all 7 cluster copies): the same
algorithm (`if(xx <= binaryfraction)`, `secondarymass = (0.5 + 0.5*xx)*mass(i)`, fluxes added in V and I), comment
l.12-15 "Milone et al. 2012 characterize the photometric binary fraction with q> 0.5 ... code assumes a flat binary
ratio betwen q= 0.5 to 1.0"; the value is passed on the command line by `runsCMD.py:11-13` from `sCMD_vars`. His paper
(Sect. 3 steps 3-4) says the same. **Our and Ying's definitions are identical.**

### Finding 3.1 (info, high confidence): definition matches
In Milone's Eq. 1 f(q>0.5) = N(q>0.5 systems) / N(all MS systems), net of field stars and chance blends, and the
q-distribution above 0.5 is "generally flat". Our code makes a fraction `binary_fraction` of all systems q>0.5 binaries
with flat q, and adds blends through the AST errors. So `binary_fraction` = Milone's f(q>0.5) is the right mapping,
**not** f_TOT (= 2 f(q>0.5), which would double the visible binaries because our code puts every binary at q >= 0.5).
The missing q < 0.5 binaries (another ~f(q>0.5) under flat q) brighten an MS star by < ~0.05 mag in V (L2/L1 < ~0.04),
well inside the AST errors near the turnoff: negligible. Using f_TOT would be wrong (see the NGC 5053/4147 tests in
section 5: KS rises with 2x fbin).

### Finding 3.2 (info, medium confidence): magnitude range — no correction needed
Milone measured binaries with primaries 0.75-3.75 F814W mag below the MSTO; our fit window is F606W SGB +- 2 (MS part
reaches only ~1.5 mag below the turnoff; SGB and lower RGB above it). Milone Sect. 5.4: "no evidence for a significant
trend in the fraction of binaries with magnitude" (three bins 0.75-1.75, 1.75-2.75, 2.75-3.75). Extending the same
fraction to the turnoff/SGB is the natural assumption; binaries with evolved primaries barely move in the CMD anyway
(secondary much fainter). No magnitude dependence should be added.

### Finding 3.3 (low, medium confidence): M15 and 47 Tuc fit stars extend inside Milone's R_min, where the binary fraction is unmeasured
`A1_scripts/fit_star_radii.py` (centre = `ast.centre()` of the raw catalogue as the fit code computes it; fit stars
approximated by raw stars with F606W in SGB +- 2 within `ridge_width` 0.15 of the fiducial; 0.05"/px):

| cluster | n (approx. fit stars) | r median (') | r 10-90 % (') | fraction at r < R_min | Harris r_c / r_h (') | Milone R_min |
|---|---|---|---|---|---|---|
| M15 | 32713 | 0.64 | 0.19-1.52 | **0.635** | 0.14 / 1.00 | 0.83' |
| 47 Tuc | 47912 | 0.92 | 0.30-1.74 | **0.445** | 0.36 / 3.17 | 0.83' |
| M30 | 8524 | 0.69 | 0.16-1.62 | - | 0.06 / 1.03 | 0 |
| M55 | 6267 | 1.25 | 0.49-1.89 | - | 1.80 / 2.83 | 0 |
| NGC 4147 | 4227 | 0.46 | 0.11-1.32 | - | 0.09 / 0.48 | 0 |
| NGC 5053 | 2025 | 1.25 | 0.50-1.88 | - | 2.08 / 2.61 | 0 |
| NGC 5466 | 3246 | 1.23 | 0.48-1.89 | - | 1.43 / 2.30 | 0 |
| NGC 6362 | 6363 | 1.21 | 0.48-1.85 | - | 1.13 / 2.05 | 0 |

(Harris 2010 radii from `audit/A1_dl_harris/mwgc.dat`.) For the six ying8 clusters Milone used the whole ACS field
(R_min = 0), the same catalogue and stars as our fits, so his WFC value is exactly the matching quantity. For M15 (64 %)
and 47 Tuc (45 %) most of our fit stars lie inside 0.83', where Milone could not separate binaries; his WFC value refers
to r > 0.83' only. Because binaries are centrally concentrated (Milone Sect. 5.5: x~2 from the core to 2 r_c, flat
beyond), the true q>0.5 fraction of our M15/47 Tuc samples is probably somewhat higher than 0.017/0.009 — plausibly up to
~2x (M15 0.017-0.034; 47 Tuc 0.009-0.018); it cannot be read from Milone. For M15 the annulus just outside R_min
(0.83'-1.0', the "rC-HM" row) gives 0.010+-0.005, lower not higher, so the direction is uncertain.
Effect on ages: tested in section 5 (47 Tuc 0.009 vs 0.020: KS change <= 0.0004, below the noise; M15 0 to 0.05 below).
Fix/test: keep the WFC value as the baseline and treat x2 as the systematic range; a radius-dependent fraction is not
warranted by the data available.

## 4. Ying's Fortran (verified)
`Catherine/<CL>/simulateCMD/MakeTestCMD.f90` is byte-identical for 47Tuc, M15, M30, M55, NGC4147, NGC5053, NGC5466
(`diff -q`). Binary block l.184-208: `call random_number(xx); if(xx <= binaryfraction)` -> `secondarymass =(0.5 + 0.5*xx
)*mass(i)`, V and I of the secondary interpolated on the isochrone (`lininterp(isomass(1:indxmax),...)`), fluxes summed;
then completeness and AST errors (l.210 ff.). The binary fraction comes from the command line (l.80 `read(cbinfrac,*)
binaryfraction`), set by `runsCMD.py:11-13` from `global_var.sCMD_vars`. Same definition as ours (f of all systems, q flat
0.5-1). One difference of no consequence: he draws 4,000,000 points per isochrone, we draw as many sCMD stars as observed
(two-sample KS); the binary fraction is a per-star probability in both.

### Finding 4.1 (info, high confidence): Ying applies binaries exactly as we do; only his M15 value differs (Finding 2.3).

## 5. Impact of the binary fraction on the 2D KS (and on ages)

Tool: `audit/A1_scripts/binary_impact.py` (written by the first A1 attempt; re-checked). It loads a fit's frozen code and
setup.json, changes only `binary_fraction`, and recomputes the 2D KS at fixed (run, age, mu, E) cells for seeds
crn_seed + k (k = 0 = the production draw). I changed it only to read small (non-W) isochrone files whole (block reader
for files > 60 MB). **Validation: the k = 0, f = production rows reproduce the fit's KS to all digits** for all 9 cells
checked (NGC 4147: 0.01669668, 0.01490336, 0.01748134, 0.01840998, 0.01264982; NGC 5053: 0.03463147, 0.03801706,
0.03402219, 0.02755123; M15 10379: 0.014140 = combined_2d_ks_results.csv). Cells = best cells of the refined fits at
several ages. Mean +- sd over seeds (seed sd ~ the grid KS noise per cell).

### NGC 4147 (W fit; production f = 0.029; 20 seeds; `A1_impact_ngc4147.csv`)
| run | age | mu | E | f=0 | f=0.029 | f=0.058 (=f_TOT) | f=0.131 (core) |
|---|---|---|---|---|---|---|---|
| 10742 | 12.1 | 16.41 | 0.002 | 0.0193+-0.0028 | 0.0193+-0.0031 | 0.0219+-0.0048 | 0.0417+-0.0058 |
| 10136 | 11.4 | 16.49 | 0.005 | 0.0219+-0.0032 | 0.0206+-0.0031 | 0.0228+-0.0049 | 0.0415+-0.0057 |
| 10107 | 12.7 | 16.38 | 0.004 | 0.0238+-0.0033 | 0.0235+-0.0036 | 0.0275+-0.0043 | 0.0478+-0.0061 |
| 10699 | 15.1 | 16.25 | 0.000 | 0.0256+-0.0046 | 0.0241+-0.0044 | 0.0250+-0.0032 | 0.0428+-0.0057 |
| 10519 | 16.1 | 16.31 | 0.000 | 0.0265+-0.0040 | 0.0239+-0.0038 | 0.0242+-0.0038 | 0.0419+-0.0059 |

### NGC 5053 (W fit; production f = 0.073; 20 seeds; `A1_impact_ngc5053.csv`)
| run | age | mu | E | f=0 | f=0.073 | f=0.146 (=f_TOT) | f=0.30 |
|---|---|---|---|---|---|---|---|
| 11222 | 11.3 | 16.31 | 0.005 | 0.0412+-0.0060 | 0.0330+-0.0065 | 0.0456+-0.0117 | 0.0931+-0.0097 |
| 10521 | 12.6 | 16.24 | 0.004 | 0.0444+-0.0054 | 0.0354+-0.0044 | 0.0461+-0.0106 | 0.0936+-0.0118 |
| 10350 | 15.2 | 16.16 | 0.000 | 0.0475+-0.0057 | 0.0348+-0.0032 | 0.0391+-0.0102 | 0.0840+-0.0112 |
| 10966 | 16.3 | 16.14 | 0.000 | 0.0464+-0.0054 | 0.0343+-0.0036 | 0.0427+-0.0089 | 0.0899+-0.0113 |

### Finding 5.1 (info, high confidence): the data themselves select Milone's f(q>0.5), not 0 and not f_TOT
For NGC 5053 every cell's mean KS is lowest at Milone's f(q>0.5) = 0.073 (0.033-0.035), 0.008-0.013 higher at f = 0 and
0.004-0.013 higher at f_TOT = 0.146; f = 0.30 is ruled out (0.084-0.094). For NGC 4147 f = 0 and 0.029 are equivalent for
the young cells and 0.029 is best for the old cells; 0.058 is worse for the young cells; the core value 0.131 is ruled
out (+0.018-0.024). This independently confirms that the mapping binary_fraction = f(q>0.5, WFC field) is right and
that f_TOT (or the core value) must not be used.

### Finding 5.2 (medium, medium confidence): the binary fraction is partly degenerate with age — more binaries favour older cells
NGC 4147: going from f = 0 to 0.058, the young cells (11.4-12.7 Gyr) worsen by +0.001 to +0.004 while the old cells
(15.1-16.1 Gyr) improve or stay (-0.0006 to -0.0023). NGC 5053: at f_TOT the 15.2 Gyr cell (0.0391) beats the 11.3-12.6 Gyr
cells (0.046) by 0.007, while at the production 0.073 they are equal within 0.002. M15 (below) shows the same sign. Within
Milone's +-1 sigma (NGC 4147 +-0.005, NGC 5053 +-0.005) the effect is << the per-cell seed noise (0.003-0.006), so the
production ages are not biased by the adopted value; it matters only if the true fraction of the fit sample differs by
~x2 (M15/47 Tuc inside R_min, Finding 3.3).

### M15 (DSEP4 MC-on fit `m15_final_mc_refined`; production f = 0.017; Ying 0.013; `A1_impact_m15_d4.csv` 10 seeds, `A1_impact_m15_d4_b.csv` 8 seeds)
Strict cut of this fit: null mean + 3 sigma = 0.01536 (`m15_final_mc_refined/bootstrap_summary.json`).
| run | age | mu | E | f=0 | f=0.013 | f=0.017 | f=0.034 | f=0.05 |
|---|---|---|---|---|---|---|---|---|
| 10379 | 14.4 | 15.55 | 0.094 | 0.0172+-0.0007 | 0.0157+-0.0010 | 0.0153+-0.0009 | 0.0151+-0.0006 | 0.0172+-0.0021 |
| 10386 | 12.6 | 15.48 | 0.080 | 0.0207+-0.0015 | - | 0.0204+-0.0018 | 0.0216+-0.0020 | - |
| 10499 | 12.2 | 15.50 | 0.081 | 0.0184+-0.0008 | 0.0194+-0.0019 | 0.0204+-0.0021 | 0.0236+-0.0024 | 0.0274+-0.0027 |
| 10483 | 11.4 | 15.60 | 0.096 | 0.0204+-0.0008 | - | 0.0215+-0.0015 | 0.0242+-0.0022 | - |
(seed 0 at 0.017 reproduces the fit: 0.01414, 0.01856, 0.01731, 0.01884.)

### M55 (W fit; production f = 0.04 = Milone NGC 6809; 10 seeds; `A1_impact_m55.csv`)
| run | age | mu | E | f=0 | f=0.02 | f=0.04 | f=0.08 (=f_TOT) |
|---|---|---|---|---|---|---|---|
| 20441 | 17.0 | 13.80 | 0.080 | 0.0188+-0.0029 | 0.0157+-0.0019 | 0.0145+-0.0011 | 0.0204+-0.0027 |
| 20757 | 13.4 | 13.90 | 0.081 | 0.0221+-0.0015 | 0.0223+-0.0021 | 0.0251+-0.0042 | 0.0334+-0.0036 |
| 20809 | 11.5 | 14.01 | 0.082 | 0.0216+-0.0030 | 0.0212+-0.0028 | 0.0238+-0.0040 | 0.0333+-0.0054 |
(seed 0 at 0.04 for 20441 = 0.01406 = the fit's best KS.)

### M30 (W fit; production f = 0.012 = Milone NGC 7099; 10 seeds; `A1_impact_m30.csv`)
| run | age | mu | E | f=0 | f=0.012 | f=0.024 (=f_TOT) | f=0.05 |
|---|---|---|---|---|---|---|---|
| 20814 | 16.7 | 14.60 | 0.009 | 0.0158+-0.0011 | 0.0170+-0.0026 | 0.0176+-0.0023 | 0.0249+-0.0023 |
| 21289 | 14.2 | 14.64 | 0.000 | 0.0236+-0.0026 | 0.0255+-0.0040 | 0.0265+-0.0037 | 0.0311+-0.0042 |
| 20012 | 11.8 | 14.81 | 0.002 | 0.0245+-0.0026 | 0.0257+-0.0032 | 0.0275+-0.0034 | 0.0325+-0.0039 |
(seed 0 at 0.012 for 20814 = 0.01575 = the fit's best KS.)

### Finding 5.3 (info, high confidence): the binary fraction does not cause the M15, M55 or M30 age offsets from Ying
- M15: over the plausible range 0.013-0.034 the 14.4 Gyr cell stays best (0.0151-0.0157) and the 11.4-12.6 Gyr cells stay
  0.004-0.009 worse, above the strict cut 0.0154. Ying's 0.013 (M2's value) instead of 0.017 changes the 12.2 Gyr cell by
  -0.001 and the 14.4 Gyr cell by +0.0004 — far too little to turn 14.2 Gyr into 13.4 Gyr. Only f = 0 (unphysical) brings
  the young cells within ~0.001-0.003 of the old one.
- M55: the 17 Gyr corner cell wins at every f in 0-0.08 (f = 0: 0.0188 vs 0.0216-0.0221). Binaries strengthen the old
  preference (gap 0.003 at f = 0, 0.009 at 0.04), but removing them does not move the fit to Ying's 12.2 Gyr.
- M30: KS rises monotonically with f for all three cells (the data prefer f ~ 0, i.e. at most Milone's 0.012), and the
  16.7 Gyr cell wins at every f (gap 0.008-0.009). The M30 age is not binary-driven.
- Sign of the degeneracy is the same in all five clusters tested: more binaries favour older cells (Finding 5.2).

## 6. NGC 6791

### Finding 6.1 (high for any real-data NGC 6791 fit; info for the present mock-recovery numbers; high confidence): the NGC 6791 pipelines contain no binaries at all — the `binary_fraction` line is dead code
- `scmd_noco_pipeline/scmd_grid_red_dist_chaboyer_g_err_3err_test_noco.py:330-345` (and the same lines 330-333 in
  `scmd_W14_pipeline/`, `scmd_W14feh_pipeline/`, `scmd_emul_pipeline/..._emul.py`): `# Apply binary stars with 2% fraction.`
  / `binary_fraction = 0.0` inside `simulate_stars()`. The comment is stale (says 2 %, code says 0).
- More important: `simulate_stars()` is never called (`grep -c 'simulate_stars('` = 1 in each file, the def itself). The
  pipeline draws stars with `quota_sample_stars()` (noco l.837 call, l.1101 def), which samples primaries in the mass range
  of G 16.25-18.0 and applies completeness, with **no binary step**. Setting binary_fraction to anything would change
  nothing. Our frozen re-implementation says the same (`isochronetoolbox/scmd/model.py:10-13`: "simulate_stars and its
  zero binary fraction ... never ran in the pipeline").
- The referee mock that all NGC 6791 pipelines currently fit (CONTEXT.md, already confirmed) was made by
  `/dartfs-hpc/rc/home/8/f007058/scmd_grid_red_dist_chaboyer_g_err_3err_test_for_referee.py` with the same structure
  (l.375-376 dead `binary_fraction = 0.0` in simulate_stars; mocks drawn with `quota_sample_stars`, l.882/950): **the mock
  has no binaries either**. So the present NGC 6791 numbers (8.50 / 8.53 / 8.39 Gyr) are a self-consistent mock recovery
  as far as binaries go: the zero binary fraction does not bias them.
- Literature: Chi et al. 2026 (ApJ 1003, 180; `A1_dl_ngc6791/chi2026.txt` abstract l.33-35, Eq. 5 l.715-721): Gaia DR3,
  17.4 < G < 18.8, "high-q companion fraction of 54.3% +- 2.8% for systems with q >~ 0.5" (photometric, ΔG > 0.15 mag above
  the ridge, includes ~1.5 % triples, not deconvolved; q-distribution rising to q ~ 0.8-1, not flat); they cite Bedin et
  al. 2008 (HST) for "a binary fraction of ~30%" (l.125-126). Dufresne et al. 2026 (`dufresne2026.txt` l.416-418)
  adopted "fb = 0.25 (L. R. Bedin et al. 2008)" only as a robustness test. I did not find an MS binary fraction in Bedin et
  al. 2008a (arXiv:0801.1346, white-dwarf paper; on disk) — the ~0.3 figure is from Bedin et al. 2008b (WD binaries,
  ApJL 679, L29), not checked here. Either way the q > 0.5 fraction of NGC 6791 is 0.25-0.54, i.e. 5-50x the GC values.
- Toy test (`A1_scripts/ngc6791_binary_toy.py`, output `A1_ngc6791_binary_toy.txt`): MIST referee mock
  (`mist_DM13.350_EBV0.200_age8.3Gyr_001.csv`, 1178 stars, 0 binaries) as "observed"; models from the same MIST isochrone
  (UBVRIplus BCs [Fe/H] = +0.25, referee-script extinction, IMF -1.02, a fitted zero-point offset d(BP-RP) = -0.050,
  dG = +0.13 and Gaussian errors sigma(BP-RP) = 0.02 tuned at f = 0), binaries with q uniform 0.5-1, the GC code's ks_2d;
  12 seeds per f:

  | f_bin | 0 | 0.02 | 0.10 | 0.25 | 0.35 | 0.543 |
  |---|---|---|---|---|---|---|
  | 2D KS (mean +- sd) | 0.0275+-0.0040 | 0.0296+-0.0053 | 0.0385+-0.0062 | 0.0832+-0.0130 | 0.1164+-0.0090 | 0.1785+-0.0082 |

  With the same (no-binary) data, a binary fraction of 0.25 raises the KS by +0.056 (~14 sd; the pipeline's strict cut is
  0.0468). By symmetry, fitting the **real** Gaia CMD (25-54 % binaries) with binary-free models would inflate every
  cell's KS by a comparable amount and push the fit towards cells whose turnoff/subgiant mimic the binary sequence. This
  is a toy (Gaussian errors, no AST/scatter model, fitted zero point), but it contradicts Dufresne et al. 2026's statement
  that fb = 0.25 "shifts the median 2D KS statistic by ≈ 1 × 10^-3" (their test is not on disk to check; it may have
  added binaries to both the mock and the models, or used a selection that removes binaries).
- Effect on ages: none for the mock-recovery numbers; potentially large (sign: binaries favour older cells in every GC we
  tested) for a real-data NGC 6791 fit.
- Fix/test: before fitting the real Gaia file, add a binary step to `quota_sample_stars` (q uniform or Chi's q-distribution,
  f(q>0.5) ~ 0.3-0.5 with the observed-sample definition) and repeat the mock test with a binary mock; fix the stale
  "2%" comment; re-check the Dufresne et al. robustness statement.

## 7. 47 Tuc and the earlier impact tests

### 47 Tuc (DSEP4 MC-on fit `tuc_final_mc_refined`; production f = 0.009; strict cut 0.01059; 6 seeds; `A1_impact_tuc_d4.csv`)
| run | age | mu | E | f=0 | f=0.009 | f=0.018 (=f_TOT, or 2x for r < R_min) | f=0.036 |
|---|---|---|---|---|---|---|---|
| 10105 | 12.3 | 13.35 | 0.010 | 0.0101+-0.0006 | 0.0096+-0.0003 | 0.0096+-0.0006 | 0.0118+-0.0017 |
| 10567 | 10.8 | 13.45 | 0.034 | 0.0113+-0.0009 | 0.0100+-0.0005 | 0.0100+-0.0008 | 0.0116+-0.0014 |
(seed 0 at 0.009 for 10105 = 0.00915 = the fit's best KS.)

Earlier tests on disk (`scmd_tb/literature/impact/`, Slurm 2026-11-04, older grids `tuc_grid_d4`/`m15_grid_d4`, 6 seeds,
seeds 31000+k): `tuc_impact.csv` f 0.009 vs 0.020 at three 12.4-12.6 Gyr cells: mean KS changes -0.0003 to +0.0004 (seed sd
0.0003-0.0007); `m15_impact.csv` f 0.017 vs 0.020 at four 13.3-14.4 Gyr cells: changes <= 0.0007 (sd 0.0005-0.0029). (The
first M15 job, `impact_10785378.out`, crashed with ZeroDivisionError at alpha = -1.0 in the old code — the alpha = -1
branch was later added, `ast.py:502-503` of the frozen code; the rerun `impact_m15_10785428.out` is complete.) Consistent with the new tests.

### Finding 7.1 (info, high confidence): 47 Tuc age is insensitive to the binary fraction in its plausible range
0.009 and 0.018 give identical KS at both cells (12.3 and 10.8 Gyr) and the same ranking; f = 0 and 0.036 are both worse
by 0.001-0.002 at both cells. The 47 Tuc result (11.72 +- 0.66, Ying 11.76) does not depend on the binary fraction or on
the unmeasured inner region (Finding 3.3).

## 8. Side notes outside the binary area (for other auditors)
- Ying's global_var.py M15 PDMF is -0.99 (`Catherine/M15/simulateCMD/global_var.py:16`), his Table 5 says -1.00; 47 Tuc
  PDMF -0.84 in his code and in his 47 Tuc sCMD output header (`Catherine/47Tuc/simulateCMD/outcmd/.nfs00000003785ceae70000008a`:
  "1934663 -0.8400 0.0090"), ours -0.45 (Ebrahimi+20 global slope, comment in `pipeline.py` 47Tuc preset). Mass-function
  auditor's area.
- In the M15 copy of global_var.py `define_range` gives NGC4147 feh=225 and NGC5053 feh=182 (swapped; NGC4147 copy has 182).
  Probably unused for the binary fraction; not followed up.
- `scmd_tb/literature/impact/m15_impact.csv`: at the 13.3 Gyr cell 10387, alpha -0.45 vs -1.0 changes KS 0.0218 vs 0.0260
  (+-0.002) — a mass-function sensitivity larger than any binary effect at realistic f.

## 9. Summary

| # | severity | clusters | finding |
|---|---|---|---|
| 2.1 | info | all GCs | literature csv = Milone+12 Table 2 exactly (224 rows, 0 mismatches; 3 irrelevant clusters missing) |
| 2.2 | info | 47 Tuc, M30, M55, 4147, 5053, 5466, 6362, M15 | setups use Milone WFC-field f(q>0.5) |
| 2.3 | low | M15 | Ying's 0.013 is M2's (NGC 7089) value; M15's is 0.017 (ours correct); negligible age effect |
| 3.1 | info | all GCs | f(q>0.5) (not f_TOT) is the matching quantity for our and Ying's q = 0.5-1 recipe |
| 3.2 | info | all GCs | no magnitude dependence (Milone 5.4) — no correction |
| 3.3 | low | M15, 47 Tuc | 64 % / 45 % of fit stars inside R_min = 0.83' where f is unmeasured; plausible x2 range; tested: no age change |
| 4.1 | info | all GCs | Ying's Fortran uses the identical definition |
| 5.1 | info | 4147, 5053 (+M15, M55, 47 Tuc) | KS is lowest near Milone's value; f_TOT and core values rejected by the data |
| 5.2 | medium | all | binaries and age are partly degenerate (more binaries -> older); irrelevant within Milone's errors |
| 5.3 | info | M15, M55, M30 | the binary fraction does not explain the age offsets from Ying |
| 6.1 | high (real data) / info (mock) | NGC 6791 | no binaries in any NGC 6791 pipeline (dead code), mock also binary-free; real cluster f(q>0.5) 0.25-0.54; toy: f = 0.25 changes KS by +0.056 |
| 7.1 | info | 47 Tuc | insensitive for f 0.009-0.018 |

END OF REPORT
