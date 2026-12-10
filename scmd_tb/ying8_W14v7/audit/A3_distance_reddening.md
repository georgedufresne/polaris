# A3 audit: distance-modulus and reddening conventions, prior boxes (2026-12-10)

Auditor A3_distance_reddening. Read-only on everything outside this audit folder. Builds on the partial work of the
cut-off first run (A3_scripts/, A3_distance_reddening_data/), re-checked below. Findings are appended as established.

Notation: mu606 = apparent F606W modulus = mu0 + A_F606W; E68 = E(F606W-F814W); E(B-V), E(V-I) Johnson/Cousins.

## F1 (info, verified): our "evi" convention: mu = apparent F606W modulus, E = E(F606W-F814W)

Code (frozen GC code, `scmd_tb/m15_final_W14v7_1000/code/isochronetoolbox/scmd/`):
- `pipeline.py:377`: `coef = {"F606W": 1.0, "F814W": 0.0} if s.reddening == "evi" else A_HST`, passed to
  `apparent(absmag, dm, ebv, coef, "F606W")` (`pipeline.py:380`).
- `model.py:91-98`: `true_dm = dm - coef[ref]*ebv; mag_b = (absmag_b + coef_b*ebv) + true_dm`.
  With coef F606W 1, F814W 0, ref F606W: F606W = M606 + dm (no extinction term at all), F814W = M814 + dm - E,
  so F606W-F814W = (M606-M814) + E.
- Hence the grid's `distance_modulus` is the apparent F606W modulus mu606 = mu0 + A_F606W and `extinction_ebv` is
  E(F606W-F814W). The extinction in F814W is implicitly A606 - E; since mu606 is a free parameter this is
  self-consistent for any A606 (no ratio is assumed anywhere). Every ying8, M15 and 47 Tuc setup uses
  reddening "evi" (checked in F4 below). The column name `extinction_ebv` and the preset comment
  "E(V-I) 0-0.05 ... as a colour shift" (`pipeline.py:146-148`) are labels only.
- Not modelled (negligible): colour dependence of the excess along the CMD (MIST: E68/E(B-V) 0.997 at 5000 K
  to 1.034 at 6750 K, i.e. <= 0.004 mag over the fitted colour range for E <= 0.1), and differential reddening.
Impact on ages: none (convention is internally consistent). Severity info.

## F2 (info, verified): Ying's KS code uses the same convention

`/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/NGC4147/simulateCMD/vorbin_chi2.py`:
- `KS_2d.evaluate` (l.594-611): `dm, red = theta; Obs_DM_Red_CR = self.obs_data - [red, -dm]` (VVI=True). The
  observed array is `[vi, -v]` (read_obs l.263-266 reads columns `vi, v`; `__init__` l.660 flips v), so the
  observed points become (vi - red, -(v - dm)): the observed colour is shifted by `red` and the observed F606W by
  `dm`, with no extinction term.
- The sCMD it is compared to (`MakeTestCMD.f90` l.304, 314: header "F606W-F814  F606", `write(25,*) vi(i),vv(i)`) is in
  the isochrone's absolute ACS magnitudes (the SGB match `Vsgb` is only used to index the AST error bins,
  l.346-377). The observed file columns `v, i, vi` are ACS F606W, F814W, F606W-F814W
  (`NGC4147_fitstars_2dKS_ZPCR.dat` header `,v,v_err,i,i_err,vi,vi_err,x,y`).
- So Ying's `dm` = apparent F606W modulus and `red` = E(F606W-F814W): identical to ours; his boxes
  (`define_range`, `global_var.py`) and Table 7 values are directly comparable with our grid values.
- His KS is evaluated on the observed points moved into the model frame, ours moves the model; equivalent.
  (He uses the 99th percentile of |dECDF| (l.611), we use the 95th: not in this audit's scope.)
Severity info.

## F3 (info): extinction ratios for the conversion of literature values (sources and spread)

Computed from the MIST BC tables (CCM89, R_V 3.1) by `A3_scripts/mist_ext_ratios.py`
(output `A3_distance_reddening_data/mist_ext_ratios.txt`), re-checked against two published tables:

| source | A606/E(B-V) | A814/E(B-V) | E68/E(B-V) | E68/E(V-I) | R = A606/E68 |
|---|---|---|---|---|---|
| MIST BC, CCM89, turnoff 6000-6500 K, [Fe/H] -2 to -1, per Av/3.1 | 2.878-2.892 | 1.858-1.864 | 1.019-1.029 | 0.820-0.825 (per the star's own E(V-I)) | 2.815 |
| MIST, per the star's own E(B-V) = A_B - A_V | 2.95-2.97 | | 1.050-1.059 | | |
| Sirianni et al. 2005, PASP 117, 1049, Table 14 (WFC, CCM R_V 3.1), SED "G2" | 2.809 | 1.825 | 0.984 | | 2.855 |
| Schlafly & Finkbeiner 2011, ApJ 737, 103, Table 6 (F99, R_V 3.1), per SFD E(B-V) | ACS F606W 2.471 | ACS F814W 1.526 | 0.945 | 0.764 (Landolt V 2.742, I 1.505) | 2.615 |
| SF11 per true E(B-V) (Landolt B-V = 3.626-2.742 = 0.884 E(B-V)_SFD) | 2.795 | 1.726 | 1.069 | 0.764 | 2.615 |

So E(F606W-F814W) = 0.95-1.07 E(B-V) and A_F606W = 2.8-2.9 E(B-V) at turnoff colours; R = A606/E68 = 2.6-2.86.
All conversions below use MIST (A606 2.885, E68 1.025 per E(B-V)), with SF11 as the alternative for SFD map values.

## F4 (low): memory note `scmd-reddening-convention-m15.md` (factor 0.78): mechanics right, factor 0.76-0.82

The note says the grid E is E(F606W-F814W) ~ 1.02 E(B-V) (verified, F1/F3), and that a literature E(V-I) must be
multiplied by ~0.78 (= 1.02/1.30) to get E68. Verified: E68/E(V-I) = 0.82 (MIST, CCM89, self-consistent per star),
0.764 (SF11 Table 6, F99), 0.76-0.79 (Sirianni G2 0.984 over E(V-I)/E(B-V) = 1.25-1.30). The 0.78 is inside this
range; 0.80 +- 0.03 is a fairer statement. The note is right that the 47 Tuc and M15 setups (and Ying) use E boxes
labelled "E(V-I)" unconverted as E68.
Whether conversion is needed depends on what the box sources actually give (see F5): most of Ying's "E(V-I)"
ranges are in fact E(B-V)-based ranges (Harris/SFD/Dutra & Bica all give E(B-V)), and E68 ~ E(B-V), so for those
boxes **no conversion is needed** and applying 0.78 would be wrong. Only a genuine E(V-I) value needs x0.8.
Impact: at most ~0.2 x E in the box edges (<= 0.03 mag for M15/M55, <= 0.006 for the low-E clusters).
Fix: update the memory note to say "convert only genuine E(V-I) values (x0.80 +- 0.03); E(B-V) values map to E68
x(0.95-1.07)".

## F6 (info, verified): independent distances and reddenings converted to our convention

Sources, re-read from the downloaded originals:
- Baumgardt & Vasiliev 2021, MNRAS 505, 5957, Table "Derived distances" (`A3_distance_reddening_data/bv21/x/findis_tab.tex`),
  column "Mean distance": NGC 104 4.521 +0.031/-0.031 kpc (l.34), NGC 4147 18.535 +0.214/-0.212 (l.44),
  NGC 5053 17.537 +0.235/-0.232 (l.49), NGC 5466 16.120 +0.164/-0.162 (l.53), NGC 6362 7.649 +0.067/-0.066 (l.99),
  NGC 6809 5.348 +0.052/-0.051 (l.149), NGC 7078 10.709 +0.096/-0.095 (l.155), NGC 7099 8.458 +0.090/-0.089 (l.157).
  Caveat: NGC 4147, 5053, 5466 and M15 have no Gaia parallax entry; their means come from subdwarf/literature
  (largely RR Lyrae and CMD-based) distances, so they are not fully independent of isochrones (N = 16, 20, 21, 28 values).
- Harris 1996 (2010 edition), `A3_distance_reddening_data/harris2010/mwgc.dat` part II (E(B-V), (m-M)_V):
  NGC 104 0.04 / 13.37 (l.253), NGC 4147 0.02 / 16.49 (l.274), NGC 5053 0.01 / 16.23 (l.280), NGC 5466 0.00 / 16.02 (l.285),
  NGC 6362 0.09 / 14.68 (l.334), NGC 6809 0.08 / 13.89 (l.396), NGC 7078 0.10 / 15.39 (l.404), NGC 7099 0.03 / 14.64 (l.406).
- SFD E(B-V) at the cluster centres (IRSA values recorded by the first run in `A3_scripts/fit_box_audit.py` l.24-33;
  the IRSA download folder is empty, so these 8 numbers are not re-verified here), converted with SF11 (x0.86 or Table 6).

Conversion: mu606 = mu0(BV21) + 2.885 E(B-V); E68 = 1.025 E(B-V) (MIST, F3); implied true modulus of a fit cell
mu0 = mu - 2.815 E.

| cluster | mu0 BV21 | E(B-V) H / SFD | E68 (H) | mu606 (H) | mu606 (SFD, SF11) | Ying box mu | Ying box E | Ying T7 mu, E | T7 implied mu0 - BV21 |
|---|---|---|---|---|---|---|---|---|---|
| M15 | 15.149 +- 0.019 | 0.10 / 0.109 | 0.102 | 15.437 | 15.419 | 15.30-15.60 | 0.08-0.15 | 15.49, 0.08 | +0.116 |
| 47 Tuc | 13.276 +- 0.015 | 0.04 / 0.032 | 0.041 | 13.392 | 13.356 | 13.15-13.45 | 0.00-0.05 | 13.40, 0.02 | +0.068 |
| NGC 4147 | 16.340 +- 0.025 | 0.02 / 0.026 | 0.020 | 16.398 | 16.403 | 16.20-16.50 | 0.00-0.03 | 16.48, 0.01 | +0.112 |
| NGC 5053 | 16.220 +- 0.029 | 0.01 / 0.017 | 0.010 | 16.249 | 16.263 | 16.10-16.40 | 0.00-0.03 | 16.25, 0.01 | +0.002 |
| NGC 5466 | 16.037 +- 0.022 | 0.00 / 0.017 | 0.000 | 16.037 | 16.079 | 15.95-16.25 | 0.00-0.03 | 16.14, 0.02 | +0.047 |
| NGC 6362 | 14.418 +- 0.019 | 0.09 / 0.075 | 0.092 | 14.678 | 14.604 | 14.40-14.80 | 0.05-0.10 | 14.69, 0.06 | +0.103 |
| M55 | 13.641 +- 0.021 | 0.08 / 0.136 | 0.082 | 13.872 | 13.977 | 13.80-14.10 | 0.08-0.15 | 14.03, 0.10 | +0.108 |
| M30 | 14.636 +- 0.023 | 0.03 / 0.051 | 0.031 | 14.723 | 14.763 | 14.60-14.90 | 0.00-0.10 | 14.81, 0.03 | +0.089 |

(First run's table `A3_distance_reddening_data/fit_box_audit.txt` section 1; its literature numbers re-checked above.
Harris's own (m-M)_V - 3.1 E(B-V) gives mu0 within 0.1 of BV21 except NGC 4147 (+0.09) and M15 (-0.07).)
Every literature mu606 and E68 lies inside Ying's box for that cluster, so the boxes do contain the independent
values; NGC 4147's literature mu606 (16.40) is 0.10 below the box top, M55's (13.87-13.98) is near the box bottom.
Ying's own Table 7 moduli imply true moduli **0.07-0.12 mag larger than BV21 for 6 of 8 clusters** (all but
NGC 5053 and NGC 5466); with ~0.05-0.07 mag per Gyr along the fits' age-distance valley (F9), that is ~1-2 Gyr
younger than his isochrones would give at the BV21 distances (quantified for NGC 4147 and M15 in F9).

## F5 (low): Ying's Table 4 boxes: what the sources are, and the conversion to our convention

Paper: Ying et al. 2025 Table 4 (`A3_distance_reddening_data/arxiv_src/x/main.tex` l.145-222) labels the ranges "mu" and
"E(V-I)"; his code (`Catherine/<CL>/simulateCMD/global_var.py`, `define_range`) holds the same numbers
(M55 13.8-14.1 / 0.08-0.15, M15 15.3-15.6 / 0.08-0.15, M30 14.6-14.9 / 0.0-0.10, NGC 4147 16.2-16.5 / 0.0-0.03) and
uses them as apparent F606W modulus and E68 (F2). Source values (arXiv abstracts/full texts fetched today; quotes
are from the abstracts unless marked [text]):

| cluster | box | cited source value | kind | in our convention (mu606, E68) |
|---|---|---|---|---|
| M15 | mu 15.3-15.6 | Bhardwaj+2021 (ApJ 922, 20): "true distance modulus to M15: 15.196 +- 0.026 (stat) +- 0.039 (syst)"; E(B-V) 0.10 adopted from Harris [text] | TRUE modulus | 15.196 + 0.289 = 15.48, E68 0.10 |
| M15 | E 0.08-0.15 | Dutra & Bica 2000 (dust-map E(B-V)) | E(B-V) | E68 ~ E(B-V) |
| M55 | mu 13.8-14.1 | Kaluzny+2014 (AcA 64, 11): "apparent distance modulus of V54 ... 13.94+-0.05" (one binary); "we adopted E(B-V)=0.115+-0.010" [text] | APPARENT V | 13.94 - 0.215x0.115 = 13.92, E68 0.118 |
| M30 | mu 14.6-14.9, E 0-0.10 | Kains+2013 (A&A 555, A36): mu0 = 14.60 +- 0.05, E(B-V) 0.03 +- 0.01 [text]; Piotto+1990 not checked (pre-arXiv) | TRUE | 14.69, E68 0.031 |
| 47 Tuc | mu 13.15-13.45, E 0-0.05 | Denissenkov+2017 (ApJ 849, 159): "(m-M)_V = 13.27", E(B-V) 0.026 [text]; Brogaard+2017 (MNRAS 468, 645): "(m-M)_0=13.21+-0.06+-0.03", "E(B-V)=0.03+-0.01" | APPARENT V / TRUE | 13.26 / 13.30, E68 0.027 / 0.031 |
| NGC 6362 | mu 14.40-14.80 | Olech+2001 (MNRAS 321, 421): "(m-M)_V=14.46+/-0.10", "E(B-V)=0.08+/-0.01" | APPARENT V | 14.44, E68 0.082 |
| NGC 6362 | E 0.05-0.10 | Kovacs & Walker 2001: general calibration, no cluster value in the abstract | - | - |
| NGC 4147, 5053, 5466 | dagger: Harris, Carretta 2009, SF11, VandenBerg 2018, BV21 | E(B-V) and (m-M)_V / true | see F6 |

Conclusions:
- The "mu" ranges are effectively apparent moduli (Ying's M15 box cannot be a true modulus: it excludes its own source,
  Bhardwaj's mu0 15.196). (m-M)_V and mu606 differ by only (A606 - A_V) E(B-V) = -0.215 E(B-V) <= 0.03 mag, so using
  an (m-M)_V-centred box as an F606W box is correct to <= 0.03 mag. The true-modulus sources (Bhardwaj, Kains,
  Brogaard) are correctly converted by adding A606 ~ 2.9 E(B-V) (the boxes contain mu0 + A606 E).
- The "E(V-I)" ranges come from E(B-V) values (Dutra & Bica, Kaluzny, Kains, Denissenkov, Brogaard, Olech, Harris,
  SF11). Since E68 = 0.95-1.07 E(B-V) (F3), using them unconverted as E68 is right; the label "E(V-I)" is wrong
  (a true E(V-I) would be 1.25-1.40 E(B-V)). Our setups copy the boxes unchanged (F7), which is therefore correct.
- Several boxes sit off the best independent values: NGC 6362's Olech-based box bottom (14.40) vs BV21+Harris 14.68;
  M15's 15.3-15.6 is centred on 15.45 (lit 15.42-15.48, fine). All literature values are inside (F6).
Impact: none on ages from the conversion itself (<= 0.03 mag). Severity low (labelling; paper text). Fix: label the
boxes as "apparent F606W modulus" and "E(F606W-F814W) ~ E(B-V)" in our notes/paper.

## F7 (info/low, verified): our setups copy Ying's boxes; M15 E grid stops at 0.12 but is not binding

`setup.json` of every fit (reddening, dm_grid, ebv_grid; stage-1 grid -> refined):
- all 23 setups (ying8 fits + _refined, m15_final_mc(_refined), m15_final_W14v7_1000(_refined), m15_final_yingiso_refined,
  tuc_final_mc(_refined), tuc_final_W14v7(_refined)) use `reddening: "evi"`.
- ying8 grids = Ying's boxes exactly: M30 14.60-14.90 / 0-0.10, M55 13.80-14.10 / 0.08-0.15, NGC 4147 16.20-16.50 / 0-0.03,
  NGC 5053 16.10-16.40 / 0-0.03, NGC 5466 15.95-16.25 / 0-0.03, NGC 6362 14.40-14.80 / 0.05-0.10. Stage-1 E step 0.01 (only
  4 E values for the low-E clusters), refined to 0.001 around kept cells: adequate (F9 coverage check).
- M15: DSEP4 stage 1 mu 15.30-15.60, E 0.05-0.12 (step 0.005); refinement extends to E 0.0; W mu 15.15-15.60, E 0-0.12;
  Ying-iso 15.30-15.60, E 0-0.12. Ying's box E top is 0.15: our grids stop at 0.12. **Not binding**: posterior weight
  at E >= 0.1195 is 0.000 in every M15 posterior (`fit_box_audit.txt`); best cells have E 0.08-0.10; Ying's T7 E is 0.08;
  literature E68 0.10-0.11. Severity info.
- 47 Tuc grids mu 13.15-13.55 (wider than D17's 13.45), E 0-0.05. The "_D17" posterior cuts mu at 13.45 where 9.5-11.5%
  of the weight sits on the cut (DSEP4 whole grid gives 11.20 +- 0.84 vs D17 11.72 +- 0.66; W 11.64 vs 11.87): the D17
  cut moves the 47 Tuc age by +0.2-0.5 Gyr. The independent mu606 (13.36-13.39) is inside both. Severity low.

## F8 (high): box-edge pile-ups, per fit (posterior weight on the box edges)

From `A3_distance_reddening_data/fit_box_audit.txt` (first run, re-checked: its posterior reproductions match the
production posterior_summary.csv to all printed digits, F9) and `scmd_tb/ying8_W14v7/tests/edge_check.txt` (M30):

| fit | mu box | E box | w mu bottom | w mu top | w E bottom | w E top | posterior mu, E | implied mu0 - BV21 |
|---|---|---|---|---|---|---|---|---|
| M15 DSEP4 (Ying box) | 15.30-15.60 | 0.08-0.12 | 0.000 | 0.057 | 0.063 | 0.000 | 15.552, 0.093 | +0.142 |
| M15 W (Ying box) | 15.30-15.60 | 0.08-0.12 | 0.261 | 0.000 | 0.327 | 0.000 | 15.319, 0.082 | -0.060 |
| M15 Ying iso | 15.30-15.60 | 0-0.12 | 0.026 | 0.039 | 0 | 0 | 15.472, 0.073 | +0.118 |
| 47 Tuc DSEP4 (D17) | 13.15-13.45 | 0-0.05 | 0 | 0.115 | 0 | 0 | 13.390, 0.020 | +0.057 |
| 47 Tuc W (D17) | 13.15-13.45 | 0-0.05 | 0 | 0.095 | 0.003 | 0 | 13.383, 0.024 | +0.038 |
| NGC 4147 W | 16.20-16.50 | 0-0.03 | 0.006 | 0.144 | 0.152 | 0.006 | 16.392, 0.008 | +0.030 |
| NGC 4147 Ying iso | 16.20-16.50 | 0-0.03 | 0 | **0.423** | 0.107 | 0.008 | 16.469, 0.010 | +0.100 |
| NGC 5053 W | 16.10-16.40 | 0-0.03 | 0.052 | 0.101 | 0.173 | 0.007 | 16.258, 0.007 | +0.019 |
| NGC 5466 W | 15.95-16.25 | 0-0.03 | 0.008 | 0.113 | 0.069 | 0.028 | 16.165, 0.013 | +0.092 |
| NGC 6362 W | 14.40-14.80 | 0.05-0.10 | 0.003 | 0.048 | 0.036 | 0.012 | 14.641, 0.071 | +0.022 |
| M55 W | 13.80-14.10 | 0.08-0.15 | **0.255** | 0.008 | 0.107 | 0 | 13.850, 0.088 | -0.038 |
| M30 W | 14.60-14.90 | 0-0.10 | **0.587** (edge_check, +-1 step) | 0 | 0.098 | 0 | 14.610, 0.010 | -0.054 |

(Edge = within 0.005 in mu / 0.0005 in E of the bound; edge_check.txt uses one grid step and gives larger shares, e.g.
NGC 4147 Ying iso 0.541 at the mu top. M30 mu/E/mu0 from distance_prior_part1.txt.)

Ying's own 2D-KS result files (`A3_scripts/ying_own_edges.py`, output `A3_distance_reddening_data/ying_own_edges.txt`;
one row per (MC set, age) with gp_minimize's best dm/red):

| cluster (his file) | best 1 % rows: age, dm, red | share at dm top / bottom | red bottom |
|---|---|---|---|
| M30 (`M30/utile/M30_chi2_2dks.csv`) | 12.68 +- 0.51, 14.822, 0.033 | 0.17 / 0.00 | 0.01 |
| M55 (`M55/utile/M55_2dks_chi2.csv`, box 13.8-14.1) | 12.59 +- 0.87, 14.040, 0.105 | **0.31** / 0.01 | 0.03 |
| M55 wide (`M55_chi2_2dks_wide_range.csv`, dm 13.65-14.25, red 0.045-0.185) | **13.96 +- 1.48**, 13.918, 0.088 | 0.00 / 0.00 | 0.01 |
| NGC 5053 (`NGC5053/utiles/NGC5053_chi2_2dKS.csv`) | 12.04 +- 0.49, 16.338, 0.009 | 0.17 / 0.00 | 0.10 |
| NGC 5466 (`NGC5466/utiles/NGC5466_chi2_2dKS.csv`) | 11.49 +- 0.68, 16.150, 0.014 | 0.08 / 0.00 | 0.04 |

Findings:
1. **M55: the two isochrone sets pile on opposite edges** (W: 26 % at mu bottom 13.80 with the age at the 17 Gyr
   ceiling; Ying's own fits: 31 % at the top 14.10). Ying's own wider-box run moves his best fits to dm 13.92 and
   ages 13.96 +- 1.48 (best 1 %) vs 12.59 +- 0.87 in the published box: **his published M55 age (12.22) is set by his box
   top**, not by the data. (Caveat: his wide run's minimum KS is 0.0183 vs 0.0135 in the narrow run, so his 50-call
   gp_minimize did not converge as well in the larger box; the shift in dm and age is nonetheless large.)
2. **NGC 4147: Ying's isochrones pile at the mu top 16.50** (42-54 %), implied mu0 0.10 above BV21; W does not
   (implied mu0 +0.03). The young ages of the Ying-iso fit go with the longest distances (age band 12-13 Gyr: mu 16.482).
3. **M30 W: 59 % at the mu bottom 14.60** with E 0.01 (literature E68 0.031-0.045) and ages 16-17 Gyr.
4. The E = 0 pile-ups (NGC 4147 W 15 %, NGC 5053 17 %, NGC 5466 7 %, NGC 4147 Ying iso 11 %) are at a physical bound
   (E68 >= 0) and the literature E68 is small (0.00-0.024), so they are mostly not artificial; they do say the models'
   turnoff colours are as red as, or redder than, the data at the literature reddening (colour zero-point offsets of
   ~0.01-0.02 mag), which the fit absorbs into mu and age along the degeneracy.
5. M15 W in Ying's box: 26 % at mu bottom and 33 % at E bottom 0.08 (W wants E ~0.03-0.04 when E is free: F9).
Impact: where weight piles on a bound the posterior is truncated along the age-distance valley, so its age and
its sd are biased (sign: toward the ages of the cells at the edge; e.g. NGC 4147 Ying iso, M55 Ying). Fix: see F9/F12.

## F9 (high): ages under the independent distance / reddening (BV21 + Harris/SFD), all fits

Script `A3_scripts/distance_prior_test_v2.py` (frozen posterior.weigh, production rule: box, age limits, KS <= null
mean + 3 sd, null-KDE weights, best cell per (run, age)); outputs `A3_distance_reddening_data/distance_prior_part{1..4}.txt`.
Each "box" row reproduces the production posterior_summary.csv mean and sd exactly (e.g. NGC 4147 W 13.89 +- 1.59,
M30 16.36 +- 0.39, 47 Tuc W D17 11.87 +- 0.61). Variants: (a) only cells with implied mu0 = mu - 2.815 E within 0.05 of
BV21 (any E); (b)/(c) cells within 0.05 of mu606_lit and 0.015 of E68_lit (Harris / SFD x 0.86); (d) Gaussian prior
on mu0 (sd 0.04) multiplied into the weights.
Coverage check (`A3_scripts/window_coverage.py`, `window_coverage_{1,2,3}.txt`): stage 2 scores only ~20-31 cells per
(run, age), but the BV21 window was scored in 45-88 % of all (run, age) units and the literature window in 4-53 %,
so "no cell passes" means scored-and-rejected (e.g. M15 DSEP4: 128,599 cells scored in the BV21 window in 51 % of
units, best KS 0.0165 vs cut 0.0154; literature window 30,105 cells, best 0.0200).

| fit | production | (a) mu0 BV21 +-0.05 | (b) lit Harris | (c) lit SFD | (d) Gauss mu0 |
|---|---|---|---|---|---|
| M15 DSEP4 (Ying box) | 14.21 +- 0.18 | **no cell passes** | no cell passes | no cell passes | 14.18 +- 0.12 |
| M15 DSEP4 (whole grid) | 13.75 +- 0.43 | **no cell passes** | no cell passes | no cell passes | 13.65 +- 0.32 |
| M15 W (Ying box) | 15.83 +- 0.14 | 15.82 +- 0.16 (4 runs) | no cell passes | no cell passes | 15.82 |
| M15 W (whole grid) | 15.55 +- 0.43 | 15.53 +- 0.43 (E 0.033) | no cell passes (best 0.0195) | none | 15.53 |
| M15 Ying iso | 12.57 +- 0.78 | **13.66 +- 0.54** | 12.64 +- 0.32 | 12.73 +- 0.33 | 13.47 +- 0.65 |
| 47 Tuc DSEP4 (D17) | 11.72 +- 0.66 | 12.29 +- 0.45 (8 runs) | 11.32 +- 0.35 | 11.86 +- 0.41 | 12.14 +- 0.63 |
| 47 Tuc DSEP4 (mu to 13.55) | 11.20 +- 0.84 | 12.29 +- 0.45 | 11.32 +- 0.35 | 11.86 +- 0.41 | 12.02 +- 0.73 |
| 47 Tuc W (D17) | 11.87 +- 0.61 | 12.14 +- 0.51 | 11.53 +- 0.40 | 12.01 +- 0.38 | 12.11 +- 0.57 |
| NGC 4147 W | 13.89 +- 1.59 | 14.40 +- 1.07 | 13.74 +- 0.98 | 13.56 +- 0.94 | 14.35 +- 1.16 |
| NGC 4147 Ying iso | 12.55 +- 0.79 | **13.50 +- 0.73** | 13.14 +- 0.61 | 12.99 +- 0.59 | 13.32 +- 0.84 |
| NGC 5053 W | 13.27 +- 1.68 | 13.29 +- 1.02 | 13.07 +- 0.84 | 12.66 +- 0.71 | 13.33 +- 1.14 |
| NGC 5466 W | 11.36 +- 0.83 | 12.01 +- 0.54 | 12.26 +- 0.61 | 11.92 +- 0.41 | 11.94 +- 0.62 |
| NGC 6362 W | 12.47 +- 1.31 | 12.68 +- 0.76 | 12.07 +- 0.59 | 12.79 +- 0.63 | 12.65 +- 0.81 |
| M55 W | 15.47 +- 1.20 | 15.41 +- 0.85 | 15.49 +- 0.82 | 13.36 +- 1.19 (4 runs) | 15.43 +- 0.89 |
| M30 W | 16.36 +- 0.39 | 16.29 +- 0.39 | 16.18 (2 runs, best KS 0.0217 vs cut 0.0228) | no cell passes | 16.29 +- 0.39 |

Literature centres: mu606 / E68 (Harris) M15 15.437/0.102, 47 Tuc 13.392/0.041, NGC 4147 16.398/0.020, NGC 5053
16.249/0.010, NGC 5466 16.037/0.000, NGC 6362 14.678/0.092, M55 13.872/0.082, M30 14.723/0.031; (SFD x 0.86) 15.420/0.096,
13.357/0.029, 16.404/0.023, 16.263/0.015, 16.079/0.015, 14.604/0.066, 13.978/0.120, 14.764/0.045.

Per cluster, what the independent distance says (W vs Ying's isochrones):
- **M15**: only Ying's isochrones fit at the BV21 distance and literature reddening (12.6-13.7 Gyr). DSEP4 needs a
  true modulus 15.29-15.30, **0.14-0.15 mag (7 sigma of BV21's 0.019) beyond
  BV21** (and 0.09-0.10 mag, ~2 sigma, beyond Bhardwaj's 15.196 +- 0.047), and fails everywhere in the BV21 window; W fits the distance only with E ~0.03 (literature 0.10-0.11, SFD
  0.109), i.e. W's M15 colours are ~0.07 mag too red (the known missing opacity scaling). So the DSEP4 14.2 Gyr rests
  on a distance the independent data reject; the W numbers are unusable. Ying's T7 (mu 15.49, E 0.08) implies mu0
  +0.12 beyond BV21; with his isochrones at BV21's mu0 the age rises by ~1.1 Gyr (12.57 -> 13.66), at the literature
  mu606+E it stays 12.6-12.7: the M15 age from Ying's isochrones depends at the 1 Gyr level on whether E is free.
- **47 Tuc**: DSEP4 and W both consistent (implied mu0 +0.04-0.06). Pinning mu0 to BV21 raises the ages by
  0.3-0.6 Gyr (DSEP4 12.29, W 12.14); the Harris E(B-V) 0.04 lowers them (11.3-11.5); SFD's 0.028 gives 11.9-12.0.
  The E(B-V) choice (0.03 vs 0.04) is worth ~0.5 Gyr.
- **NGC 4147**: W's distance agrees with BV21 (+0.03); Ying's isochrones need +0.10 (box top). At BV21, Ying's
  isochrones give 13.0-13.5 Gyr (not 12.55) and W 13.6-14.4 (sd shrinks from 1.59 to ~1.0). The independent distance
  favours W's distance scale and makes both sets older than Ying's published 12.48: his young age is tied to his
  long distance (T7 mu 16.48 = 0.10 beyond BV21+A606).
- **NGC 5053**: W consistent (+0.02); 12.7-13.3 Gyr under all variants; Ying's T7 distance also consistent (+0.00).
  Distance is not the cause of the NGC 5053 differences.
- **NGC 5466**: W implied mu0 +0.09 (weight at mu top 11 %); at BV21 the W age rises 11.36 -> 11.9-12.3 Gyr. Ying T7 +0.05.
- **NGC 6362**: W consistent (+0.02); 12.1-12.8 Gyr under all variants; the sd halves (1.31 -> 0.6-0.8). Ying T7 +0.10
  (his result sits 0.25 above the Olech-based box bottom; BV21 favours W's distance).
- **M55**: W's implied mu0 is consistent (-0.04) and E matches Harris (0.088 vs 0.082): **the 15.5 Gyr W age is not a
  distance or reddening artefact**; it survives the BV21 and Harris constraints (15.4-15.5). Only the larger SFD
  reddening (E68 0.12, mu606 13.98) gives 13.4 Gyr, from 4 runs near the KS cut. Ying's T7 implies mu0 +0.11 and his
  own wide-box run gives ~14 Gyr: at a free distance his isochrones are also older than his 12.22.
- **M30**: W's distance is consistent (-0.05) but it needs E 0.01 (Harris 0.031, SFD 0.045) and 16-17 Gyr; at the
  literature mu606+E essentially nothing passes. Not a distance problem; W's M30 isochrones do not fit. Ying T7 +0.09.
Summary: in 6 of 8 clusters Ying's published distances are 0.07-0.12 mag longer than BV21 (F6), and in the two cases
testable with his own isochrones in our pipeline (M15, NGC 4147) imposing BV21 raises the age by ~1 Gyr. W's
distances agree with BV21 within 0.06 for every cluster, but W fails on reddening for M15 and M30 and on age for M55/M30.
Caveat: BV21's means for NGC 4147, 5053, 5466 and M15 have no Gaia parallax and lean on literature (largely RR Lyrae
and CMD) distances; their stat errors (0.02-0.03) understate the systematic (~0.05). R = 2.615 (SF11) instead of 2.815
changes implied mu0 by +0.2 E (<= 0.02 mag).
Fix/test: run the production posteriors with a Gaussian prior on mu0 (BV21, sd ~0.05 incl. systematics) and on E68
(literature, sd ~0.015) instead of (or in addition to) Ying's flat boxes, and report both; widen the mu boxes where
the weight piles on an edge (M55 down to 13.6, M30 down to 14.4, NGC 4147 up to 16.6) so the KS, not the box, sets
the edge.

## F10 (medium): NGC 6791 Gaia pipeline: convention, coefficients, and an edge-truncated mock recovery

Code: `/dartfs-hpc/scratch/f007058/scmd_noco_pipeline/scmd_grid_red_dist_chaboyer_g_err_3err_test_noco.py`
- `apply_extinction` (l.163-192): band_app = M_band + k_band E(B-V) with k = G 2.740, BP 3.374, RP 2.035
  (comment "Gaia Collaboration et al. (2018)"; these are the Casagrande & VandenBerg 2018 R values, from memory, not
  re-verified here). `load_isochrone_with_bol_corr` (l.194-262): `true_distance_modulus = apparent_distance_modulus - A_G`
  (l.241-242), added to all bands (l.251-253). So G = M_G + DM: **the grid DM is the apparent G modulus** and E(B-V)
  shifts BP-RP by 1.339 E(B-V). Same logic as our frozen `model.apparent` with A_PER_EBV (`model.py:33, 91-98`).
  Internally consistent (DM free).
- Grid (l.1053-1054): DM `np.arange(13.23, 13.51, 0.01)` = 13.23-13.50 (28 values), E(B-V) `np.arange(0.10, 0.21, 0.01)` =
  0.10-0.20 (11 values; verified numerically, 0.21 not included).
- Coefficients vs MIST at the NGC 6791 turnoff ([Fe/H] +0.25, 5500-6000 K, per the star's own E(B-V);
  `mist_ext_ratios.txt`): A_G 2.89-2.90, A_BP 3.58-3.60, A_RP 2.16-2.20, **E(BP-RP)/E(B-V) 1.40-1.42 vs 1.339 in the code**.
  The fitted "E(B-V)" is therefore ~5 % larger than an E(B-V) on the MIST/CCM scale (0.183 -> ~0.174) and the DM is an
  apparent G modulus (A_G 0.50 at E 0.183), not (m-M)_V: (m-M)_V = DM + (3.1 - 2.74) E = DM + 0.07.
  Dufresne et al. 2026 (`A1_dl_ngc6791/dufresne2026.txt` l.898) reports the fit's DM as "(m-M)_V = 13.333 +- 0.058" and
  l.397 cites "Gaia DR3 extinction coefficients": mislabels (0.07 mag in the modulus; the coefficient source). Literature
  check: Brogaard et al. (as quoted by Salaris et al. 2024, `a2403.02790.txt` l.161-163): E(B-V) 0.14 +- 0.02,
  (m-M)_V 13.51 +- 0.06 -> apparent G modulus 13.51 - 0.36 x 0.14 = 13.46, inside the grid but 0.04 from its top.
  The real-data fit's E(B-V) 0.183 is 0.04 above Brogaard's 0.14 (0.03 after the 5 % scale).
- **Mock recovery is edge-truncated.** All NGC 6791 pipelines fit the DSEP mock with input DM 13.280, E(B-V) 0.200
  (CONTEXT). The input E(B-V) equals the grid's top value 0.20. Passing cells (`analysis_noco/filtered_ks_scmd.csv`,
  6,551 cells with KS <= 0.0468): 31.4 % at E = 0.20 and 17.9 % at the DM bottom 13.23 (W14feh 27.8 % / 16.6 %, W14 29.4 % /
  16.5 %); posterior E(B-V) mode 0.20, DM mode 13.235 (`analysis_noco/scmd_only_parameter_summary.csv`). Mean age of
  the passing cells by DM: 13.20-13.25 bin 8.93, 13.25-13.30 8.62, 13.30-13.35 8.15, 13.40-13.45 7.34 Gyr: the cut at
  DM 13.23 removes the oldest solutions. The paper's "recovered E(B-V) 0.181, offset -0.023" (dufresne2026 l.500-501)
  is largely the truncation at 0.20, not a measured bias.
Impact: the mock-recovery age (8.49 +- 0.62 vs input 8.3) and its stated parameter offsets are conditioned on a
truncated box; an untruncated grid would likely give an older, wider age posterior (direction from the DM-age trend;
size not computed). The real-data box (13.23-13.50, 0.10-0.20) contains the literature values, but Brogaard's apparent
G modulus is 0.04 below the top edge. Fix/test: rerun the mock recovery with E(B-V) 0.10-0.30 and DM 13.0-13.6 (or put
the mock at the box centre); relabel the DM as the apparent G modulus and cite the coefficient source correctly.

## F11 (info): items checked and found fine
- Our and Ying's (dm, red) conventions are identical (F1, F2): the posterior mu/E of our fits and his Table 7 can be
  compared directly.
- Literature distances (BV21 mean column) and Harris E(B-V), (m-M)_V used by the first run were re-read from the source
  tables and are right (F6).
- Ying's Table 7 2D-KS mu/E values (main.tex l.446-505) match those used here (M15 15.49/0.08, M30 14.81/0.03, M55
  14.03/0.10, NGC 4147 16.48/0.01, NGC 5053 16.25/0.01, NGC 5466 16.14/0.02, 47 Tuc 13.40/0.02, NGC 6362 14.69/0.06).
- Converting Ying's boxes unchanged into our grids is correct (F5); the M15 E grid's 0.12 top is not binding (F7).
- The cells near the literature values were actually KS-scored (coverage, F9), so the restricted posteriors are not
  artefacts of the stage-2 KDE pre-selection.

## F12 (medium): recommendations
1. Replace the flat Ying boxes by explicit priors in our convention: mu0 from BV21 (sd 0.05) with A606 = 2.885 E(B-V),
   E68 = 1.025 E(B-V) from Harris/SFD (sd 0.015), and report the flat-box and prior posteriors side by side (F9 gives
   approximate numbers).
2. Widen boxes that the posterior hits (M55 13.6-14.1, M30 14.4-14.9, NGC 4147 16.2-16.6, 47 Tuc keep 13.55) so the
   KS determines the edges; for the low-E clusters keep E >= 0 but note that the E = 0 pile-up measures a model colour
   offset.
3. Do not quote the DSEP4 M15 age (14.2) without noting it needs mu0 = 15.29 (BV21 15.15 +- 0.02, Bhardwaj 15.20 +- 0.05).
4. Treat Ying's M55 (box-top limited) and NGC 4147 (box-top, long distance) ages as box-dependent.
5. NGC 6791: rerun the mock recovery in a box that contains the input with margin (F10).
6. Fix the memory note `scmd-reddening-convention-m15.md` per F4.

END OF REPORT
