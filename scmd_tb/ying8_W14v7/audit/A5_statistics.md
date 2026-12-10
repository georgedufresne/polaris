# A5 statistics audit (2D-KS) — working report

Auditor A5_statistics, 2026-12-10. Read-only on everything except files under audit/ starting with A5_ (plus
stats_table.csv / stats_profiles.png requested by the brief). Findings are appended as they are established.

## 0. What was done, files

- Partial work of the first A5 run (2026-12-09) re-checked and reused: `A5_work/A5_reduce.py` (per-(run, age) best cell
  inside each fit's prior box and below its age limits, from `combined_2d_ks_results.csv` with `usecols`),
  `A5_work/a5_reduce_6791.py` (NGC 6791 old pipeline, KTTAU 0/5 runs as `scmd_6way_comparison.txt`),
  `A5_work/a5_stats.py` (cross-fit table), `A5_work/a5_extra.py` (grid-top, slopes, leaks, age limits),
  `A5_work/a5_figure.py`, `A5_work/a5_percentile_test.py` (NGC 4147 percentile / one-sample test).
- Added 2026-12-10: M30 W (`M30_W`, finished fit `fits/M30_refined`, 994 runs in the combined table, 986 in runs.txt).
- Outputs: `audit/stats_table.csv` (one row per fit, ~110 columns), `audit/stats_profiles.png` (per-age best-KS profile in
  null-sd units vs age - reference age, one line per fit; panel 10 = z at the oldest grid age), `A5_work/profiles.csv`,
  `A5_work/weights_k3/<fit>.csv` (strict weights merged with MC inputs), `A5_work/a5_stats.log`, `A5_work/extra.log`,
  `A5_work/table_for_report.txt` (the tables below).
- Method check of the reduction: `posterior.py weigh` (frozen code, lines 289-304) cuts rows at KS <= mean + 3 sd
  (ddof 0), gives each row the Scott-bandwidth `gaussian_kde` density of the bootstrap KS, keeps the lowest-KS row per
  (run, age) and normalises. Reducing to the per-(run, age) minimum first gives the same rows (if any row of a (run, age)
  passes, its minimum does), so `a5_stats.weigh` is equivalent.

## Cross-fit table (from `A5_work/table_for_report.txt`; z = (KS - null mean)/null sd, null sd ddof 0)

```
                N_fit_stars  runs  null_mean  null_sd  null_sd_x_sqrtN  best_ks  best_z  median_run_best_z  frac_cells_k1  frac_cells_k2  frac_cells_k3  frac_runs_k1  frac_runs_k2  frac_runs_k3
key                                                                                                                                                                                              
M15_D4                32085   500     0.0076   0.0026           0.4629   0.0141  2.5279             7.6082         0.0000         0.0000         0.0005        0.0000        0.0000        0.0240
M15_D4_grid           32085   500     0.0076   0.0026           0.4629   0.0134  2.2428             3.7595         0.0000         0.0000         0.0019        0.0000        0.0000        0.0860
M15_W                 32085   988     0.0077   0.0026           0.4670   0.0136  2.2624             6.7271         0.0000         0.0000         0.0003        0.0000        0.0000        0.0051
M15_W_grid            32085   988     0.0077   0.0026           0.4670   0.0102  0.9505             2.5315         0.0001         0.0236         0.0790        0.0030        0.3462        0.5779
M15_yi                32085   500     0.0077   0.0026           0.4660   0.0078  0.0351             4.2449         0.0060         0.0353         0.0827        0.0600        0.2140        0.3500
M15_yi_yingbox        32085   500     0.0077   0.0026           0.4660   0.0092  0.5748             9.7177         0.0020         0.0313         0.0740        0.0240        0.1600        0.2540
Tuc_D4                47418   995     0.0054   0.0017           0.3781   0.0091  2.1698             8.9517         0.0000         0.0000         0.0026        0.0000        0.0000        0.0171
Tuc_W                 47418   687     0.0054   0.0018           0.3841   0.0079  1.4431             6.3411         0.0000         0.0005         0.0097        0.0000        0.0073        0.0524
NGC4147_W              4203   986     0.0154   0.0053           0.3467   0.0126 -0.5097             2.7460         0.0035         0.0308         0.0875        0.0568        0.3377        0.5619
NGC4147_yi             4203   977     0.0155   0.0053           0.3462   0.0095 -1.1160             5.1558         0.0170         0.0360         0.0612        0.1525        0.2426        0.3306
NGC5053_W              2014   996     0.0218   0.0077           0.3459   0.0276  0.7427             2.9284         0.0001         0.0022         0.0497        0.0010        0.0412        0.5512
NGC5466_W              3215   997     0.0172   0.0061           0.3471   0.0189  0.2654             3.6807         0.0002         0.0038         0.0236        0.0040        0.0421        0.2227
NGC6362_W              6300   999     0.0125   0.0044           0.3453   0.0131  0.1441             2.0966         0.0237         0.1088         0.2182        0.1542        0.4675        0.7167
M55_W                  6206   993     0.0126   0.0045           0.3525   0.0141  0.3312             3.1576         0.0007         0.0143         0.0499        0.0262        0.2014        0.4552
M30_W                  8441   994     0.0112   0.0038           0.3533   0.0157  1.1720             4.1176         0.0000         0.0010         0.0096        0.0000        0.0201        0.1600
NGC6791_New            1180   663     0.0268   0.0067           0.2290   0.0163 -1.5716             2.1133         0.0144         0.0266         0.0424        0.3364        0.4857        0.5867
NGC6791_W14feh         1180   668     0.0268   0.0067           0.2290   0.0146 -1.8263             1.9058         0.0177         0.0327         0.0516        0.3743        0.5240        0.6138

                 age_k1  age_sd_k1   age_k2  age_sd_k2   age_k3  age_sd_k3  profile_best_age  age_uniform_k3  age_gauss_sd_over_sqrt2  age_pvalue  ying_age  diff_k3_minus_ying  diff_k3_minus_cmp
key                                                                                                                                                                                               
M15_D4              NaN        NaN      NaN        NaN  14.2107     0.1768              14.4         14.1917                  14.1891     14.0583     13.39              0.8207                NaN
M15_D4_grid         NaN        NaN      NaN        NaN  13.7545     0.4313              13.2         13.7896                  13.9236     13.9083     13.39              0.3645                NaN
M15_W               NaN        NaN      NaN        NaN  15.8339     0.1362              15.7         15.8500                  15.4356     14.9732     13.39              2.4439             1.6232
M15_W_grid      15.9750     0.0433  15.6907     0.3594  15.5472     0.4297              16.0         15.4610                  15.6002     15.5121     13.39              2.1572             1.7928
M15_yi          12.3118     0.5000  12.4378     0.6621  12.5736     0.7785              12.6         12.7729                  12.3806     12.5785     13.39             -0.8164            -1.1808
M15_yi_yingbox  11.9875     0.3987  12.0560     0.4909  12.1060     0.5263              12.4         12.1541                  12.0633     12.1136     13.39             -1.2840            -2.1047
Tuc_D4              NaN        NaN      NaN        NaN  11.7228     0.6561              12.3         11.7083                  11.6977     11.7098     11.76             -0.0372                NaN
Tuc_W               NaN        NaN  11.5264     0.3772  11.8707     0.6113              11.6         11.9198                  11.8859     11.9651     11.76              0.1107             0.1478
NGC4147_W       12.5677     1.3252  13.6334     1.6059  13.8938     1.5928              12.1         14.2233                  12.8153     13.8589     12.48              1.4138                NaN
NGC4147_yi      12.3141     0.5076  12.4620     0.6677  12.5499     0.7851              12.0         12.9544                  12.2005     12.4816     12.48              0.0699                NaN
NGC5053_W       10.9735     0.2000  11.9062     1.3796  13.2720     1.6804              11.3         13.4471                  12.8882     13.3697     13.14              0.1320                NaN
NGC5466_W       10.4266     0.4527  10.9131     0.5835  11.3555     0.8296              10.0         11.6412                  10.9157     11.8651     11.82             -0.4645                NaN
NGC6362_W       12.5770     0.9182  12.4816     1.1777  12.4696     1.3093              11.6         12.4656                  12.5174     12.5006     11.61              0.8596                NaN
M55_W           16.1091     0.4816  15.6803     1.0056  15.4744     1.1996              17.0         15.3347                  15.7017     15.4225     12.22              3.2544                NaN
M30_W               NaN        NaN  16.4826     0.3015  16.3571     0.3933              16.7         16.3188                  16.3601     16.2448     12.57              3.7871                NaN
NGC6791_New      8.5831     0.5861   8.5619     0.6197   8.5343     0.6474               8.5          8.4158                   8.5900      8.5516       NaN                 NaN                NaN
NGC6791_W14feh   8.4409     0.6020   8.4080     0.6452   8.3906     0.6679               7.9          8.3125                   8.3886      8.3958       NaN                 NaN            -0.1437

                valley_lo_z1  valley_hi_z1  valley_total_z1_Gyr  valley_lo_z2  valley_hi_z2  valley_total_z2_Gyr  z_best_minus2  z_best_plus3  z_at_grid_top  best_at_grid_age_edge
key                                                                                                                                                                                
M15_D4                  14.4          14.4                  0.0          14.4          14.4                  0.0         4.3716           NaN         4.5837                  False
M15_D4_grid             13.2          13.2                  0.0          13.2          13.2                  0.0         5.1148           NaN         3.5872                  False
M15_W                   15.7          15.7                  0.0          15.7          15.7                  0.0         5.3941           NaN         2.5245                  False
M15_W_grid              15.9          16.0                  0.2          14.0          16.0                  2.1         1.9240           NaN         0.9505                   True
M15_yi                  11.2          13.6                  2.6          10.8          14.6                  4.0         2.0564        4.3446         5.9272                  False
M15_yi_yingbox          11.2          12.6                  1.6          10.8          13.2                  2.6         3.9852        5.9761         6.6873                  False
Tuc_D4                  12.3          12.3                  0.0          12.3          12.3                  0.0         3.6763           NaN         3.9046                  False
Tuc_W                   11.6          11.6                  0.0          10.9          11.9                  1.3        11.5195           NaN         3.2901                  False
NGC4147_W               11.0          13.6                  5.3          10.8          17.0                  6.3         3.6655        0.5674         1.0982                  False
NGC4147_yi              10.6          14.0                  3.6          10.4          15.2                  5.2         3.3198        1.7156         1.7996                  False
NGC5053_W               11.3          11.3                  0.6          10.3          12.3                  3.8        10.7541        2.3590         2.3266                  False
NGC5466_W                9.7          10.2                  1.5           9.6          12.5                  3.0        16.4436        2.1656         3.4535                  False
NGC6362_W               10.0          15.3                  5.4           9.5          16.7                  7.4         1.6477        0.7293         2.4164                  False
M55_W                   15.1          17.0                  2.0          14.0          17.0                  5.8         1.1097           NaN         0.3312                   True
M30_W                   16.7          16.7                  0.0          15.9          17.0                  1.3         3.6834           NaN         1.4648                  False
NGC6791_New              7.1          10.0                  3.1           6.4          10.4                  4.1         1.2322       10.2596        11.3929                  False
NGC6791_W14feh           6.8          10.0                  3.6           6.3          10.2                  4.2         4.2341        5.0608        10.8041                  False

                w_mu_lo_edge  w_mu_hi_edge  w_E_lo_edge  w_E_hi_edge  w_any_edge  corr_age_mu  corr_age_E  corr_age_cmix  corr_age_feh  n_eff_runs  w_z_lt_0  w_z_0_1  w_z_1_2  w_z_2_3
key                                                                                                                                                                                    
M15_D4                0.0000        0.0565       0.0631       0.0000      0.1196       0.1953      0.0698         0.2034        0.5648     10.9692    0.0000   0.0000   0.0000   1.0000
M15_D4_grid           0.0000        0.0106       0.0000       0.0000      0.0106       0.6033      0.4940         0.6451        0.0088     12.8615    0.0000   0.0000   0.0000   1.0000
M15_W                 0.2610        0.0000       0.3274       0.0000      0.4357      -0.0363      0.4744         0.1309        0.7740      2.9350    0.0000   0.0000   0.0000   1.0000
M15_W_grid            0.0260        0.0000       0.0010       0.0000      0.0266      -0.2740      0.1389         0.2173       -0.2613    375.6070    0.0000   0.0029   0.5052   0.4918
M15_yi                0.0263        0.0389       0.0000       0.0000      0.0652      -0.8777     -0.6871        -0.2438       -0.1570     89.4647    0.0000   0.2200   0.4990   0.2810
M15_yi_yingbox        0.0000        0.0940       0.0757       0.0000      0.1641      -0.8034     -0.3185         0.0424       -0.3709     83.5668    0.0000   0.0790   0.5944   0.3266
Tuc_D4                0.0000        0.1154       0.0000       0.0000      0.1154      -0.9358     -0.7812        -0.6625       -0.2800     10.4236    0.0000   0.0000   0.0000   1.0000
Tuc_W                 0.0000        0.0954       0.0028       0.0000      0.0983      -0.9315     -0.8002        -0.5523       -0.2755     19.7701    0.0000   0.0000   0.1100   0.8900
NGC4147_W             0.0064        0.1442       0.1518       0.0058      0.2934      -0.9088     -0.2883         0.4743       -0.4833    260.3700    0.0181   0.1355   0.4849   0.3615
NGC4147_yi            0.0000        0.4231       0.1072       0.0083      0.5080      -0.7874     -0.2079         0.2481       -0.2590    151.6950    0.2931   0.3561   0.2504   0.1004
NGC5053_W             0.0518        0.1011       0.1728       0.0069      0.3096      -0.9402     -0.4612         0.6729       -0.6347    262.3430    0.0000   0.0091   0.1284   0.8625
NGC5466_W             0.0082        0.1128       0.0690       0.0280      0.2017      -0.8120     -0.2906         0.1800       -0.5062     88.6796    0.0000   0.0514   0.3429   0.6058
NGC6362_W             0.0029        0.0482       0.0358       0.0115      0.0952      -0.9309     -0.4713         0.0274       -0.1889    335.9090    0.0000   0.2981   0.4909   0.2110
M55_W                 0.2545        0.0077       0.1073       0.0000      0.3289      -0.8384     -0.0452         0.5287       -0.4844    236.8620    0.0000   0.0528   0.4872   0.4601
M30_W                 0.5872        0.0000       0.0489       0.0000      0.6039      -0.3005      0.1480         0.2128       -0.2361     66.5375    0.0000   0.0000   0.2650   0.7350
NGC6791_New           0.2188        0.0010       0.0096       0.3136      0.5127      -0.6922      0.0512         0.2161       -0.1177    200.8250    0.3168   0.3904   0.2066   0.0862
NGC6791_W14feh        0.1912        0.0020       0.0120       0.2749      0.4529      -0.7319      0.0510         0.1970       -0.1735    211.9840    0.3265   0.3808   0.2073   0.0854

```
Column notes: frac_cells_k = fraction of (run, age) best cells with KS <= mean + k sd; frac_runs_k = fraction of runs with
any such cell; age_k = strict posterior (posterior.py rule) at cut k; age_uniform_k3 = same cells, equal weights;
age_gauss_sd_over_sqrt2 = all cells weighted exp(-0.5((KS-best)/(sd/sqrt2))^2) (a monotone, Ying-like rule);
age_pvalue = cells weighted by the bootstrap p-value of their KS; valley = contiguous ages around the profile minimum
with z < 1 (or 2); z_best_minus2 / z_best_plus3 = profile z at best age - 2 Gyr / + 3 Gyr (NaN if beyond the grid);
w_*_edge = strict weight on cells at the edge of the box actually searched; corr_age_* = strict-weighted correlations.
Reference ("Ying") = Ying et al. 2025 Table 7 2D-KS row (`A8_dl/ying2025_src/x/main.tex`, tab:results); NGC 6791 W14feh
is compared with DSEP3 "New" (both fit the DSEP 8.3 Gyr mock, see CONTEXT update).

## Findings

### F1 (info, verified OK): every reported strict posterior is reproduced exactly from the raw results
Recomputing the strict posterior from `combined_2d_ks_results.csv` + `bootstrap_2d_ks_results.csv` with the posterior.py
rule gives the reported numbers to all printed digits for all 14 reported GC fits (M15 DSEP4 Ying box 14.2107 +- 0.1768,
12 cells/12 runs; M15 DSEP4 grid 13.7545 +- 0.4313; M15 W box 15.8339 +- 0.1362, 5 runs; M15 W grid 15.5472 +- 0.4297;
M15 yingiso 12.5736 +- 0.7785, 175 runs; 47 Tuc DSEP4 11.7228 +- 0.6561, 17 runs; 47 Tuc W 11.8707 +- 0.6113, 36 runs;
NGC 4147 W 13.8938 +- 1.5928, 554 runs; NGC 4147 yingiso 12.5499 +- 0.7851, 323; NGC 5053 13.2720 +- 1.6804, 549;
NGC 5466 11.3555 +- 0.8296, 222; NGC 6362 12.4696 +- 1.3093, 716; M55 15.4744 +- 1.1996, 452; M30 16.3571 +- 0.3933,
159 runs/867 cells) and the NGC 6791 KTTAU 0/5 numbers of `scmd_6way_comparison.txt` (New 8.534 +- 0.647 -> 8.5343 +-
0.6474; W14feh 8.390 +- 0.668 -> 8.3906 +- 0.6679). Evidence: `A5_work/a5_stats.log` second block (reported_* vs repro_*).
So there is no bookkeeping error between the KS table and the posterior: whatever is wrong is in the KS values, the null
or the rule, not in how they were combined. Age limits: rows at/above a run's age limit are already absent from the
combined tables of every W fit (rows_box_agelim = rows_in_box in every `red/*_meta.json`); for 47 Tuc DSEP4 the reported
script keeps 182 (run, age) cells at/above the limit but none passes 3 sigma, so no effect (`A5_work/extra.log` sec. 5).
Runs absent from runs.txt (M30: 8 runs 20055 20578 20744 20897 20942 21210 21264 21265, grid rows only) carry 0.06 % of
the M30 weight (`extra.log` sec. 4); consistent with the CONTEXT note.

### F2 (info, verified OK): the bootstrap null scales as 1/sqrt(N) and does not depend on the isochrone family
null sd x sqrt(N_fit) = 0.346-0.353 for the six ying8 W fits and NGC 4147 yingiso, 0.378-0.384 for 47 Tuc, 0.463-0.467 for
M15 (all fits of one cluster agree: M15 DSEP4 / W / yingiso nulls 0.0076/0.0077/0.0077 +- 0.0026; NGC 4147 W vs yingiso
0.0154 vs 0.0155 +- 0.0053), 0.229 for NGC 6791 (old Gaia pipeline, Gaussian errors). The higher M15 / 47 Tuc values are
expected from the artificial-star resample (bootstrap.py:24-33), which matters only at large N. So the null is a
well-behaved two-sample sampling distribution; the yardstick differs between clusters only through N.

### F3 (info): what the KS implementation is, and how it differs from Ying's code and paper
Ours (`code/isochronetoolbox/scmd/stats.py:145-157`): two-sample, sCMD with N_sCMD = N_obs stars (CONTEXT; setup
n_target), ECDF = fraction of points strictly bluer AND brighter (rank2d, one quadrant), sCMD ECDF linearly interpolated
on the Delaunay triangulation with `fill_value=0` outside its convex hull, statistic = 95th percentile of |diff| at the
observed stars.
Ying's code (`Catherine/NGC4147/simulateCMD/vorbin_chi2.py` class KS_2d, lines 595-611): one-sample against a
4,000,000-point sCMD (paper sec. "Isochrone fitting": "An sCMD is constructed by randomly sampling 4,000,000 points");
magnitude axis negated (line 622, `self.fit_values[:,1] = -self.fit_values[:,1]`; same lines in the M30, M55, NGC 5053, NGC 5466 copies), so his quadrant is bluer AND FAINTER;
the sCMD ECDF renormalised to the observed magnitude range (lines 602-608); stars where either ECDF is 0 are MASKED OUT
(line 609: `mask = (self.Obs_cdf != 0.0) & (sCMD_Pred_cdf != 0.0)`), i.e. out-of-hull stars are dropped, whereas ours
count them with a difference equal to their observed ECDF (up to 0.94); statistic = 99th percentile (line 611), while the
paper says "return the maximum difference" (sec. 2D KS method, item 4). (mu, E) by `gp_minimize` 50 calls, no model noise.
Effect: both are single-quadrant 2D-KS variants; the percentile/hull differences matter only through out-of-hull stars
(F9). The one-sample vs two-sample design changes the null width by x0.67 (F6). None of this is a bug by itself.

### F4 (info, verified OK): out-of-hull handling and the hull artefact do not matter at q = 95
`A5_work/a5_hull_check.py` -> `A5_work/hull_check.csv`: at each fit's best cell, 3 seeds (the CRN seed + 2), the fraction
of observed fit stars outside the convex hull of the N-star sCMD and the 95th-percentile KS with those stars counted
(ours, `fill_value=0`) vs masked out (Ying's `vorbin_chi2.py:609`). Means over seeds:

| fit | N | frac outside hull | KS95 ours | KS95 masked | KS99 masked |
|---|---|---|---|---|---|
| NGC 4147 W | 4203 | 0.0060 | 0.0175 | 0.0172 | 0.0243 |
| NGC 4147 yingiso | 4203 | 0.0053 | 0.0145 | 0.0143 | 0.0234 |
| NGC 5053 W | 2014 | 0.0207 | 0.0366 | 0.0363 | 0.0457 |
| NGC 5466 W | 3215 | 0.0206 | 0.0195 | 0.0193 | 0.0256 |
| NGC 6362 W | 6300 | 0.0089 | 0.0179 | 0.0178 | 0.0263 |
| M55 W | 6206 | 0.0110 | 0.0150 | 0.0148 | 0.0208 |
| M30 W | 8441 | 0.0057 | 0.0157 | 0.0156 | 0.0206 |
| 47 Tuc W / DSEP4 | 47418 | 0.0010 / 0.0010 | 0.0084 / 0.0094 | 0.0084 / 0.0094 | 0.0133 / 0.0138 |
| M15 W grid / DSEP4 grid / yingiso | 32085 | 0.0014 / 0.0016 / 0.0022 | 0.0108 / 0.0137 / 0.0091 | same to 1e-4 | 0.0137 / 0.0174 / 0.0114 |

Masking changes KS95 by <= 0.0003 (<= 0.06 null sd) everywhere; the out-of-hull stars are mostly at the faint/blue corner
(median observed ECDF of them 0.001-0.006, except NGC 4147 W 0.27). Earlier `A5_work/percentile_test.log` (NGC 4147)
showed that the MAXIMUM (q = 100, what Ying's paper text says) is useless with `fill_value=0` (0.94 for every cell) and
that q = 99 two-sample is unstable (sd over seeds up to 0.074 at 17 Gyr) because 1-4 % of stars fall outside the hull of
an N-star sCMD. So q = 95 is a sensible choice for our two-sample design; q = 99 would need Ying's masking. The CRN seed
replays the grid KS exactly at every best cell (ks_grid = recomputed CRN value to 4 decimals), confirming the grid's
common-random-number bookkeeping.

### F5 (high): the grid's best KS values are biased low by selection on model noise (winner's curse); the null is not
The grid compares data with ONE N-star sCMD per cell (CRN seed) and then minimises over (mu, E) (stage 2 keep-12 + 8-
neighbour descent in `scmd_tb/ks_refine/refine.py` on the CRN surface), so each (run, age) value is the minimum of a noisy
surface. The bootstrap null (`bootstrap.py:65-101`) scores realisations at ONE fixed cell with no minimisation. Evidence:
(a) `tests/ks_noise_4147.txt`: per-cell seed sd 0.0034 (W) / 0.0038 (Ying iso); the grid value minus the 20-seed mean
of the same cell, median -0.0072 / -0.0079 = -1.35 / -1.49 null sd. (b) This audit, other seeds at the overall best cell
(`hull_check.csv`, 2 non-CRN seeds; noisy): KS(other seeds) - KS(CRN) = +1.35 (NGC 4147 W), +1.40 (4147 yingiso), +1.76
(NGC 5053), +1.66 (NGC 6362), +0.17 (NGC 5466), +0.32 (M55), -0.03 (M30), +0.36/+0.20 (47 Tuc W/DSEP4), +0.34/+0.19/+0.76
(M15 W/DSEP4/yingiso) null sd. (c) z < 0 best fits (NGC 4147 yingiso -1.12, NGC 6791 New -1.57, W14feh -1.83) are
impossible for a model that is merely "right" on average and are this selection effect.
Effect: the "KS <= mean + 3 sd" cut is effectively a cut at ~4.3-4.8 sd for the small-N clusters where the bias is
~1.3-1.8 sd, and only ~3.2-3.4 sd for 47 Tuc/M15. More cells pass, small-N posteriors are wider. The strict ages at
k = 1, 2, 3 bracket the size: NGC 4147 W 12.57 / 13.63 / 13.89; NGC 5053 10.97 / 11.91 / 13.27; NGC 5466 10.43 / 10.91 /
11.36; NGC 6362 12.58 / 12.48 / 12.47; M55 16.11 / 15.68 / 15.47; M30 - / 16.48 / 16.36 (k = 1: no cell). So a bias-
corrected cut (~k = 1.5-2) would move NGC 4147 by ~-0.5 to -1.3 Gyr and NGC 5053 by -1.4 to -2.3 Gyr, but NGC 6362, M55
and M30 by <= +0.6 Gyr, and M55/M30 OLDER.
Fix/test: give the null the same optimisation as the grid (for each bootstrap realisation, refit (mu, E) with the same
stage-2/refine on the stand-in data), or remove the model noise (score against K x N-star sCMDs, K >= 20, as Ying's
4,000,000 points; `tests/onesample_check.py` did this for NGC 4147: grid best 0.0126 -> 0.0152 vs a K = 20 sCMD).

### F6 (high): the strict rule is a goodness-of-fit cut plus cell counting, not a likelihood; the null sd is the wrong
### yardstick for ranking models against one fixed data set
What the null represents (`bootstrap.py:65-101`, fresh_reference + resample_ast): KS between two independent N-star
realisations of the best cell (the "data" with the full AST list, the "model" with a bootstrap resample of the AST list),
at fixed (mu, E). That is the sampling distribution of KS(data, sCMD) for ONE cell evaluated ONCE when the model is exact.
It is a valid absolute goodness-of-fit yardstick for a single pre-chosen cell (with the caveat of F5). It is not the noise
of a comparison between two cells scored against the same data: the data's sampling noise is common to all cells, and
with N-star sCMDs the model noise is what differs. `posterior.py:289-304` then (i) keeps every (run, age) whose best
cell is below mean + 3 sd, (ii) weights it by the null's KDE density at its KS. The density is NOT monotone in KS: it
peaks at the null mode, so a cell at z = -1.5 gets less weight than one at z = 0. With many cells, the weight is
dominated by counting: share of strict weight by z band (z < 0 / 0-1 / 1-2 / 2-3): NGC 4147 W 0.02/0.14/0.48/0.36;
M55 0/0.05/0.49/0.46; M30 0/0/0.27/0.74; NGC 6362 0/0.30/0.49/0.21; NGC 5053 0/0.01/0.13/0.86; 47 Tuc DSEP4 0/0/0/1.00;
M15 DSEP4 0/0/0/1.00. Equal weights within 3 sd give nearly the same ages (age_uniform_k3 - age_k3: -0.14 to +0.41 Gyr,
`A5_work/separation_v2.log`), so the KDE shape hardly matters; the 3-sd cut and the number of passing (run, age) cells
per age (the MC prior volume) set the posterior. A monotone, Ying-like rule (all cells, Gaussian in KS above the best,
sigma = null sd/sqrt2) gives NGC 4147 W 12.82 (strict 13.89), NGC 5466 10.92 (11.36), NGC 5053 12.89 (13.27), NGC 6362
12.52 (12.47), M55 15.70 (15.47), M30 16.36 (16.36), M15 W grid 15.60 (15.55), 47 Tuc W 11.89 (11.87).
Effect on ages: for small-N clusters the posterior is close to "the age range over which some MC set fits within the
noise", weighted by how many MC sets do; widths 0.8-1.7 Gyr. The choice of rule moves NGC 4147 W by ~1 Gyr toward Ying
but leaves M55, M30, M15 W and NGC 6362 essentially unchanged (F8).
Fix/test: weight by a monotone function of KS that reflects the noise of a model comparison (e.g. a Gaussian in
KS - KS_best with the sd of KS differences under data resampling, `A5_work/a5_diff_noise.py`, F7), with the model noise
removed by K x N sCMDs.

### F7 (high): measured — the noise of a model COMPARISON is 3-10x smaller than the null sd (NGC 4147 W)
`A5_work/a5_diff_noise.py NGC4147_W` -> `A5_work/diff_noise_NGC4147_W.csv/.log`: the grid's best cell at each age, scored
one-sample against a 20 x N sCMD (model noise removed, CRN seed) on 40 bootstrap resamples (with replacement) of the
observed fit stars; and two-sample (our N-star design) with 6 common seeds on the fixed data.

| age | KS grid | data-boot sd of KS(cell) | mean KS(cell)-KS(12.1) | sd of that difference | z of difference | 2-sample seed sd |
|---|---|---|---|---|---|---|
| 11.0 | 0.0207 | 0.0046 | +0.0079 | 0.0012 | 6.6 | 0.0026 |
| 12.0 | 0.0133 | 0.0041 | +0.0004 | 0.0005 | 0.8 | 0.0016 |
| 12.1 (best) | 0.0126 | 0.0043 | 0 | 0 | - | 0.0010 |
| 13.0 | 0.0170 | 0.0040 | +0.0034 | 0.0008 | 4.2 | 0.0014 |
| 14.0 | 0.0202 | 0.0046 | +0.0046 | 0.0013 | 3.5 | 0.0019 |
| 15.0 | 0.0192 | 0.0048 | +0.0027 | 0.0012 | 2.3 | 0.0042 |
| 16.0 | 0.0181 | 0.0037 | +0.0034 | 0.0016 | 2.1 | 0.0026 |
| 17.0 | 0.0212 | 0.0027 | +0.0095 | 0.0029 | 3.3 | 0.0106 |

(null sd 0.0053.) The data noise of a single cell (0.004-0.005) is close to the null sd, but it is almost entirely common
to all cells: the difference between two cells has sd 0.0005-0.0016 (0.1-0.3 null sd). So a difference of 0.0034 that
the strict rule treats as 0.6 sd ("equally good") is a 2-4 sigma preference. With our N-star sCMDs the model noise per
cell (seed sd 0.001-0.004, up to 0.011 at 17 Gyr) is as large as these differences, so the grid cannot resolve them; with
K x N sCMDs it could. Caveats: fixed (mu, E) per cell (refitting them per resample would shrink differences a little);
one run per age (the best by the grid), so this is not the marginal over MC sets; bootstrap with duplicates biases the KS
level up (~+0.004) but not the differences much. Within those caveats: in NGC 4147 the W landscape has a minimum at
12.0-12.1 Gyr, 13-14 Gyr worse at 3.5-4 sigma, and a second shallow minimum at 15-16.5 Gyr (2 sigma; consistent with
`tests/onesample/`: best of 20 cells one-sample 12.0 Gyr 0.0154, 13.0 0.0200, 14.0 0.0207, 16.0 0.0171, 16.5 0.0169).
Effect: the statistics as applied discard real age information in small-N clusters; posterior widths of 1.2-1.7 Gyr
(NGC 4147, 5053, 6362, M55) are mostly this, not the MC physics. The same correction would sharpen W's old secondary
minimum too, so it does not by itself bring W to Ying's ages.
Fix: (1) K x N-star (K >= 20) sCMDs for scoring (one-sample, like Ying's 4e6 points), (2) a likelihood-like weight from
the distribution of KS differences under data resampling (or a parametric bootstrap that refits (mu, E) for every
resample), (3) keep the null only as an absolute goodness-of-fit check of the best fits.

### F8 (high, the key result of part 3): what separates the fits that agree with the reference from those that do not
`A5_work/a5_separation.py` -> `separation_v2.csv`, `separation_v2_summary.csv`, `separation_v2.log`. Groups: agree = 47 Tuc
DSEP4 (t = -0.04), 47 Tuc W (+0.11), NGC 5466 W (-0.42), NGC 6791 W14feh vs DSEP3 New (-0.15), NGC 4147 yingiso (+0.07);
disagree = NGC 4147 W (+0.84), M55 W (+2.46), M30 W (+5.67), M15 W Ying box (+5.92), M15 W grid (+3.72), NGC 6362 W
(+0.53); t = (age - ref)/sqrt(sd^2 + sd_ref^2). (Note: NGC 4147 W and NGC 6362 disagree by < 1 combined sigma; the strong
disagreements are M55, M30, M15 W, all W.) Other: NGC 5053 W (+0.08 vs published; his file gives ~12.0), M15 DSEP4
(+1.92 box / +0.63 grid), M15 yingiso (-0.94 / -1.96).

Diagnostics that do NOT separate (Spearman rho with |t| over the 16 fits in brackets): N fit stars (agree 1180-47418,
disagree 4203-32085; +0.19), null sd (-0.11), best z (+0.29), median run best z (+0.04), fraction of runs passing 3 sd
(agree 0.017-0.61, disagree 0.005-0.72; -0.07), fraction of cells passing (-0.07), effective number of runs (-0.07),
valley width z < 1 / z < 2 (-0.19 / -0.17), share of weight on any box edge (agree 0.10-0.51, disagree 0.03-0.60; +0.05),
on mu edges (0.00), on E edges (+0.05), age-[Fe/H] and age-mixing-length correlations (+0.32 / +0.13), the rule change
(Gaussian minus strict, +0.19; uniform minus strict, -0.44 i.e. wrong sign). **Small N, the null width, the passing
fractions and the edge pile-ups are common to both groups: they are not what makes a fit disagree.** The cleanest proof is
the one-change test NGC 4147 W vs NGC 4147 yingiso: same data, same N (4203), same null (0.0154/0.0155 +- 0.0053), same
rule, same box -> 13.89 +- 1.59 vs 12.55 +- 0.79 (Ying 12.48).

Diagnostics that DO separate (all describe the old side of the KS-vs-age profile, i.e. the isochrones' response, not the
statistic): z at best age + 3 Gyr: agree 2.17, 5.06, 1.72 (NGC 5466, 6791 W14feh, 4147 yingiso; 47 Tuc beyond the grid)
vs disagree 0.57, 0.73 (NGC 4147 W, 6362; M55/M30/M15 W have no ages 3 Gyr above their best) -> clean split at ~1.2;
old_contrast (min z at >= best + 2 Gyr minus best z): agree 1.24-2.21 vs disagree 0.05-0.90 -> clean; z at the oldest grid
age: agree 3.3-10.8 (except 4147 yingiso 1.8) vs disagree 0.33-2.52 -> clean without 4147 yingiso; strict weight in the
top 1 Gyr of the grid: agree 0.000-0.038 vs disagree 0.007-1.00 (rho +0.56); age shift when the grid top is lowered by
1 Gyr: agree <= 0.05 Gyr vs disagree 0.03-0.85 Gyr (rho +0.43; M55 0.60, M30 0.56, M15 W grid 0.85, NGC 4147 W 0.41);
best-fit age minus reference (rho +0.54); weighted age-mu / age-E correlations (agree -0.73 to -0.94 / -0.80 to +0.05;
disagree -0.04 to -0.93 / -0.47 to +0.47; rho +0.57 / +0.60: in the disagreeing W fits age no longer trades against
distance, i.e. the age is not being set by the turnoff-luminosity/distance degeneracy but pushed to the ceiling).
Effect/interpretation: in every strongly disagreeing fit (M55, M30, M15 W) the best fit sits at or within 0.3 Gyr of the
age ceiling (17.0, 16.7 of 17.0, 15.7-16.0 of 16.0) and the strict age moves 0.56-0.85 Gyr when the ceiling drops by
1 Gyr: those ages are set by the prior (age grid top) plus a W isochrone family that keeps improving with age. That is
an isochrone/input problem (other auditors' areas), which the statistics then cannot correct. NGC 4147 W and NGC 6362 W
are flat on the old side (z 0.6-0.7 at +3 Gyr) and their 0.5-0.8-sigma offsets come from that flatness combined with the
permissive cut (F5-F7).
Test: the strict rule with the age grid cut at 14 Gyr (`A5_work/extra.log` sec. 1): M55 15.47 -> 12.78, M30 16.36 ->
11.80, NGC 4147 W 13.89 -> 12.70, NGC 5053 13.27 -> 12.14, NGC 6362 12.47 -> 12.15, M15 W grid 15.55 -> 13.85 (M15 W Ying
box: no cell passes below 16 Gyr), while NGC 5466 11.36 -> 11.30, NGC 4147 yingiso (top 16) 12.55 -> 12.46, 47 Tuc (top
already 14) and M15 yingiso 12.57 -> 12.49 barely move -> the disagreeing ages are ceiling-driven; quoting them without
the profile is misleading (a 14-Gyr cap is not a fix: it just replaces one prior edge with another).

### F9 (medium): large-N clusters (M15, 47 Tuc) are systematics-limited: the strict posterior rests on a handful of runs
Best z: M15 DSEP4 (Ying box) +2.53, M15 W box +2.26, 47 Tuc DSEP4 +2.17, 47 Tuc W +1.44 (all other clusters -1.1 to
+1.2); the median run's best z is 6-9 for these fits. Passing runs: M15 DSEP4 box 12 of 500 (2.4 %), M15 W box 5 of 988
(0.5 %), 47 Tuc DSEP4 17 of 995 (1.7 %), 47 Tuc W 36 of 687 (5.2 %); at k = 2 no M15 or 47 Tuc DSEP4 cell passes at all.
Effective number of runs (1/sum w_run^2): 11.0, 2.9, 10.4, 19.8; the top 5 runs carry 55 %, 100 %, 62 %, 37 % of the weight
(`a5_stats.log` blocks 1 and 4). 100 % of the weight sits at z = 2-3 in all three DSEP4/W-box fits, where the null density
falls steeply, so the weight is effectively a steep monotone function of KS (unlike the small-N fits, F6).
Interpretation: with 32-47k stars, the model-data mismatch that no MC set removes (e.g. the observed MS being 0.003-0.009
mag wider than the sCMDs, CONTEXT "Known issues"; AST errors underestimated per Ying sec. 2D-KS) exceeds the sampling
noise, so the 3-sd cut selects "the few least-wrong runs". The quoted sds (0.14-0.66 Gyr) then describe the spread of
those few runs, not the uncertainty; M15 DSEP4 box sd 0.18 with 12 cells is an underestimate. The 47 Tuc agreement with
Ying (11.72/11.87 vs 11.76) comes despite this; it is not evidence that the rule is calibrated at large N.
Fix/test: report best z and n_eff with every age; for large N, inflate the null (or the model errors) to absorb the
known width systematic and check the age is stable (e.g. strict ages with the cut at the 5 %, 10 % best runs); compare
M15 DSEP4 box with k = 3.5/4 (it is 12 runs at k = 3).

### F10 (medium): prior-box edges hold a large share of the weight in many fits; the edge, not the data, bounds the age
Weight on the searched box edges (strict, k = 3): M30 W 0.60 (0.59 at mu = 14.60, the box bottom), M15 W Ying box 0.44
(0.26 mu bottom, 0.33 E bottom = 0.08), M55 W 0.33 (0.25 mu bottom 13.80, 0.11 E bottom 0.08), NGC 4147 yingiso 0.51 (0.42
mu top 16.50), NGC 4147 W 0.29, NGC 5053 W 0.31, NGC 5466 W 0.20, NGC 6791 New/W14feh 0.51/0.45 (mu bottom 0.22/0.19, E top
0.31/0.27 -- the mock's true E(B-V) 0.20 IS the top edge, so this is expected there), 47 Tuc 0.10-0.12, NGC 6362 0.10,
M15 DSEP4/yingiso 0.01-0.16 (`a5_stats.log` block 4; edge definitions in `a5_stats.box_edges`). Cross-check with
`tests/edge_check.txt` (59 % at mu 14.60 for M30, 26 % at mu bottom for M55) agrees.
Age-mu correlations of the strict weight are strongly negative wherever the age is data-driven (-0.73 to -0.94 for 47 Tuc,
NGC 4147, 5053, 5466, 6362, M55, NGC 6791), so truncating mu truncates age. Direction: M55 and M30 pile at the mu BOTTOM
(closer) and at the age TOP; with corr(age, mu) < 0 a wider box would let them go even older -- both edges push the same
way, a sign of an isochrone offset (W) rather than a statistical artefact. NGC 4147 (W and yingiso) and NGC 5053/5466 pile
at the mu TOP: opening the box would make them younger.
Effect: posterior means and especially sds are truncated by the boxes; not a statistics bug, but the strict sd must not
be read as an uncertainty when > ~20 % of the weight is on an edge. Test: rerun the posterior with the box widened (needs
grid cells outside the box: only where the refined grid already extends, e.g. M15 whole grid).

### F11 (info, verified OK): on the NGC 6791 DSEP mock the statistics recover the input age with N = 1180
The NGC 6791 "New" (DSEP3 physics) and W14feh fits are fits of the DSEP mock CMD (8.3 Gyr, DM 13.28, E(B-V) 0.20; CONTEXT
update). Strict ages 8.53 +- 0.65 and 8.39 +- 0.67 (input 8.3: +0.23 and +0.09 Gyr, 0.36 and 0.13 sd); k = 1/2/3 ages
8.58/8.56/8.53 and 8.44/8.41/8.39; monotone-Gaussian rule 8.59/8.39 (`a5_stats.log`). The profile is a clean valley
(z < 1 over 7.1-10.0 / 6.8-10.0 Gyr, z at +3 Gyr 10.3 / 5.1). So when the model family contains the truth, the strict
rule is unbiased to ~0.2 Gyr at small N, albeit with a wide (0.65 Gyr) posterior; the wide small-N posteriors are a
property of the cut (F5-F7), and the large offsets elsewhere are not produced by the rule. (The mock uses Gaussian Gaia
errors and its own pipeline; AST effects and the winner's-curse size can differ.) Caveat: the mock is drawn from the same
kind of isochrone used in the "New" fit, so it does not test isochrone mismatch.

### F12 (low): percentile and sample design (NGC 4147 W, `A5_work/percentile_test.log`)
At the best cells per age (6 seeds) against a null of 100 realisations: two-sample q95 (ours) z(16 Gyr) - z(12.1) =
+0.94 sd, z(11) - z(12.1) = +1.40; two-sample q99 +2.33 / +1.54 (but unstable, F4); one-sample (20 N) q95 +1.35 / +2.96;
one-sample q99 +2.15 / +2.78; max (q100) useless with fill 0 (+/-0.0 or noise). One-sample null 0.0103 +- 0.0035 (500
realisations, `tests/onesample/null_*.csv`) vs two-sample 0.0154 +- 0.0052. Switching to Ying's one-sample design and
q99 roughly doubles the age contrast in null-sd units, but still in null-sd units (F6/F7): W's 15-17 Gyr cells stay within
~2 sd of its best, so W's NGC 4147 problem survives a pure change of statistic (README "Why NGC 4147 differs", item 4).
Recommended choice: one-sample (K >= 20) + q95-q99 with out-of-hull masking; it costs ~20x more model stars per cell.

### F13 (info): one cell per (run, age), (mu, E) profiled -- same as Ying; age-grid spacing is uniform within a fit
`posterior.py:301` keeps the lowest-KS (mu, E) per (run, age): distance and reddening are profiled (maximised), MC sets
and ages are marginalised (counted). Ying does the same (gp_minimize per (run, age), `vorbin_chi2.py:613-633`). Within a
fit the age grid is uniform (W fits 0.1 Gyr, 8-17; M15 W 10-16; yingiso fits their own step), so the counting does not
favour any age by grid density. Mixing profiled (mu, E) with counted MC volume is a consistent choice only if every
(run, age) is equally able to reach the box; edge pile-ups (F10) break that. Low severity.

### F14 (info): stage-2 KDE keep-12 + ks_refine
Stage 2 (KDE Jensen-Shannon, `stats.py:86-94`, bandwidth 0.15) passes 12 cells per (run, age) (setup `keep: 12`) to the
2D KS; `scmd_tb/ks_refine/refine.py` (header lines 1-25) then does an 8-neighbour descent on the 2D-KS surface (mu step
0.01, E step 0.001), seeded from the previous age's optimum and the kept cells. This fixes the documented stage-2 miss
(memory note scmd-stage2-misses-ks-minimum: m15_final run 10392 13.6 Gyr, kept cells 0.050-0.084 vs 0.0150 found by
refinement). Verified here: every best cell's KS is replayed exactly by the CRN seed (F4). Remaining issue: the descent
minimises a noisy CRN surface and adds to the winner's curse of F5; and a local descent can stop in a noise minimum, which
widens the per-(run, age) scatter. Not a bias in age by itself.

### F7b (addendum to F7): M55 W, same test (`A5_work/diff_noise_M55_W.log`, null sd 0.0045)
Best cell per age vs the 17.0 Gyr best (run 20441, mu 13.80, E 0.080 -- box corner): mean KS difference (sd of the
difference over 40 data resamples) 11.0: +0.0087 (0.0035), 12.0: +0.0113 (0.0042), 13.0: +0.0104 (0.0044), 14.0: +0.0091
(0.0044), 15.0: +0.0032 (0.0029), 16.0: +0.0008 (0.0017). Here the comparison noise is larger (0.65-1.0 null sd: the best
cells at different ages are different runs at different (mu, E), so less of the data noise cancels), and Ying's 12.2 Gyr
is disfavoured at ~2.7 sigma against W's 17 Gyr corner fit even with the sharper yardstick. **So for M55 the statistics are
not what drives the old age: W's best M55 fits are genuinely at the age ceiling and box corner.** For NGC 4147 a sharper
yardstick would move W toward ~12 Gyr (F7); for M55 it would not.

### F15 (info/low): common random numbers
Every cell is drawn from RandomState(crn_seed) (setup `crn_seed`, e.g. 20261025 for M30), so within a (run, age) the
(mu, E) surface is smooth (good for the descent) and the noise pattern is shared across cells. Measured benefit for
comparisons is modest: for NGC 4147 W the sd over 6 seeds of KS(age) - KS(best age) with common seeds is 0.0009-0.0036
vs per-cell seed sd 0.0010-0.0042 (`diff_noise_NGC4147_W.log`, columns two_diff_vs_best_sd_same_seed vs two_sd_seeds);
for M55 0.0034-0.0055 vs 0.0025-0.0064. CRN does not remove the winner's curse (F5): a single seed's pattern can favour
some (mu, E, age) systematically, and the grid then selects it. A seed-to-seed rerun of the strict posterior (2-3 crn
seeds for a small-N cluster) would show how much of each posterior is one seed's pattern; with K x N sCMDs the issue
disappears.

### F7c (addendum to F7): NGC 5466 W, same test (`A5_work/diff_noise_NGC5466_W.log`, null sd 0.0061)
Best cell 10.0 Gyr (grid minimum, profile best 10.0). Differences vs 10.0 (sd): 11.0 +0.0016 (0.0022), 12.0 +0.0066
(0.0021), 13.0 +0.0068 (0.0021), 14.0 +0.0114 (0.0032), 15-17 +0.0114-0.0161 (0.0032-0.0044). A sharper yardstick would
favour 10-11 Gyr and reject >= 12 Gyr at ~3 sigma: NGC 5466 W would move YOUNGER than its strict 11.36 (k = 1 already
gives 10.43; Ying 11.82). So the agreement of NGC 5466 with Ying is partly a product of the permissive cut too; sharpening
the statistic is not a one-directional "fix toward Ying".

## Summary of part 2 (implementation review), answers to the brief's questions
- ks_2d: two-sample, N_sCMD = N_obs, single quadrant (bluer & brighter), linear-interpolated sCMD ECDF, fill 0 outside the
  hull, 95th percentile. Correctly implemented; hull/percentile handling negligible at q95 (F3, F4). Differs from Ying's
  code (one-sample 4e6, bluer & fainter quadrant, out-of-hull masked, q99; paper says max) (F3).
- bootstrap.py null: fresh N-star reference (full ASTs) vs N-star realisation (resampled ASTs) at the best cell, fixed
  (mu, E): the absolute-GOF null of one cell scored once. Right size for "is this cell acceptable" except that it omits
  the grid's (mu, E) minimisation (F5); wrong yardstick for comparing cells against the same data (3-10x too wide for
  NGC 4147, ~1-1.5x for M55, ~1.5-3x for NGC 5466; F7). Scales correctly as 1/sqrt(N) (F2).
- posterior.py weigh: cut at mean + 3 sd, non-monotone null-KDE density weight, one cell per (run, age): effectively
  uniform counting of acceptable (run, age) cells for small N (F6) and "few least-wrong runs" for large N (F9).
- CRN: replay exact (F4); modest variance reduction for comparisons; does not remove selection bias (F15).
- stage 2 keep-12 + ks_refine: fixes the stage-2 miss; adds to the winner's curse (F14, F5).
- age limits: applied correctly; no weight lost or leaked (F1). Age grid ceilings, however, bound the disagreeing fits (F8).

## Summary of part 3
Small-N statistical choices make posteriors WIDE (permissive cut: winner's-curse bias 1.3-1.8 null sd in NGC 4147/5053/
6362; null sd 3-10x wider than the comparison noise; counting cells) but do not explain which fits disagree with Ying:
none of N, null width, passing fractions, n_eff, edge weights or the rule separates the groups, and the NGC 4147 W vs
yingiso one-change test (same statistics, 13.89 vs 12.55) shows the isochrones decide. The separating diagnostics are all
about the old-age side of the profile (z at best + 3 Gyr, old contrast, weight in the top 1 Gyr, sensitivity to the grid
ceiling): the strongly disagreeing fits (M55, M30, M15 W) are ceiling/box-corner fits of W isochrones that keep improving
with age; a sharper statistic would not move M55 toward Ying (F7b) and would move NGC 5466 away from him (F7c).
END OF REPORT
