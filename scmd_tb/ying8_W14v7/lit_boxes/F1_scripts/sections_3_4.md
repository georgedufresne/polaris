
## 3. Coverage of the new boxes by the existing grids, and the grid additions (Slurm runs: the user's decision; nothing submitted)

Coverage = area fraction of the +-3 sigma parallelogram (and of its +-2 sigma core) inside the existing refined grid, and the Gaussian prior's mass inside it (Monte Carlo, `make_boxes.py`). Additions are given as `setup.json` entries (`[start, stop, step]`, np.arange semantics as in the existing files; dm step 0.01; E at the fit's stage-1 step, refined later in 0.001 steps), for the 3-sigma flat box and for a +-4 sigma grid (needed for the prior). The grids stay rectangles (the pipeline has no sheared grid), so part of each new rectangle lies outside the parallelogram.

| fit | existing grid mu606 / E68 | cover box 3s | cover core 2s | prior mass in grid | 3-sigma: dm_grid / ebv_grid | new cells (3 sigma) | +-4 sigma: dm_grid / ebv_grid | cells per age old -> 3s / 4s |
|---|---|---|---|---|---|---|---|---|
| M15_DSEP4 | 15.30-15.60 / 0.000-0.120 | 0.48 | 0.70 | 0.81 | `[15.07, 15.715, 0.01]` / `[0.0, 0.1425, 0.005]` | dm 15.07-15.29 x E 0.000-0.140; dm 15.61-15.71 x E 0.000-0.140; dm 15.30-15.60 x E 0.125-0.140 | `[14.96, 15.815, 0.01]` / `[0.0, 0.1525, 0.005]` | 775 -> 1885 / 2666 |
| M15_W | 15.15-15.60 / 0.000-0.120 | 0.71 | 0.89 | 0.94 | `[15.07, 15.715, 0.01]` / `[0.0, 0.145, 0.01]` | dm 15.07-15.14 x E 0.000-0.140; dm 15.61-15.71 x E 0.000-0.140; dm 15.15-15.60 x E 0.130-0.140 | `[14.96, 15.815, 0.01]` / `[0.0, 0.155, 0.01]` | 598 -> 975 / 1376 |
| M15_yingiso | 15.30-15.60 / 0.000-0.120 | 0.48 | 0.70 | 0.81 | `[15.07, 15.715, 0.01]` / `[0.0, 0.1425, 0.005]` | dm 15.07-15.29 x E 0.000-0.140; dm 15.61-15.71 x E 0.000-0.140; dm 15.30-15.60 x E 0.125-0.140 | `[14.96, 15.815, 0.01]` / `[0.0, 0.1525, 0.005]` | 775 -> 1885 / 2666 |
| 47Tuc_DSEP4 | 13.15-13.55 / 0.000-0.050 | 0.75 | 0.93 | 0.96 | `[13.11, 13.595, 0.01]` / `[0.0, 0.0725, 0.005]` | dm 13.11-13.14 x E 0.000-0.070; dm 13.56-13.59 x E 0.000-0.070; dm 13.15-13.55 x E 0.055-0.070 | `[13.06, 13.685, 0.01]` / `[0.0, 0.0825, 0.005]` | 451 -> 735 / 1071 |
| 47Tuc_W | 13.15-13.55 / 0.000-0.050 | 0.75 | 0.93 | 0.96 | `[13.11, 13.595, 0.01]` / `[0.0, 0.0725, 0.005]` | dm 13.11-13.14 x E 0.000-0.070; dm 13.56-13.59 x E 0.000-0.070; dm 13.15-13.55 x E 0.055-0.070 | `[13.06, 13.685, 0.01]` / `[0.0, 0.0825, 0.005]` | 451 -> 735 / 1071 |
| M30_W | 14.60-14.90 / 0.000-0.100 | 0.59 | 0.83 | 0.89 | `[14.38, 15.085, 0.01]` / `[0.0, 0.105, 0.01]` | dm 14.38-14.59 x E 0.000-0.100; dm 14.91-15.08 x E 0.000-0.100 | `[14.26, 15.195, 0.01]` / `[0.0, 0.105, 0.01]` | 341 -> 781 / 1034 |
| M55_W | 13.80-14.10 / 0.080-0.150 | 0.50 | 0.68 | 0.73 | `[13.53, 14.185, 0.01]` / `[0.07, 0.175, 0.01]` | dm 13.53-13.79 x E 0.070-0.170; dm 14.11-14.18 x E 0.070-0.170; dm 13.80-14.10 x E 0.070-0.070; dm 13.80-14.10 x E 0.160-0.170 | `[13.42, 14.295, 0.01]` / `[0.06, 0.185, 0.01]` | 248 -> 726 / 1144 |
| NGC4147_W | 16.20-16.50 / 0.000-0.030 | 0.35 | 0.60 | 0.70 | `[16.06, 16.685, 0.01]` / `[0.0, 0.065, 0.01]` | dm 16.06-16.19 x E 0.000-0.060; dm 16.51-16.68 x E 0.000-0.060; dm 16.20-16.50 x E 0.040-0.060 | `[15.99, 16.785, 0.01]` / `[0.0, 0.075, 0.01]` | 124 -> 441 / 640 |
| NGC4147_yingiso | 16.20-16.50 / 0.000-0.030 | 0.35 | 0.60 | 0.70 | `[16.06, 16.685, 0.01]` / `[0.0, 0.065, 0.01]` | dm 16.06-16.19 x E 0.000-0.060; dm 16.51-16.68 x E 0.000-0.060; dm 16.20-16.50 x E 0.040-0.060 | `[15.99, 16.785, 0.01]` / `[0.0, 0.075, 0.01]` | 124 -> 441 / 640 |
| NGC5053_W | 16.10-16.40 / 0.000-0.030 | 0.30 | 0.54 | 0.66 | `[15.82, 16.575, 0.01]` / `[0.0, 0.055, 0.01]` | dm 15.82-16.09 x E 0.000-0.050; dm 16.41-16.57 x E 0.000-0.050; dm 16.10-16.40 x E 0.040-0.050 | `[15.71, 16.715, 0.01]` / `[0.0, 0.065, 0.01]` | 124 -> 456 / 707 |
| NGC5466_W | 15.95-16.25 / 0.000-0.030 | 0.32 | 0.47 | 0.58 | `[15.65, 16.375, 0.01]` / `[0.0, 0.055, 0.01]` | dm 15.65-15.94 x E 0.000-0.050; dm 16.26-16.37 x E 0.000-0.050; dm 15.95-16.25 x E 0.040-0.050 | `[15.56, 16.495, 0.01]` / `[0.0, 0.065, 0.01]` | 124 -> 438 / 658 |
| NGC6362_W | 14.40-14.80 / 0.050-0.100 | 0.63 | 0.96 | 0.95 | `[14.36, 14.955, 0.01]` / `[0.03, 0.115, 0.01]` | dm 14.36-14.39 x E 0.030-0.110; dm 14.81-14.95 x E 0.030-0.110; dm 14.40-14.80 x E 0.030-0.040; dm 14.40-14.80 x E 0.110-0.110 | `[14.26, 15.055, 0.01]` / `[0.02, 0.125, 0.01]` | 246 -> 540 / 880 |

## 4. Per cluster: centre, sigma, box, prior, preview

Preview columns: age mean +- sd (weighted (run, age) rows), runs with weight, weighted mean mu606 / E68 / implied mu0, weight on existing-grid edges that cut into the new box (truncation), weight on the new box's own edges and at the age ceiling. Flags (same rule for every row, production included): TRUNCATED = >= 2 % weight on a truncating grid edge (not a final number); age-ceiling = >= 5 % at the run's age ceiling; box-edge = >= 5 % on the new box's own edges (box rows). Rows (ii-a)/(ii-b) bracket the prior with the two distance ladders (one common systematic for all clusters).

### M15

- mu0 = **15.119 +- 0.072** (m_all 15.082, m_noL 15.156; sf 0.028, sys 0.05, half-split 0.037, R term 0.0101, zp 0.02; literature-only sd 0.068). E(B-V) = **0.095 +- 0.010** (L report sd 0.010; SF11 0.094, Harris 0.10, VdB24 0.101, DB2000 FIR 0.11 x 0.86 (L7 B2/D)) -> E68 = **0.1007 +- 0.0123** (DR term 0.005); mu606 centre 15.389 +- 0.079.
- Box: implied mu0 14.904-15.335, E68 0.0637-0.1377; grid rectangle mu606 15.07-15.71, E68 0.060-0.140; +-4 sigma 14.96-15.81 / 0.050-0.150. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 15.3-15.6, E 0.08-0.15.
- Prior: N(mu606 - 2.68 E68; 15.119, 0.072) x N(E68; 0.1007, 0.0123), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| M15_DSEP4 | (iii) production (yingbox E>=0.08) REPRODUCES file | 14.21 +- 0.18 | 12 | 15.552 / 0.0929 / 15.304 | 0.057 {'mu_top': 0.057} | {'mu0_high': 0.12}; ceiling 0.000 | TRUNCATED |
| M15_DSEP4 | (i) new box x grid | 14.14 +- 0.19 | 25 | 15.530 / 0.0830 / 15.308 | 0.029 {'mu_top': 0.029} | {'mu0_high': 0.161}; ceiling 0.000 | TRUNCATED box-edge |
| M15_DSEP4 | (ii) Gaussian prior | 14.19 +- 0.18 | 43 | 15.544 / 0.0949 / 15.289 | 0.022 {'mu_top': 0.022} | {'mu0_high': 0.033, 'E_low': 0.009}; ceiling 0.000 | TRUNCATED |
| M15_DSEP4 | (ii-a) prior centred on m_noL 15.156 | 14.19 +- 0.18 | 43 | 15.546 / 0.0945 / 15.293 | 0.029 {'mu_top': 0.029} | {'mu0_high': 0.043, 'E_low': 0.008}; ceiling 0.000 | TRUNCATED |
| M15_DSEP4 | (ii-b) prior centred on m_all 15.082 | 14.18 +- 0.17 | 43 | 15.542 / 0.0954 / 15.287 | 0.017 {'mu_top': 0.017} | {'mu0_high': 0.024, 'E_low': 0.01}; ceiling 0.000 |  |
| M15_DSEP4 | (ii-c) prior, sd(E68) (+) 0.02 colour term | 13.92 +- 0.41 | 43 | 15.502 / 0.0800 / 15.288 | 0.011 {'mu_top': 0.011} | {'mu0_high': 0.042, 'E_low': 0.295}; ceiling 0.000 |  |
| M15_DSEP4 | (ii-d) production cell x prior | 14.19 +- 0.18 | 43 | 15.545 / 0.0950 / 15.290 | 0.022 {'mu_top': 0.022} | {'mu0_high': 0.032, 'E_low': 0.009}; ceiling 0.000 | TRUNCATED |
| M15_W | (iii) production (yingbox mu>=15.3, E>=0.08) REPRODUCES file | 15.83 +- 0.14 | 5 | 15.319 / 0.0820 / 15.099 | 0.000  | -; ceiling 0.264 | age-ceiling |
| M15_W | (i) new box x grid | 15.70 +- 0.24 | 82 | 15.285 / 0.0688 / 15.101 | 0.000  | {'E_low': 0.17}; ceiling 0.163 | age-ceiling box-edge |
| M15_W | (ii) Gaussian prior | 15.71 +- 0.25 | 571 | 15.296 / 0.0717 / 15.103 | 0.000  | {'E_low': 0.148}; ceiling 0.184 | age-ceiling |
| M15_W | (ii-a) prior centred on m_noL 15.156 | 15.70 +- 0.25 | 571 | 15.301 / 0.0717 / 15.108 | 0.000  | {'E_low': 0.145}; ceiling 0.179 | age-ceiling |
| M15_W | (ii-b) prior centred on m_all 15.082 | 15.72 +- 0.24 | 571 | 15.290 / 0.0717 / 15.098 | 0.000  | {'E_low': 0.153}; ceiling 0.190 | age-ceiling |
| M15_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 15.66 +- 0.32 | 571 | 15.261 / 0.0579 / 15.106 | 0.002 {'mu_bottom': 0.002} | {'E_low': 0.691}; ceiling 0.175 | age-ceiling |
| M15_W | (ii-d) production cell x prior | 15.71 +- 0.25 | 571 | 15.295 / 0.0717 / 15.103 | 0.000  | {'E_low': 0.149}; ceiling 0.183 | age-ceiling |
| M15_yingiso | (iii) production (whole grid) REPRODUCES file | 12.57 +- 0.78 | 175 | 15.472 / 0.0726 / 15.277 | 0.065 {'mu_bottom': 0.026, 'mu_top': 0.039} | {'mu0_high': 0.177, 'E_low': 0.298}; ceiling 0.000 | TRUNCATED |
| M15_yingiso | (i) new box x grid | 12.36 +- 0.55 | 139 | 15.497 / 0.0814 / 15.279 | 0.019 {'mu_top': 0.019} | {'mu0_high': 0.113, 'E_low': 0.021}; ceiling 0.000 | box-edge |
| M15_yingiso | (ii) Gaussian prior | 12.50 +- 0.49 | 175 | 15.487 / 0.0873 / 15.253 | 0.008 {'mu_bottom': 0.001, 'mu_top': 0.007} | {'mu0_high': 0.019, 'E_low': 0.007}; ceiling 0.000 |  |
| M15_yingiso | (ii-a) prior centred on m_noL 15.156 | 12.41 +- 0.50 | 175 | 15.498 / 0.0880 / 15.262 | 0.013 {'mu_top': 0.013} | {'mu0_high': 0.036, 'E_low': 0.005}; ceiling 0.000 |  |
| M15_yingiso | (ii-b) prior centred on m_all 15.082 | 12.58 +- 0.49 | 175 | 15.476 / 0.0864 / 15.245 | 0.005 {'mu_bottom': 0.001, 'mu_top': 0.004} | {'mu0_high': 0.009, 'E_low': 0.011}; ceiling 0.000 |  |
| M15_yingiso | (ii-c) prior, sd(E68) (+) 0.02 colour term | 12.83 +- 0.65 | 175 | 15.442 / 0.0769 / 15.236 | 0.032 {'mu_bottom': 0.029, 'mu_top': 0.003} | {'mu0_high': 0.011, 'E_low': 0.186}; ceiling 0.000 | TRUNCATED |
| M15_yingiso | (ii-d) production cell x prior | 12.51 +- 0.49 | 175 | 15.491 / 0.0873 / 15.257 | 0.015 {'mu_bottom': 0.001, 'mu_top': 0.014} | {'mu0_high': 0.026, 'E_low': 0.008}; ceiling 0.000 |  |

### 47Tuc

- mu0 = **13.263 +- 0.051** (m_all 13.260, m_noL 13.266; sf 0.023, sys 0.04, half-split 0.003, R term 0.0030, zp 0.02; literature-only sd 0.046). E(B-V) = **0.028 +- 0.010** (L report sd 0.007; SF11 0.028, SFD x 0.86-0.88 0.028, Gratton2003 spectroscopic 0.024, Na D 0.020, Harris 0.04 (L8 5e)) -> E68 = **0.0297 +- 0.0118** (DR term 0.005); mu606 centre 13.343 +- 0.060.
- Box: implied mu0 13.111-13.415, E68 0.0000-0.0650; grid rectangle mu606 13.11-13.59, E68 0.000-0.070; +-4 sigma 13.06-13.68 / 0.000-0.080. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 13.15-13.45, E 0.0-0.05.
- Prior: N(mu606 - 2.68 E68; 13.263, 0.051) x N(E68; 0.0297, 0.0118), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| 47Tuc_DSEP4 | (iii) production (D17 mu<=13.45) REPRODUCES file | 11.72 +- 0.66 | 17 | 13.390 / 0.0202 / 13.335 | 0.000  | -; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (i) new box x grid | 11.23 +- 0.84 | 29 | 13.431 / 0.0285 / 13.355 | 0.030 {'E_top': 0.03} | {'mu0_high': 0.07}; ceiling 0.000 | TRUNCATED box-edge |
| 47Tuc_DSEP4 | (ii) Gaussian prior | 11.64 +- 0.70 | 30 | 13.399 / 0.0244 / 13.334 | 0.002 {'E_top': 0.002} | {'mu0_high': 0.003}; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (ii-a) prior centred on m_noL 13.266 | 11.62 +- 0.70 | 30 | 13.401 / 0.0246 / 13.335 | 0.002 {'E_top': 0.002} | {'mu0_high': 0.003}; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (ii-b) prior centred on m_all 13.260 | 11.67 +- 0.70 | 30 | 13.398 / 0.0242 / 13.333 | 0.002 {'E_top': 0.002} | {'mu0_high': 0.003}; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (ii-c) prior, sd(E68) (+) 0.02 colour term | 11.85 +- 0.76 | 30 | 13.382 / 0.0206 / 13.327 | 0.004 {'E_top': 0.004} | {'mu0_high': 0.003}; ceiling 0.000 |  |
| 47Tuc_DSEP4 | (ii-d) production cell x prior | 11.65 +- 0.70 | 30 | 13.399 / 0.0243 / 13.334 | 0.002 {'E_top': 0.002} | {'mu0_high': 0.005}; ceiling 0.000 |  |
| 47Tuc_W | (iii) production (D17 mu<=13.45) REPRODUCES file | 11.87 +- 0.61 | 36 | 13.383 / 0.0244 / 13.318 | 0.000  | -; ceiling 0.000 |  |
| 47Tuc_W | (i) new box x grid | 11.64 +- 0.73 | 42 | 13.403 / 0.0282 / 13.328 | 0.016 {'E_top': 0.016} | -; ceiling 0.000 |  |
| 47Tuc_W | (ii) Gaussian prior | 11.88 +- 0.55 | 42 | 13.383 / 0.0259 / 13.314 | 0.002 {'E_top': 0.002} | -; ceiling 0.000 |  |
| 47Tuc_W | (ii-a) prior centred on m_noL 13.266 | 11.87 +- 0.55 | 42 | 13.384 / 0.0261 / 13.315 | 0.002 {'E_top': 0.002} | -; ceiling 0.000 |  |
| 47Tuc_W | (ii-b) prior centred on m_all 13.260 | 11.90 +- 0.55 | 42 | 13.382 / 0.0257 / 13.313 | 0.002 {'E_top': 0.002} | -; ceiling 0.000 |  |
| 47Tuc_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 11.99 +- 0.63 | 42 | 13.373 / 0.0239 / 13.309 | 0.004 {'E_top': 0.004} | -; ceiling 0.000 |  |
| 47Tuc_W | (ii-d) production cell x prior | 11.90 +- 0.55 | 42 | 13.384 / 0.0258 / 13.315 | 0.002 {'E_top': 0.002} | -; ceiling 0.000 |  |

### M30

- mu0 = **14.601 +- 0.085** (m_all 14.548, m_noL 14.653; sf 0.040, sys 0.05, half-split 0.052, R term 0.0048, zp 0.02; literature-only sd 0.083). E(B-V) = **0.045 +- 0.010** (L report sd 0.010; SF11 0.044, SFD 0.051, DB2000 0.05, Sandquist1999 0.052, Cerny2020 0.04 (L4 B2/D)) -> E68 = **0.0477 +- 0.0112** (DR term 0.003); mu606 centre 14.728 +- 0.090.
- Box: implied mu0 14.345-14.856, E68 0.0142-0.0812; grid rectangle mu606 14.38-15.08, E68 0.010-0.085; +-4 sigma 14.26-15.19 / 0.000-0.095. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 14.6-14.9, E 0.0-0.1.
- Prior: N(mu606 - 2.68 E68; 14.601, 0.085) x N(E68; 0.0477, 0.0112), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| M30_W | (iii) production (whole grid) REPRODUCES file | 16.36 +- 0.39 | 159 | 14.610 / 0.0100 / 14.583 | 0.587 {'mu_bottom': 0.587} | {'E_low': 0.79}; ceiling 0.044 | TRUNCATED |
| M30_W | (i) new box x grid | 16.43 +- 0.36 | 68 | 14.620 / 0.0194 / 14.568 | 0.322 {'mu_bottom': 0.322} | {'E_low': 0.166}; ceiling 0.046 | TRUNCATED box-edge |
| M30_W | (ii) Gaussian prior | 16.46 +- 0.34 | 159 | 14.625 / 0.0223 / 14.566 | 0.256 {'mu_bottom': 0.256} | {'E_low': 0.159}; ceiling 0.045 | TRUNCATED |
| M30_W | (ii-a) prior centred on m_noL 14.653 | 16.44 +- 0.35 | 159 | 14.628 / 0.0219 / 14.569 | 0.207 {'mu_bottom': 0.207} | {'E_low': 0.175}; ceiling 0.042 | TRUNCATED |
| M30_W | (ii-b) prior centred on m_all 14.548 | 16.48 +- 0.33 | 159 | 14.623 / 0.0227 / 14.562 | 0.299 {'mu_bottom': 0.299} | {'E_low': 0.143}; ceiling 0.048 | TRUNCATED |
| M30_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 16.38 +- 0.37 | 159 | 14.614 / 0.0131 / 14.579 | 0.483 {'mu_bottom': 0.483} | {'E_low': 0.644}; ceiling 0.044 | TRUNCATED |
| M30_W | (ii-d) production cell x prior | 16.46 +- 0.34 | 159 | 14.625 / 0.0223 / 14.565 | 0.269 {'mu_bottom': 0.269} | {'E_low': 0.158}; ceiling 0.045 | TRUNCATED |

### M55

- mu0 = **13.531 +- 0.071** (m_all 13.509, m_noL 13.553; sf 0.038, sys 0.05, half-split 0.022, R term 0.0120, zp 0.02; literature-only sd 0.067). E(B-V) = **0.113 +- 0.012** (L report sd 0.012; SF11 0.117, Alves2014 NIR 0.097, Olech1999 RRab 0.11, Richter1999 Stromgren 0.11, Cerny2020 0.12 (L3 B3)) -> E68 = **0.1198 +- 0.0136** (DR term 0.002); mu606 centre 13.852 +- 0.079.
- Box: implied mu0 13.319-13.742, E68 0.0788-0.1607; grid rectangle mu606 13.53-14.18, E68 0.075-0.165; +-4 sigma 13.42-14.29 / 0.065-0.175. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 13.8-14.1, E 0.08-0.15.
- Prior: N(mu606 - 2.68 E68; 13.531, 0.071) x N(E68; 0.1198, 0.0136), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| M55_W | (iii) production (whole grid) REPRODUCES file | 15.47 +- 1.20 | 452 | 13.850 / 0.0876 / 13.615 | 0.329 {'mu_bottom': 0.255, 'mu_top': 0.008, 'E_bottom': 0.107} | {'mu0_high': 0.07}; ceiling 0.023 | TRUNCATED |
| M55_W | (i) new box x grid | 15.69 +- 0.88 | 423 | 13.837 / 0.0874 / 13.603 | 0.337 {'mu_bottom': 0.271, 'E_bottom': 0.11} | {'mu0_high': 0.01}; ceiling 0.024 | TRUNCATED |
| M55_W | (ii) Gaussian prior | 16.05 +- 0.70 | 452 | 13.834 / 0.0955 / 13.578 | 0.219 {'mu_bottom': 0.214, 'E_bottom': 0.013} | -; ceiling 0.038 | TRUNCATED |
| M55_W | (ii-a) prior centred on m_noL 13.553 | 16.00 +- 0.74 | 452 | 13.838 / 0.0953 / 13.582 | 0.191 {'mu_bottom': 0.184, 'E_bottom': 0.014} | {'mu0_high': 0.001}; ceiling 0.035 | TRUNCATED |
| M55_W | (ii-b) prior centred on m_all 13.509 | 16.09 +- 0.67 | 452 | 13.831 / 0.0958 / 13.574 | 0.246 {'mu_bottom': 0.242, 'E_bottom': 0.012} | -; ceiling 0.042 | TRUNCATED |
| M55_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 15.95 +- 0.70 | 452 | 13.825 / 0.0901 / 13.583 | 0.362 {'mu_bottom': 0.339, 'E_bottom': 0.058} | -; ceiling 0.032 | TRUNCATED |
| M55_W | (ii-d) production cell x prior | 16.06 +- 0.69 | 452 | 13.836 / 0.0955 / 13.580 | 0.208 {'mu_bottom': 0.202, 'E_bottom': 0.014} | -; ceiling 0.039 | TRUNCATED |

### NGC4147

- mu0 = **16.292 +- 0.075** (m_all 16.265, m_noL 16.319; sf 0.044, sys 0.05, half-split 0.027, R term 0.0022, zp 0.02; literature-only sd 0.072). E(B-V) = **0.021 +- 0.010** (L report sd 0.005; SF11 0.022 (ACS field), SFD 0.026, VdB24 0.024, Harris 0.02 (L1 B4)) -> E68 = **0.0223 +- 0.0118** (DR term 0.005); mu606 centre 16.351 +- 0.081.
- Box: implied mu0 16.067-16.516, E68 0.0000-0.0575; grid rectangle mu606 16.06-16.68, E68 0.000-0.060; +-4 sigma 15.99-16.78 / 0.000-0.070. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 16.2-16.5, E 0.0-0.03.
- Prior: N(mu606 - 2.68 E68; 16.292, 0.075) x N(E68; 0.0223, 0.0118), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC4147_W | (iii) production (whole grid) REPRODUCES file | 13.89 +- 1.59 | 554 | 16.392 / 0.0080 / 16.371 | 0.154 {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_top': 0.006} | -; ceiling 0.015 | TRUNCATED |
| NGC4147_W | (i) new box x grid | 13.89 +- 1.59 | 554 | 16.392 / 0.0080 / 16.371 | 0.154 {'mu_bottom': 0.006, 'mu_top': 0.144, 'E_top': 0.006} | -; ceiling 0.015 | TRUNCATED |
| NGC4147_W | (ii) Gaussian prior | 14.52 +- 1.46 | 554 | 16.360 / 0.0112 / 16.330 | 0.034 {'mu_bottom': 0.002, 'mu_top': 0.026, 'E_top': 0.008} | -; ceiling 0.020 | TRUNCATED |
| NGC4147_W | (ii-a) prior centred on m_noL 16.319 | 14.14 +- 1.45 | 554 | 16.382 / 0.0118 / 16.350 | 0.057 {'mu_bottom': 0.001, 'mu_top': 0.048, 'E_top': 0.01} | -; ceiling 0.013 | TRUNCATED |
| NGC4147_W | (ii-b) prior centred on m_all 16.265 | 14.88 +- 1.42 | 554 | 16.339 / 0.0106 / 16.311 | 0.022 {'mu_bottom': 0.003, 'mu_top': 0.013, 'E_top': 0.007} | -; ceiling 0.029 | TRUNCATED |
| NGC4147_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 14.71 +- 1.39 | 554 | 16.346 / 0.0081 / 16.324 | 0.023 {'mu_bottom': 0.002, 'mu_top': 0.017, 'E_top': 0.005} | -; ceiling 0.021 | TRUNCATED |
| NGC4147_W | (ii-d) production cell x prior | 14.54 +- 1.45 | 554 | 16.360 / 0.0111 / 16.331 | 0.051 {'mu_bottom': 0.003, 'mu_top': 0.042, 'E_top': 0.008} | -; ceiling 0.020 | TRUNCATED |
| NGC4147_yingiso | (iii) production (whole grid) REPRODUCES file | 12.55 +- 0.79 | 323 | 16.469 / 0.0100 / 16.442 | 0.425 {'mu_top': 0.423, 'E_top': 0.008} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (i) new box x grid | 12.55 +- 0.79 | 323 | 16.469 / 0.0100 / 16.442 | 0.425 {'mu_top': 0.423, 'E_top': 0.008} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii) Gaussian prior | 12.90 +- 0.89 | 323 | 16.440 / 0.0142 / 16.402 | 0.153 {'mu_top': 0.145, 'E_top': 0.017} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii-a) prior centred on m_noL 16.319 | 12.76 +- 0.83 | 323 | 16.451 / 0.0146 / 16.412 | 0.194 {'mu_top': 0.187, 'E_top': 0.017} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii-b) prior centred on m_all 16.265 | 13.07 +- 0.96 | 323 | 16.428 / 0.0137 / 16.391 | 0.108 {'mu_top': 0.1, 'E_top': 0.015} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii-c) prior, sd(E68) (+) 0.02 colour term | 13.07 +- 0.96 | 323 | 16.426 / 0.0111 / 16.396 | 0.112 {'mu_top': 0.106, 'E_top': 0.013} | -; ceiling 0.000 | TRUNCATED |
| NGC4147_yingiso | (ii-d) production cell x prior | 12.93 +- 0.90 | 323 | 16.445 / 0.0143 / 16.406 | 0.262 {'mu_top': 0.257, 'E_top': 0.017} | -; ceiling 0.000 | TRUNCATED |

### NGC5053

- mu0 = **16.131 +- 0.103** (m_all 16.068, m_noL 16.195; sf 0.060, sys 0.05, half-split 0.064, R term 0.0016, zp 0.02; literature-only sd 0.101). E(B-V) = **0.015 +- 0.010** (L report sd 0.004; SF11 0.0149 (ACS field), Harris 0.01, VdB24 0.016, Nemec 0.018 (L5 sect. 4)) -> E68 = **0.0159 +- 0.0108** (DR term 0.002); mu606 centre 16.174 +- 0.107.
- Box: implied mu0 15.823-16.440, E68 0.0000-0.0483; grid rectangle mu606 15.82-16.57, E68 0.000-0.050; +-4 sigma 15.71-16.71 / 0.000-0.060. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 16.1-16.4, E 0.0-0.03.
- Prior: N(mu606 - 2.68 E68; 16.131, 0.103) x N(E68; 0.0159, 0.0108), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC5053_W | (iii) production (whole grid) REPRODUCES file | 13.27 +- 1.68 | 549 | 16.258 / 0.0069 / 16.240 | 0.158 {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_top': 0.007} | -; ceiling 0.003 | TRUNCATED |
| NGC5053_W | (i) new box x grid | 13.27 +- 1.68 | 549 | 16.258 / 0.0069 / 16.240 | 0.158 {'mu_bottom': 0.052, 'mu_top': 0.101, 'E_top': 0.007} | -; ceiling 0.003 | TRUNCATED |
| NGC5053_W | (ii) Gaussian prior | 14.14 +- 1.55 | 549 | 16.199 / 0.0068 / 16.180 | 0.086 {'mu_bottom': 0.068, 'mu_top': 0.015, 'E_top': 0.003} | -; ceiling 0.006 | TRUNCATED |
| NGC5053_W | (ii-a) prior centred on m_noL 16.195 | 13.43 +- 1.59 | 549 | 16.243 / 0.0081 / 16.222 | 0.080 {'mu_bottom': 0.033, 'mu_top': 0.044, 'E_top': 0.004} | -; ceiling 0.003 | TRUNCATED |
| NGC5053_W | (ii-b) prior centred on m_all 16.068 | 14.68 +- 1.36 | 549 | 16.166 / 0.0059 / 16.150 | 0.125 {'mu_bottom': 0.119, 'mu_top': 0.004, 'E_top': 0.001} | -; ceiling 0.009 | TRUNCATED |
| NGC5053_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 14.28 +- 1.49 | 549 | 16.189 / 0.0055 / 16.175 | 0.093 {'mu_bottom': 0.079, 'mu_top': 0.012, 'E_top': 0.003} | -; ceiling 0.006 | TRUNCATED |
| NGC5053_W | (ii-d) production cell x prior | 14.15 +- 1.54 | 549 | 16.199 / 0.0067 / 16.181 | 0.100 {'mu_bottom': 0.076, 'mu_top': 0.022, 'E_top': 0.003} | -; ceiling 0.006 | TRUNCATED |

### NGC5466

- mu0 = **15.945 +- 0.096** (m_all 15.883, m_noL 16.008; sf 0.049, sys 0.05, half-split 0.062, R term 0.0016, zp 0.02; literature-only sd 0.094). E(B-V) = **0.015 +- 0.010** (L report sd 0.005; SF11 0.0149 (ACS field), VdB24 0.016, SFD 0.017-0.02, Planck 0.02, Lallement 0.01 (L6 sect. 4)) -> E68 = **0.0159 +- 0.0108** (DR term 0.002); mu606 centre 15.988 +- 0.100.
- Box: implied mu0 15.658-16.233, E68 0.0000-0.0483; grid rectangle mu606 15.65-16.37, E68 0.000-0.050; +-4 sigma 15.56-16.49 / 0.000-0.060. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 15.95-16.25, E 0.0-0.03.
- Prior: N(mu606 - 2.68 E68; 15.945, 0.096) x N(E68; 0.0159, 0.0108), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC5466_W | (iii) production (whole grid) REPRODUCES file | 11.36 +- 0.83 | 222 | 16.165 / 0.0130 / 16.130 | 0.141 {'mu_bottom': 0.008, 'mu_top': 0.113, 'E_top': 0.028} | {'mu0_high': 0.049}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (i) new box x grid | 11.37 +- 0.83 | 219 | 16.164 / 0.0132 / 16.129 | 0.122 {'mu_bottom': 0.008, 'mu_top': 0.094, 'E_top': 0.028} | {'mu0_high': 0.033}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii) Gaussian prior | 11.93 +- 0.96 | 222 | 16.099 / 0.0125 / 16.066 | 0.041 {'mu_bottom': 0.023, 'mu_top': 0.009, 'E_top': 0.01} | {'mu0_high': 0.001}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii-a) prior centred on m_noL 16.008 | 11.66 +- 0.80 | 222 | 16.128 / 0.0135 / 16.092 | 0.040 {'mu_bottom': 0.007, 'mu_top': 0.022, 'E_top': 0.013} | {'mu0_high': 0.003}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii-b) prior centred on m_all 15.883 | 12.26 +- 1.15 | 222 | 16.069 / 0.0114 / 16.038 | 0.068 {'mu_bottom': 0.058, 'mu_top': 0.003, 'E_top': 0.007} | -; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 12.00 +- 1.02 | 222 | 16.094 / 0.0114 / 16.063 | 0.054 {'mu_bottom': 0.031, 'mu_top': 0.009, 'E_top': 0.015} | {'mu0_high': 0.001}; ceiling 0.000 | TRUNCATED |
| NGC5466_W | (ii-d) production cell x prior | 11.95 +- 0.96 | 222 | 16.101 / 0.0125 / 16.068 | 0.051 {'mu_bottom': 0.027, 'mu_top': 0.015, 'E_top': 0.011} | {'mu0_high': 0.002}; ceiling 0.000 | TRUNCATED |

### NGC6362

- mu0 = **14.461 +- 0.067** (m_all 14.436, m_noL 14.487; sf 0.030, sys 0.05, half-split 0.026, R term 0.0072, zp 0.02; literature-only sd 0.064). E(B-V) = **0.068 +- 0.010** (L report sd 0.010; SF11 0.064, AF2018 RRab 0.063, KW2001 0.073, Olech2001 0.080, VdB24 maps 0.069 (L2 B4)) -> E68 = **0.0721 +- 0.0111** (DR term 0.002); mu606 centre 14.655 +- 0.074.
- Box: implied mu0 14.259-14.664, E68 0.0387-0.1055; grid rectangle mu606 14.36-14.95, E68 0.035-0.110; +-4 sigma 14.26-15.05 / 0.025-0.120. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu 14.4-14.8, E 0.05-0.1.
- Prior: N(mu606 - 2.68 E68; 14.461, 0.067) x N(E68; 0.0721, 0.0111), E68 >= 0.

| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |
|---|---|---|---|---|---|---|---|
| NGC6362_W | (iii) production (whole grid) REPRODUCES file | 12.47 +- 1.31 | 716 | 14.641 / 0.0713 / 14.450 | 0.095 {'mu_bottom': 0.003, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012} | {'mu0_low': 0.006, 'mu0_high': 0.003}; ceiling 0.000 | TRUNCATED |
| NGC6362_W | (i) new box x grid | 12.47 +- 1.30 | 711 | 14.641 / 0.0713 / 14.450 | 0.094 {'mu_bottom': 0.002, 'mu_top': 0.048, 'E_bottom': 0.036, 'E_top': 0.012} | {'mu0_low': 0.005, 'mu0_high': 0.003}; ceiling 0.000 | TRUNCATED |
| NGC6362_W | (ii) Gaussian prior | 12.35 +- 0.88 | 716 | 14.647 / 0.0719 / 14.454 | 0.013 {'mu_top': 0.006, 'E_bottom': 0.006, 'E_top': 0.001} | -; ceiling 0.000 |  |
| NGC6362_W | (ii-a) prior centred on m_noL 14.487 | 12.14 +- 0.87 | 716 | 14.664 / 0.0724 / 14.470 | 0.019 {'mu_top': 0.013, 'E_bottom': 0.006, 'E_top': 0.001} | -; ceiling 0.000 |  |
| NGC6362_W | (ii-b) prior centred on m_all 14.436 | 12.55 +- 0.89 | 716 | 14.630 / 0.0714 / 14.439 | 0.010 {'mu_top': 0.003, 'E_bottom': 0.007, 'E_top': 0.001} | -; ceiling 0.000 |  |
| NGC6362_W | (ii-c) prior, sd(E68) (+) 0.02 colour term | 12.33 +- 0.93 | 716 | 14.650 / 0.0726 / 14.455 | 0.039 {'mu_top': 0.011, 'E_bottom': 0.02, 'E_top': 0.008} | -; ceiling 0.000 | TRUNCATED |
| NGC6362_W | (ii-d) production cell x prior | 12.34 +- 0.87 | 716 | 14.646 / 0.0720 / 14.454 | 0.017 {'mu_top': 0.01, 'E_bottom': 0.007, 'E_top': 0.001} | -; ceiling 0.000 |  |

