# T6: rescored fits vs production on the same runs and ages

Strict = production rule (variant prod); prior = literature-prior primary; z = (KS - null mean) / null sd with each table's own null; zA = best z at age A. PROD = all production rows of the same 300 runs and 0.2-Gyr ages; PRODLOCAL = production rows in the 3x3 neighbourhood of each start cell.

| fit | table | null mean ± sd | best KS (z) | strict age ± sd (runs) | prior age ± sd ± MC (runs, n_eff) | z10 | z11 | z12 | z13 | z14 | z15 | z16 | z17 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| M55_W | test | 0.01264 ± 0.00454 | 0.01442 (+0.39) | 15.42 ± 1.40 (135)*‡ | 16.12 ± 0.73 ± 0.09 (135, 46)*‡ | 9.3 | 1.7 | 1.7 | 2.3 | 2.0 | 1.4 | 1.0 | 0.4 |
| M55_W | PROD | 0.01258 ± 0.00447 | 0.01406 (+0.33) | 15.40 ± 1.43 (133)*‡ | 16.13 ± 0.74 ± 0.09 (133, 46)*‡ | 9.3 | 1.7 | 1.6 | 2.2 | 2.0 | 1.4 | 0.9 | 0.3 |
| M55_W | PRODLOCAL | 0.01258 ± 0.00447 | 0.01406 (+0.33) | 15.40 ± 1.43 (133)*‡ | 16.13 ± 0.74 ± 0.09 (133, 46)*‡ | 9.3 | 1.7 | 1.6 | 2.2 | 2.0 | 1.4 | 0.9 | 0.3 |
| M55_Y | test | 0.01265 ± 0.00451 | 0.01199 (-0.15) | 12.32 ± 1.51 (112) | 13.75 ± 1.43 ± 0.22 (112, 22)‡ | 0.3 | 0.2 | 0.0 | 0.6 | 0.8 | 0.8 | 1.3 | — |
| M55_Y | PROD | 0.01248 ± 0.00444 | 0.01183 (-0.15) | 12.30 ± 1.49 (111) | 13.69 ± 1.41 ± 0.21 (111, 23)‡ | 0.3 | 0.2 | 0.1 | 0.6 | 0.8 | 0.8 | 1.2 | — |
| M55_Y | PRODLOCAL | 0.01248 ± 0.00444 | 0.01183 (-0.15) | 12.30 ± 1.49 (111) | 13.72 ± 1.41 ± 0.22 (111, 23)‡ | 0.3 | 0.2 | 0.1 | 0.6 | 0.8 | 0.8 | 1.2 | — |

Test minus PROD (same runs and ages):

- M55_W: strict +0.02 Gyr, prior -0.00 Gyr (vs PRODLOCAL -0.00); best z +0.39 vs +0.33; z12 +1.7 vs +1.6; z16 +1.0 vs +0.9
- M55_Y: strict +0.02 Gyr, prior +0.05 Gyr (vs PRODLOCAL +0.03); best z -0.15 vs -0.15; z12 +0.0 vs +0.1; z16 +1.3 vs +1.2
