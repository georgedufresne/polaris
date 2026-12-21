# compare/emu_h8: CONF1DENCE-H (H v1.4, flow matching) on M30 (2026-12-19/20)

The isochrones are made in `emul_W14/gc_h8` (README there). The backbone and masses are those of W ext + v8. Each point
is the median of 32 independent H draws, generated on GPUs at Ying's Z.

## Result on the fine-mass DSEP4 sets

The comparison is `compare_h8.py`, giving `compare_h8.txt` and `compare_h8.png`. It uses Ying's box, the M30_WVC
setup, and the 50 sets that every fit kept.

| isochrones | posterior (Gyr) | weight >= 14.5 Gyr | best KS at the published age minus DSEP4 (median) |
|---|---|---|---|
| W production (age head v7), our Z | 15.46 +- 1.54 | 85 % | +0.0065 |
| W, age head v8 only, our Z | 12.96 +- 1.52 | 17 % | +0.0029 |
| W ext + v8, our Z | 12.63 +- 1.18 | 8 % | +0.0007 |
| H + v8 (32-draw median), Ying's Z | 12.49 +- 0.99 | 4 % | +0.0008 |
| DSEP4 real tracks, Ying's Z | 12.49 +- 0.72 | 0 % | 0 |
| Ying's isochrones | 12.34 +- 0.54 | 0 % | |

The W ext + v8 fit at Ying's Z on the same sets (M30_W8S) is the cleanest H-vs-W pair. Its bootstrap was waiting for
CPUs on 12-20.

## H draw spread (`draw_spread.py`, `draw_spread.txt`)

Set 20012 at 12 Gyr, 32 raw draws per point:
- **Main sequence and turnoff (EEP 300-470).** The draws scatter by 0.3-0.6 mdex in log L and 0.1 mdex in log Teff.
  The median's expected noise is 0.06-0.12 mdex, and the jitter in the file is 0.08-0.14 mdex. This is as on the
  model card.
- **SGB and RGB (EEP 520-800).** The draws scatter by 3-18 mdex in log L and 0.7-1.4 mdex in log Teff. The median
  noise is 0.6-4 mdex, and the jitter in the file is 0.9-3.6 mdex. This is 10-50 times W's smoothness. The card quotes
  draw spreads only for the lower main sequence and the turnoff.
- **Options.**
  - Shared draws per isochrone: the same 32 x0 for every point, so each draw is a smooth curve. Same cost.
  - More draws: the noise goes down as 1/sqrt(N).
  - The central prediction, which the user ruled out for H.

## Why the age head moves the age (`why_counts.py`, `why_counts.txt`; see the caveat at its top)

The age head sets the mass at each point; the flow sets the position. With the same flow and the same Z, going from
head v7 to head v8:
- the best (mu, E) cells stay the same at every age (agehead_v8 scan);
- the post-turnoff mass span rises by 1.5 % at 12 Gyr and 8 % at 16 Gyr;
- the post-turnoff to upper-MS count ratio rises by 2 % at 12 Gyr and 6 % at 16 Gyr.

The H model card notes that 0.2 % mass errors move post-turnoff counts by several percent.

## Figures (2026-12-20; user: "isochrone / sCMD comparisons for H vs W ext vs dsep4 of examples that work well ... how noisy the RGB actually is")

- `h_vs_w_iso.png` (`h_vs_w_figs.py`). The example sets are 21098, 20201 and 20264: those whose worst model fits best
  at 11.4-13.6 Gyr in Ying's box. H, W ext and DSEP4 are drawn at H's best cell.
  - **H vs W ext on the RGB.** H's point-to-point jitter is 0.1-0.2 mmag in colour and 2.7-4.6 mmag in F606W (along
    the branch). W ext's is 0.01 / 0.17. The observed RGB colour spread about the fiducial is 10-19 mmag. H - W ext
    in RGB colour is +0.3, +0.05 and -0.13 mmag in the median (rms 0.2-0.65).
  - **On the SGB** the H - W ext residuals reach about +-5 mmag in colour and +-10 mmag in F606W.
  - **DSEP4 - W ext** in RGB colour at fixed F606W is +20, -15 and +5 mmag on the three sets. The real tracks differ
    from both emulators far more than H and W differ from each other.
- `h_vs_w_scmd.png`. Each model's own best cell on those sets, sCMD over the data (whole window and SGB/RGB zoom).
  KS on the three sets: H 0.0157 / 0.0160 / 0.0162; W ext 0.0151 / 0.0147 / 0.0143 (bootstrap pending); DSEP4
  0.0147 / 0.0149 / 0.0148.
- `M30_best_H.png` (`best_m30_h.py`, the best_per_cluster figure for these fits). It draws H's best cell over the
  data: 11.9 Gyr, mu 14.80, E 0.016, KS 0.0157, p 0.13. It also shows the posteriors, region shares and cumulative
  distributions of H, W ext (our Z), W v7, DSEP4 and Ying.

## 95th vs 99th percentile KS (2026-12-20; `q99_h.py`, `q99_h.txt`, `q99_h.png`; user: "does it cut off the 15-17 Gyr spike")

The cells are the 50 sets kept by every fit, Ying's box, ages 10.0-16.8 every 0.4, and the 5 best stored cells per
(set, age). Each is re-scored at q95 and q99, and each model gets its own 1000-draw null for each percentile. Posterior
mean +- sd, with the weight at 14.5 Gyr or older and the number of sets carrying weight:

| isochrones | q95 | q99 |
|---|---|---|
| W v7 production | 15.32 +- 1.52, 83 %, 37 | 15.75 +- 1.48, 89 %, 12 |
| W, age head v8 only (our Z) | 13.00 +- 1.54, 18 %, 23 | 12.05 +- 0.57, 0 %, 6 |
| W ext + v8 (our Z) | 12.70 +- 1.21, 9 %, 35 | 12.33 +- 0.75, 0 %, 12 |
| W ext + v8 (Ying's Z) | 12.48 +- 1.00, 4 %, 39 | 12.42 +- 0.75, 0 %, 12 |
| H + v8 (Ying's Z) | 12.60 +- 1.07, 5 %, 39 | 12.36 +- 0.69, 0 %, 14 |
| DSEP4 real tracks | 12.49 +- 0.72, 0 %, 32 | 12.41 +- 0.65, 0 %, 17 |
| Ying's isochrones | 12.37 +- 0.54, 0 %, 47 | 12.28 +- 0.48, 0 %, 30 |

**The 99th percentile removes the small 15-17 Gyr bump left with v8 (W and H) but not v7's spike.** It is stricter:
only 6-17 of 50 sets pass for the emulators, against 30 for Ying's isochrones.

**Checks.** The q95 re-scores reproduce the stored KS to 1e-13 for W v7, W ext at Ying's Z and DSEP4, and to 1.5-5e-5
for W v8 head only, W ext at our Z and H. Ying's isochrones reproduce to 7.8e-4, as in the earlier why_old test.

**Note.** The W ext at Ying's Z null here comes from this test's own 1000 draws at the driver's cell (20264, 11.6 Gyr,
mu 14.84, E 0.034). Its production bootstrap was still running.
