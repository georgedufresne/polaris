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
