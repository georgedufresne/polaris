# compare/agehead_v8: does the new age head (v8) or W ext remove W's old M30 ages? (started 2026-12-19)

The user asked: "redownload the age head there should be a new one then do another test".

CONF1DENCE-W commit 5fc61d1 (2026-12-18, on GitHub; scratch copy `emul_W14/CONF1DENCE-W_5fc61d1`) changes two things:
- **Age head v8** is the default. Its model card says age head v6's mass errors made M30-like star-count fits 2-3 Gyr
  too old, and v8 cuts that to under 1 Gyr. v7, which our production used, is "about 15 % less accurate than v8".
- **The flow** is now W ext, the final W v1.4 checkpoint (md5 336e3b9a; the interim flow is 37707b34).

## Variants

The production W generator (`emul_W14/gc_v7/gen_gc_iso.py`, M30 var files, z-factor 1.121) is called through
`gen_v8.py` with one of:

| tag | flow | age head | role |
|---|---|---|---|
| b7 | interim | v7 | production; must reproduce `iso_m30w1000` exactly (`check_val.py`, set 20814) |
| h8 | interim | v8 | only the age head changed |
| e8 | W ext | v8 | the new default package |

Sets: the 60 fine-mass DSEP4 M30 sets (`sets60.runs`), so W is compared with the real tracks (M30_D4F) and Ying's
isochrones on the same sets.

## Steps (`driver/run_v8test.sh`, test-class jobs `lh_w8*`, `lm30w8*`)

1. **Generation** (`gen_v8.batch`, `gen_tasks.txt`).
2. **Quick scan** of 8 sets (`scan_v8.py`; b7/h8/e8; ages 11-17 every 0.4; the trackfix cells). Output:
   `ks_vs_age_v8.png/.txt`, next to the rebuilt real tracks and Ying.
3. **Refits** on Ying's box with the M30_WVC setup, one change of isochrones each: M30_W8B (b7), M30_W8H (h8), M30_W8E
   (e8). Bootstrap 2000 draws. Output: `compare_v8.py` -> `compare_v8.txt/.png`.

## 2026-12-19: v8 bottom-of-MS mass plateau (crash) and the fix

- **Validation passed.** b7 run through the new package reproduces the production file for set 20814 exactly
  (202708 x 24 values, max |diff| 0).
- **The first quick scan crashed for h8 and e8 at old ages.** The crash came at 13.8 Gyr for 20814, 14.2 for 20273,
  13.8 for 20228, 15.4 for 20299 and 16.2 for 20934. The pipeline stopped with "'x' must be finite" in the AST lookup.
- **Cause.** `isochrone_W.age_inversion` makes the mass monotonic with a running minimum from the tip (tol > 0).
  With age head v8 at old ages, the root mass at the bottom of the MS (EEP about 230-235, about 0.35 Msun, F606W
  about 9 mag below the fit window) rises again towards lower EEP. The leading 50-160 rows of an age block are
  therefore clamped to ONE mass while L and Teff keep changing. The production v7 files never have this.
  `ast.make_scmd_ast` interpolates magnitudes in mass with `interp1d(fill_value="extrapolate")`. A binary companion
  (0.5-1 x the primary) below the lowest mass is extrapolated through that zero-width first step, which gives inf.
- **Fix (isochrone side only; the pipeline is untouched).** `fix_bottom.py` writes `isochrones_bottomfix.txt`. In
  each age block it keeps only the last row of the leading lowest-mass run; every other line is byte-identical.
  - It changed 64 of the 120 files and 938 of the 10920 age blocks, dropping 88326 rows (`fix_bottom.log`).
  - `check_bottom.py` passes (`check_bottom.txt`): 91 ages per file, all values finite, lowest mass step > 0.
  - A cell from an unchanged age (20814 h8, 13.4 Gyr) re-scores to exactly the scan's value; 13.8 and 15.4 Gyr now run.
  - Only companions below about 0.36 Msun reach these rows. They add about 1e-4 of the primary's flux in the window.
- **What else changed.**
  - `make_lit_setups.py` (M30_W8H/W8E) and `scan_v8.py` read the fixed files.
  - The first M30_W8H/W8E fit folders were moved to `fits/_v8_before_bottomfix/`. M30_W8H had 13 grid units; W8E had none.
  - `driver/run_v8test2.sh` restarted the chain: the scan resumes with finished ages kept, then the three refits,
    `compare_v8.py` and the push.
- **Worth telling the CONF1DENCE-W authors.** v8 gives a non-monotone mass(EEP) at the bottom of the MS at old ages.
  Any code that interpolates in mass below about 0.36 Msun will see the plateau.

## Quick-scan result (2026-12-19 01:43; `ks_vs_age_v8.png/.txt`, all ages 11-17 after the fix)

- **The young fits improve; most of the gap to the real tracks closes.** Take the best KS at 11-13 Gyr and subtract
  the rebuilt real tracks' KS at 12 Gyr. The median over the 8 sets is +0.0045 for b7, +0.0031 for h8 and +0.0018
  for e8. Example, set 20201: 0.0224 (b7) -> 0.0202 (h8) -> 0.0168 (e8), against 0.0155 for the tracks.
- **The spurious old valleys mostly go.**
  - 20934 (old 15.8 with b7): young now wins, 0.0208 against 0.0269.
  - 21125: young wins.
  - 20228: nearly tied, 0.0254 young against 0.0249 at 15.4. Both are above the pass line.
- **The old minimum stays on 20814 and 20273.** It is at 17.0 Gyr (0.0132) and 16.6 Gyr (0.0154 h8 / 0.0171 e8),
  slightly deeper than b7. These are the sets where the real tracks also fit best at 16 Gyr (0.0145, 0.0171). That
  minimum disappears when the 0.69 Msun physics switch is removed. It is DSEP physics that W learned, not an emulator
  error. Ying's isochrones and the pyeep DSEP4 isochrones do not show it; pyeep because it misses its own tracks above
  14 Gyr.
- **The best cells are the same as b7's at every age.** v8 changes how well the fit works, not where it lands.
  - The young cells of 20814 and 20273 are at mu 14.95, outside Ying's box (mu <= 14.9). The box refits will
    disfavour young ages on those sets.

## Refit result (2026-12-19 10:38; `compare_v8.txt/.png`, `compare_v8_common.txt/.png`)

M30, Ying's box, M30_WVC setup, only the isochrones changed. Strict posterior; bootstrap 2000 draws for W, 10000 for the others.

| isochrones | own sets | 50 sets kept by every fit | weight >= 14.5 Gyr (50 sets) |
|---|---|---|---|
| W production (interim flow + v7) | 15.32 +- 1.65 (45 pass) | 15.46 +- 1.54 (38 pass) | 85 % |
| W, age head v8 (interim flow) | 12.79 +- 1.39 (31 pass) | 12.96 +- 1.52 (23 pass) | 17 % |
| W ext + v8 (new default) | 12.63 +- 1.17 (43 pass) | 12.63 +- 1.18 (42 pass) | 8 % |
| DSEP4 real tracks (pyeep) | 12.45 +- 0.71 | 12.49 +- 0.72 | 0 % |
| Ying's isochrones | 12.33 +- 0.56 | 12.34 +- 0.54 | 0 % |

- **The age head was the cause.** v8 moves W's M30 age from 15.3 to 12.6 Gyr, on top of the real tracks and Ying.
- **Young fits now match the real tracks.** At the published age, W minus DSEP4 on the same set (median KS) is
  +0.0067 for production, +0.0030 for h8 and +0.0007 for e8.
- **The remaining 8 % old weight** comes mostly from 20814 (2.4 %) and 20553 (2.3 %). 20814 is the set where the real
  tracks also fit best at 16 Gyr, through the 0.69 Msun switch.

**Broken age blocks (`check_blocks.py`, `check_blocks.txt`).** The W generator writes some truncated age blocks:
they start at EEP 320-612 or have 30-90 % of the rows. One example is e8 20499 at 13.5 Gyr: 675 rows, starting at
EEP 612 with log L = 9.
- Production b7 has 25 such blocks in 15 of the 60 sets. h8 and e8 have 24 in 15 sets, at the same ages (the age
  head sets the masses).
- In b7 none crashed a unit. In v8 some did (11 units in W8E, 2 in W8H), and the driver then drops the whole set:
  W8E kept 51 sets, W8H 58. Hence the common-sets table above, which changes nothing.
- Broken cells score KS >= 0.27 and carry 0 % posterior weight in every fit.
- This predates v8: a W generation (gen_gc_iso / age inversion) failure in about 0.5 % of blocks. Worth fixing or
  skipping per age before a production regeneration.
