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
