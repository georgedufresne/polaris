# compare/ymatch: the three decisive M30 tests (started 2026-12-17)

The user asked ("let's try those 3") for three tests of why W (our emulator) puts M30 at ~16 Gyr where Ying's
isochrones give ~12.4 Gyr. Everything else is identical: data, 2D KS, artificial stars, cuts, Ying's colours and the
same physics sets.

| test | what changes | where | answers |
|---|---|---|---|
| 1 | W at Ying's Z (`--z-factor 1.0`), 17 sets, scored on 4 sets at 12/14/16 Gyr | `../zcheck/` (`gen_w_z1.batch`, `wz1_score.py`) | how much of W's poorer 12 Gyr fit is the Z feed error |
| 2 | **M30_WYM**: W regenerated with Ying's Z **and** alexcoef frozen at 1.0, which is dead in his code. This is the closest W gets to his code. 200 random shared sets with cocoef >= 1, refit in Ying's box | `gen_wym.batch`, `var_wym/`, `M30_WYM.runs` -> `lit_fits/fits/M30_WYM(_refined)` | does a Ying-matched W still go old? |
| 3 | **M30_D4F**: real DSEP4 tracks, Monte Carlo ON, Ying's Z, alexcoef = opalcoef2 = cocoef = 1.0 (as in W and his code), and **52 masses**: the 39 production masses plus 0.66-0.82 Msun every 0.01. 60 sets: the 4 cut-test sets, 28 of W's best old-mode sets and 28 of Ying's best. Refit in Ying's box | `run_d4f.batch`, `var_d4f/`, `M30_D4F.runs` -> `/dartfs-hpc/scratch/f007058/ying8_d4mc/M30_fine/`, `lit_fits/fits/M30_D4F(_refined)` | the referee at 14-17 Gyr: real tracks without the coarse mass grid that degrades Ying's (and our 39-mass) old isochrones |

- `make_sets.py` writes the run lists and var files. The var files are the M30 set files with only the named lines
  changed.
- The driver is `../../driver/run_tests23.sh`, logout-proof, with the campaign's functions. It runs two parallel
  chains:
  - test 2: W generation -> age limits -> refit;
  - test 3: DSEP4 build -> `d4check --nmass 52` on the first 5 runs (Monte Carlo line, var echo, masses, ages; the build
    is cancelled on failure) -> final check -> age limits -> refit.
- Both refits use the M30_WVC setup with ONE change, the isochrones, and the production M30 box (`BOX_ONLY` in
  `make_lit_setups.py`).
- Jobs run in the CPU planner's test class (`throttle_plan.py`).

**Reading the results** (compare with M30_WVC and M30_yingiso restricted to the same sets and box):
- **test 3 old like W:** the old preference is real for this physics with good isochrones, and Ying's ~12 Gyr is held
  up by his grid.
- **test 3 young like Ying:** W is wrong at old ages.
- **test 2 young:** W's old mode came from the Z feed and alexcoef differences.

## Results of trackfix, goodmodel and imf_test (2026-12-18, evening)

**trackfix** (8 sets, ages 12-17 every 1 Gyr; `trackfix_<run>.csv`). Best age per set:
- pyeep, as built: 8/8 sets at 12 Gyr.
- tracks (main sequence rebuilt from the tracks): 6/8 at 12. Sets 20273 and 20814 go to **16 Gyr**, with a much better
  fit than at 12: KS 0.0171 vs 0.0222, and 0.0145 vs 0.0235. These are the sets where W also goes to 16 (W 20814:
  0.0158 at 16).
- The 16 Gyr minimum is narrow. On 20814 the KS is 0.0257 at 15 Gyr, 0.0145 at 16 and 0.0206 at 17.
- It sits at the low-distance corner: mu 14.56-14.60, E 0.007-0.010. This is at or just below the bottom of Ying's
  box (14.6).
- noseam (the 0.69/0.70 Msun physics-switch brightness step removed by relabelling the masses, same locus): **8/8 at
  12 Gyr**. The 16 Gyr minimum is gone: 0.0230 and 0.0236.
- medm (0.60-0.69 Msun rerun without the switch): the minimum is also gone (0.0207, 0.0202). But the KS curves go flat
  and the best ages scatter from 12 to 16, because medm also changes the lower main sequence.
- Reading: the old peak exists in the real tracks. It needs the switch's brightness step (+0.077 mag at 16 Gyr) to sit
  just below the turnoff, together with a low-mu, low-E corner.
  - W reproduces the real tracks on these sets.
  - pyeep isochrones above 14 Gyr hid the peak, so the M30_D4F "real tracks give 12.5" posterior is not a valid
    referee at old ages.
- Supersedes the test-3 reading above for ages >= 15 Gyr.

**goodmodel** (6 sets; ages 11.6-14.0 every 0.4, plus 15 and 16; MF slope alpha -0.8, -0.5, -0.3, 0.0, +0.4;
`goodmodel_summary.txt/.png`):
- A flatter slope improves every model's fit by 1-2 null sd. The preferred slope is +0.4, the edge of the slope grid;
  Cadelano+20's innermost local slope is +0.45.
- With the slope fitted, the median per-set gaps are: W - real +0.2 Gyr, Ying - real +0.6, W - Ying -0.4.
- W and the real tracks still both sit at 16 Gyr on 20273 and 20814.
- Many best ages sit at 11.6 Gyr, which is the floor of the age grid.

**imf_test** (4 sets, slopes -0.8/-0.5/-0.2, ages 12-16 every 1 Gyr): a flatter slope lowers the KS for every set and
model. Best ages do not move, except W 20228 (15 -> 12 Gyr at -0.5).
