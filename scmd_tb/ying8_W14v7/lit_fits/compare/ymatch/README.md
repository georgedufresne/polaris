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
