# m15_code_diff_test: what makes DSEP4 and W (Catherine's code) differ for M15? (2026-12-06)

**Setup:**
- W reproduces its own training tracks at M15 metallicity to about 1 mmag (`../gc_v7/logs/w_vs_training_tracks_m15.out`),
  so W stands in for Catherine's dsep3.
- DSEP4 tracks for 3 production M15 var sets (opalcoef2 0.955, 1.000, 1.045; `sets.txt`) at 0.65, 0.75 and 0.80 Msun,
  with the production M15 physics (`M15/dsep4/env/nml_mc`), run two ways:
  - **opal on:** `testset_d4/dsep4_blouin`, bit-identical to production for these runs;
  - **opal off:** `dsep4_noopal`, the same with the Monte Carlo OPAL scaling disabled. That is the Chaboyer & Krauss (2002)
    scheme: opalcoef1 = 0.98(2 opalcoef2 - 1) below log T 6.0, a ramp to opalcoef2 at 7.0.
- `compare.py` -> `compare.txt` (all 18 tracks; `compare_partial.txt` is the earlier 14-track run).
- For 0.65 Msun only the main-sequence columns mean anything: these stars do not reach the turn-off within W's EEP range
  or 21 Gyr. Their MS log Teff follows the same pattern: opal on -5.4 to +2.2 mdex, opal off +0.0 to +0.5.

**Result: the OPAL scaling is the difference.**

| W - DSEP4 (mdex) | MS log Teff | turn-off log Teff | turn-off log age |
|---|---|---|---|
| opal on | -5.8 to +5.0 | -6.6 to +4.2 | -21 to +25 (about ±5% = ±0.7 Gyr) |
| opal off | -0.1 to +0.5 | -0.3 to +0.1 | -1 to +2.3 |

- With the scaling off, DSEP4 matches W to about 2 mmag in colour and 0.5% in turn-off age.
- **In the fits:** for each run of the DSEP4 M15 fit (`m15_final_mc_refined`), the best-fit age correlates with opalcoef2
  (Spearman +0.48) and the best-fit E anti-correlates (-0.31). In the W fit both are 0.
- **So:** opalcoef2 is a major M15 age lever in DSEP4 and is absent from Catherine's code and from W.

**Note:** at opalcoef2 = 1 the DSEP4 scheme still multiplies the opacity below log T 6.0 by 0.98, and its amplitude below
10^6 K is twice opalcoef2's (`mread.f90:73`, "as described in Chaboyer & Krauss 2002"). This is worth confirming with
Brian.
