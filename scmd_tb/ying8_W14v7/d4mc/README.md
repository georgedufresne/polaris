# d4mc: real DSEP4 (Monte Carlo on) grids for the ying8 clusters (started 2026-12-14)

The user asked for at least 1000 real DSEP4 models per cluster, with sCMDs from DSEP4, for 2-4 more clusters, to remove
the emulator (W) from the question. The clusters are:
- M30 and M55 (the failing W fits; M55 with the corrected [alpha/Fe], N(0.4, 0.1));
- NGC 4147 (W is ~1.4 Gyr older than Ying);
- NGC 5466 (agrees with Ying: the control).

The physics sets are the same 1000 var files as the W fits (`emul_W14/gc_v7/<key>_1000/var`; M55: `m55a_1000`). Each DSEP4
fit therefore pairs one-to-one with a W fit of identical physics.

- `run_d4_one.sh`: `M15/dsep4/run_m15_dsep4_one.sh`, with only the var, work and track dirs and the label taken from the
  environment. It uses the M15 Monte Carlo environment read-only (`M15/dsep4/env`, `NML=env/nml_mc`, `LMonteCarlo=.TRUE.`
  in all six [alpha/Fe] namelists).
- `run_d4mc.batch`: one var set per array task, the same 39 masses (0.2-3.0 Msun, to 18 Gyr) and retry rule as the M15
  Monte Carlo rerun, then `build_d4_iso.sh`. About 5.5 CPU-h per set, i.e. ~5,500 CPU-h per cluster.
- `build_d4_iso.sh`: `M15/dsep4/build_m15_iso.sh` (pyeep plus the lower-MS patch) with 91 ages, 8-17 Gyr.
- `d4check.py`: per run, checks 39 masses, the Monte Carlo line "triple-alpha luminosity reached 1% of total", the
  var-file values echoed, and 91 ages. On M15's Monte Carlo runs it passes everything except ages (81, as built).

Run by `../lit_fits/driver/run_campaign.sh` (`d4build`). Each build is validated on its first 8 finished runs before
the rest proceed, and cancelled if they fail. Outputs go to `/dartfs-hpc/scratch/f007058/ying8_d4mc/<CL>/{tracks,iso,logs}`.
The refits are `../lit_fits/fits/<CL>_D4` (same literature grid and statistics as the W refits).
