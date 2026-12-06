# opacity_overshoot_6791_test: NGC 6791 turn-off stars without the two physics inputs W lacks (2026-12-06)

**Setup** (`runs.sbatch`, `analyze.py` -> `analyze.txt`):
- DSEP4 with the production namelists (`M15/dsep4/env/nml_mc`, Monte Carlo on).
- 3 NGC 6791 var sets from `~/mcdsep/MC_var` (KTTAU 0/5; [Fe/H] +0.28 to +0.44; Y 0.27-0.31; deboercoef 1 appended) at
  1.0, 1.1 and 1.2 Msun.
- Cases: full physics; the OPAL Monte Carlo scaling off (`../m15_code_diff_test/dsep4_noopal`); ALPHAC = 0.

**Result, terminal-age main sequence (central X < 1e-3); "without X" minus full:**

| set | opalcoef2 | ALPHAC | without OPAL scaling | without core overshoot |
|---|---|---|---|---|
| 29395 | 0.955 | 0.123 | +0.34 to +0.80 Gyr (+5 to +7%) | -0.9 to -1.6 Gyr (-10 to -19%) |
| 29085 | 1.001 | 0.151 | about 0 | -1.0 to -2.0 Gyr (-16%) |
| 29086 | 1.044 | 0.116 | -0.32 to -0.63 Gyr (-5 to -6%) | -0.9 to -1.3 Gyr (-7 to -14%) |

Main-sequence log Teff moves ±3-4 mdex with the OPAL scaling, the same size as for M15.

**Caveat on overshoot:** DSEP4, like Catherine's code, never calls `cco_param` (`main.f90:214` is commented out). That
is the Demarque et al. (2005) ramp that switches core overshoot on gradually above a critical mass (about 1.0-1.1 Msun at
NGC 6791's Z/X). So ALPHAC (in pressure scale heights) is applied in full even to the small convective cores of 1.0-1.2
Msun metal-rich stars, which likely overstates the effect.

**For NGC 6791:**
- Every age so far (OG, New/DSEP3, W) was computed without core overshoot and without the opacity scaling.
- At the turn-off mass, both change main-sequence lifetimes by more than the quoted ±0.6 Gyr.
