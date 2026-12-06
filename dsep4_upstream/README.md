# Fresh DSEP4 clone with the Monte Carlo grid fixes (2026-12-06)

**The clone:** `dsep4/` is a fresh clone of `git@github.com:bchaboyer/dsep4.git`, main at **4f7d881**. That commit fixes
the cocoef SD/WD sum.
- It is Brian's code and is excluded from the polaris sync.
- Re-clone it if scratch purges it.
- `~/dsep4` (HEAD ee8ed48, the production binary md5 d78467b3) is left as it was.

**Changes since ee8ed48 upstream:**

| commit | change |
|---|---|
| `4f7d881` | cocoef: mean instead of sum of the SD and WD Blouin tables (`src/mainopac.f90:191`) |
| `04fedb1` | `gs98getz`: `sum1` zeroed before use |
| `a5eefd1` | `NPULSE` switch; pulsation-output opacity-cache leak fixed |
| `3986967`, `d597042` | the build tree, `bin/` and the testsuite output are no longer tracked |
| `cd0b82b` | the testsuite compares its output against `testsuite/standardoutput` automatically |

**Our patch** (`mc_grid_fixes.diff`): the three changes of the W test-set build (`emul_W14/testset_d4/dsep4_blouin`),
re-pathed. It applies cleanly to 4f7d881 (`git apply -p0`).
1. `mread.f90`: negative cocoef is allowed when LBlouin20 is on. There, cocoef is the Blouin perturbation in [-1, 1].
2. `main.f90`: the Monte Carlo run stops at log(L_3alpha/L) = -1.9 instead of -2, so every giant passes pyeep 1.4's RGB-tip
   EEP (log(L_He/L) = -2).
3. `starin.f90`: jcore and jenv are clamped to at least 1, which avoids the start-up SIGSEGV of metal-poor pre-MS models
   above about 1 Msun.

**Still open upstream, not patched here (decisions):**
- **`cco_param`:** the core-overshoot mass ramp is still commented out (`main.f90:214`). ALPHAC is applied in full even to
  the small cores of 1.0-1.2 Msun stars (see `emul_W14/opacity_overshoot_6791_test`).
- **History file columns:** `log_LH` and `log_LHe` hold linear L (`wrthead.f90:61` vs `wrtout.f90:280`). Convert them
  before pyeep, as `emul_W14/testset_d4/build_iso.py` does.
- **Defaults:** LMonteCarlo, LBlouin20, LHS16 and LdeBoer17 default to `.false.` (`Common_variables.f90`). Set them in
  the namelists.
- **OPAL Monte Carlo scaling:** opalcoef1 = 0.98(2 opalcoef2 - 1) below log T 6.0 (`mread.f90:73`). This works, unlike in
  Catherine's dsep3, but has a -2% offset at opalcoef2 = 1. Check with Brian.

**Build and test** (`build_and_test.sbatch`; logs in `logs/`):
- Unchanged: build to `install_upstream/bin/dsep`, run `testsuite/All_tests_parallel.sh` (25 scenarios + the Monte Carlo
  pipeline, rtol 1e-5 against `standardoutput`), results in `logs/test_upstream.log` and `test_upstream_output/`.
- Then apply the patch, build `install_patched/bin/dsep`, and run the testsuite again (`logs/test_patched.log`). The
  patch is expected to change at most the Monte Carlo test, whose stop point moves.
