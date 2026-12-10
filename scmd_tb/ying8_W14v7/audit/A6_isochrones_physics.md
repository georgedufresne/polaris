# A6 audit: isochrone sets and their physics provenance

Auditor A6 (2026-12-10). Read-only on everything outside this audit folder. Helper scripts and outputs: `audit/A6_work/`.
Findings are appended as they are established. Severity: critical|high|medium|low|info ("info" = verified OK).

## F1 (info) M15 DSEP4 grid `M15/iso_dsep4mc`: Monte Carlo physics on in all 500 runs, var files read
- Fit `scmd_tb/m15_final_mc_refined/setup.json`: iso = `M15/iso_dsep4mc/{run}/isos/isochrones_example.txt`.
- Driver `M15/dsep4/run_m15_dsep4mc.batch` (2026-11-18 rerun): NML=`M15/dsep4/env/nml_mc`; vardir in
  `run_m15_dsep4_one.sh` = `M15/dsep4/var` (var file linked as fort.85); binary `M15/dsep4/env/dsep4/bin/dsep` (DSEP4).
- `grep LMonteCarlo M15/dsep4/env/nml_mc/*`: `LMonteCarlo=.TRUE.` in all six `*_3_DATA.nml` (gs98, afem2, afep2, afep4,
  afep6, afep8). `subsrunmc.sh:169-237` picks the namelist by the exact [a/Fe] string and exits on any other value.
- [a/Fe] of the 500 var files: 0.0 x16, 0.2 x243, 0.4 x228, 0.6 x13 -> all have a file with LMonteCarlo on.
- Logs: "triple-alpha luminosity reached 1% of total" present in `logs_mcfix/mass/<run>.800.log` (or the massdep retry)
  for **500/500** runs (checked 2026-12-10); spot check 8 runs x 5 masses (0.75-1.0 Msun): 40/40.
- Var-file layout: 22 lines (FeH, Yprim, alphafe, CMIXLA, FGRY, FGRZ, KTTAU, ALPHAE, ALPHAC=0, 7 S-factors, alexcoef,
  opalcoef2, talphacoef, plascoef, cocoef, deboercoef=1). Z from our gs98getz (`run_m15_dsep4_one.sh`: `zz=$($rundir/gs98getz $feh $afe)`).
- Caveats (known, not errors of the rerun): ALPHAC = 0 in all our var files (Ying's 0.03-0.19), and DSEP4's
  LBlouin20/LHS16/LdeBoer17 default to false, so cocoef scales the Hubbard conductive opacity (memory
  dsep4-history-lum-columns-linear). Surface-BC PHOENIX tables are the [a/Fe]=0 ones (`subsrunmc.sh:255-307`), as in all
  DSEP versions.
- Effect: none (verified OK). The MC-off grid (`M15/iso_dsep4`) is not used by any current fit setup.

## F2 (info) Per-run age limits: no fit loses ages inside its grid except 5 runs of 47 Tuc DSEP4
- Age-limit JSONs (CONTEXT table) vs each fit's `runs.txt` and top grid age (script inline, 2026-12-10):
  M15 DSEP4 (`scmd_tb/m15_final_mc/m15_age_limits_d4mc.json`, built by `age_limits_m15mc.py:18` from `M15/iso_dsep4mc`,
  i.e. the MC-on set): min 15.0 = grid top 15.0 (3 runs lose only 15.0 Gyr). M15 W min 16.1 (top 16.0); M15 Ying min 16.2;
  47 Tuc W min 14.1 (top 14.0); all six ying8 W fits min 17.1 (top 17.0); NGC 4147 Ying 16.2 (top 16.0).
- 47 Tuc DSEP4 (`scmd_tb/tuc_final_mc/tuc_age_limits_d4mc.json`): 6 of 996 runs limited at 8.0, 8.2, 9.5, 10.7, 11.0, 13.9 Gyr
  (MC-on DSEP4 runs that failed at some mass). 0.6 % of runs; only matters if one of them is a good fit at older ages.
- Effect: negligible (<1 % of runs). Fix: none needed.

## F3 (low) W isochrone files contain hundreds of broken age blocks ("truncated" ages): turnoff-to-RGB missing; they carry zero weight
- `emul_W14/gc_v7/check_iso.py:27-30` flags an age with < 90 % of its neighbours' point count. Flagged:
  M15 W1000 192 ages in 146 runs; 47 Tuc 9/9; NGC 4147 191/131; NGC 5053 259/182; NGC 5466 253/176; NGC 6362 41/28;
  M55 327/204; M30 269/175 (`emul_W14/gc_v7/truncated_<key>.tsv`).
- What they are (`audit/A6_work/trunc_gaps.py` -> `trunc_gaps.txt`): not a shortened end but a hole across the whole
  upper MS / turnoff / SGB / lower RGB, e.g. M55 20297 15.9 Gyr jumps from EEP 266 (log L -1.34) to EEP 938 (log L 2.58)
  at the *same* initial mass 0.4117; NGC 6362 11462 16.4 Gyr EEP 294 -> 1051; M15 11215 15.3 Gyr has no MS at all
  (starts at EEP 779, log L 0.75). RGB points in these blocks carry masses 0.4-0.53 Msun (nonsense: the age-head mass
  inversion failed), so the mass-sorted sampler would interleave giants with the lower MS.
- Do they bias the fits? (`A6_work/trunc_weight.py` -> `trunc_weight.txt`): in every W fit the strict posterior puts
  **0.0000** weight on any flagged (run, age) cell; where such cells are in the KS table their best KS is 0.23-0.80 worse
  than the neighbouring ages (median +0.75 to +0.80); most are absent from the table (sCMD failed). So they behave as
  missing ages (one 0.1-Gyr hole in ~15-20 % of runs), not as spurious good fits.
- Effect on ages: negligible (holes are scattered over 13-17 Gyr; posterior smoothing over 0.1-Gyr steps). The 90 % rule
  may miss smaller holes; see F4 for a check of the cells that carry the weight.
- Fix: regenerate flagged blocks (W inversion at that age) or drop them explicitly; add a gap test (max EEP step in the
  turnoff region) to `check_iso.py`.

## F4 (info) The W blocks that carry the posterior weight are intact
- `A6_work/topcell_integrity.py` -> `topcell_integrity.txt`: for each W fit, the 12 (run, age) cells with the most
  strict weight (M15 `_yingbox`, 47 Tuc `_D17`, ying8 whole grid): 1901-2362 points, mass monotonic in EEP, largest EEP
  step below log L 2.5 is 0.5 (the native spacing) except M30 21179/20814 (5-8 EEPs at log L -1.57, M ~ 0.32-0.33 Msun,
  below every KS window). No broken block among the weighted cells.

## F5 (high for the NGC 6791 paper; low for the mock comparisons) NGC 6791 OG isochrones (`ChaboyerB/Isochrones_Only_July_10`) were made with Monte Carlo physics OFF
- Run script: `~/mcdsep/run/runmc_2.sh` (2025-03-02; `runmc.sh` 2025-02-10 is the same in these lines): `prog=$DSEPRoot/dsepX`
  (line 37, the broken home tree `~/dsepX`), `nml=~/nml` (line 32), `vardir=~/mcdsep/MC_var` (line 40).
- `grep -il lmontecarlo ~/nml/*` returns nothing: no control namelist sets LMonteCarlo, so `mread` never reads fort.85.
  The shell injects only [Fe/H], [a/Fe] (Z via gs98getz, `runmc_2.sh:95-104`), Y and CMIXLA (`subsrunmc.sh:137-138,161-162`).
  Everything else came from the namelists: KTTAU=5, FGRY=FGRZ=1, LDIFY/LDIFZ true (`~/nml/phys1.nml:2-9`), default
  overshoot, S-factors and opacity/neutrino/conductive multipliers = 1; and in that tree plasma neutrinos x0
  (memory dsep-source-tree-provenance; `scmd_why_no_change.txt` sections 2 and 5: alexcoef rho -0.041 (dead) in OG vs
  -0.232 in New; OG RGB-tip log L 2.50 +- 0.48 dex across runs vs New 2.666 +- 0.014).
- Z: header of run 20000 `Zinit 2.78910E-02` = our `~/mcdsep/run/gs98getz 0.223690 0.0` = 0.027891 (Martin's would be 0.031266):
  our Z convention, verified.
- No tracks or logs are kept with the set (the lab folder holds only `isos/`), so the triple-alpha log test is impossible;
  the namelist evidence is direct.
- Consequences:
  * The KTTAU 0/5 restriction used for every leg of `scmd_6way_comparison.txt` is meaningless for the OG leg (all OG runs
    are KTTAU 5 whatever their var file says), and OG's posterior lacks the diffusion/overshoot/rate/opacity spread.
  * Measured effect on the (mock) turnoff-window age: New - OG = +0.051 +- 0.027 Gyr (z 1.85; `scmd_6way_comparison.txt`),
    because the 1.7-mag turnoff window is insensitive to the restored physics (`scmd_why_no_change.txt` section 4).
  * If the published NGC 6791 real-data age (Dufresne et al. 2026; `~/combined_2d_ks_results_20251230_000335.csv`, memory
    ngc6791-pipelines-fit-mock) used these OG isochrones (likely: same 2025 runmc scripts; verify), that age was computed
    with MC physics off, against the user's standing rule. Expected size of the bias, from the mock: ~+0.05 Gyr
    (New older), with a somewhat wider posterior. The real-data rerun now running (`scmd_ngc6791_real`, legs OG/New/W14feh)
    will measure it directly.
- Fix/test: treat New (`Isochrones_noco`) as the NGC 6791 DSEP3 baseline; report OG only as legacy; compare OG and New on
  the real data in `scmd_ngc6791_real/comparison_real.txt`.

## F6 (medium) NGC 6791 "New"/noco isochrones (`Isochrones_noco`): MC on, but built by `~/dsepX_fixed` with its own defects
- `~/mcdsep/run/runmc2_noco.sh:37` `prog=~/dsepX_fixed`; `:40` `vardir=~/mcdsep/MC_var_noco` (21-line files; identical to
  `MC_var` except ALPHAC = 0, `diff` of run 20000); `~/dsepX_fixed/src/bd_montec.f:46` `DATA LMonteCarlo/.TRUE./` (MC on
  by default, independent of the namelists).
- Evidence MC is really on: alexcoef live (rho -0.232, `scmd_why_no_change.txt` section 5); RGB stops at log L 2.67-2.68
  (runs 20001/20002 at 8.5 Gyr, measured today), the MC-branch stop (OG: 2.55-2.58; W14feh: 3.38). The tracks and logs
  (`/dartfs-hpc/scratch/f007058/Tracks_noco`) have been removed (only an empty `logs/`), so the triple-alpha log line
  cannot be checked any more.
- Known defects of this tree (memory dsep3-fixed-tracks-stop-early): triple-alpha rate factor applied twice in
  `engeb.f` (837 and 847) -> giants stop at log L ~2.6 (He core 0.355) instead of the tip; Blouin20 is the demo routine
  (Zion = 2, cocoef unused); LHS16/LdeBoer17 false; no deboercoef; ALPHAC = 0 by construction.
- Effect: none of these act in the NGC 6791 turnoff window (G 16.3-18.0 = M_G 3.0-4.7; `scmd_why_no_change.txt` section 4),
  so the turnoff age is unaffected (verified indirectly: New - OG +0.05 Gyr). Core overshoot (ALPHAC 0) and the dead
  OPAL scaling are the two items that would move an NGC 6791 turnoff age (memory w-v7-gc-fits: overshoot 0.12-0.15 Hp
  adds 7-19 %, OPAL scaling +-5-7 % in TAMS age): **all NGC 6791 legs (OG, New, W14, W14feh) lack both**, so they share
  that systematic and the leg-to-leg offsets do not test it.
- Fix/test: state in any NGC 6791 age that core overshoot and the OPAL Monte Carlo scaling are absent from every set; a
  DSEP4 MC-on NGC 6791 set (with LMonteCarlo in every alpha file) is the only way to include them.

- F6 addendum (verified 2026-12-10): the NGC 6791 MC prior *does* sample core overshoot: ALPHAC in `~/mcdsep/MC_var`
  (first 300 files) min 0.00006, 16 % 0.032, median 0.099, 84 % 0.168, max 0.199. No leg uses it: OG never reads the var
  file and its medium-mass namelist `~/nml/phys1medm.nml` (0.69-1.5 Msun, `subsrunmc.sh:87-92`) does not set LOVSTC, so the
  `~/dsepX/src/parmin.f:357-358` default LOVSTC=.FALSE., ALPHAC=0 applies; New sets ALPHAC=0 in `MC_var_noco`; W's ALPHAC is
  dead. NGC 6791's turnoff stars (~1.1 Msun at [Fe/H] +0.3) have small convective cores, so this omitted prior term is
  the largest physics gap in every NGC 6791 age (memory w-v7-gc-fits: 0.12-0.15 Hp adds 7-19 % to DSEP4 TAMS ages of
  1.0-1.2 Msun tracks, `emul_W14/opacity_overshoot_6791_test`; that is a track test, not an sCMD fit).

## F7 (info) W v1.4 GC sets: generator settings verified in every generation log
- `emul_W14/gc_v7/logs/gen_<key>_*.out` (all logs, 2026-12-10): 47 Tuc 45/45, M15 (339) 23/23, M15 W1000 68/68, M30, M55,
  NGC 4147, 5053, 5466 11/11 each, NGC 6362 13/13 logs print `cond=zero, z-factor=1.121`; no "KTTAU ... outside W's
  training" skips (var dirs already hold KTTAU 0/5 only). Example `gen_ngc4147w1000_11323555_0.out`: run 10000
  `[Fe/H] -1.699190 -> W [Fe/H] -1.748830 (Z 6.964200e-04; W grid Z 6.964190e-04)`: the W label reproduces our-getz Z to 1e-6.
- Output headers carry the var [Fe/H], our Z and the var [a/Fe] (e.g. M55 20015: `0.2441 3.89379E-04 -1.79 0.20`).
- W package: `CONF1DENCE-W_fcfac3c_v7` (flow W_v14.pt, age head v7); training code = Catherine's 2025 `dsep3/dsepX`
  (binary 2025-04-18) with Martin's gs98getz, KTTAU 0/5 only, core overshoot dead (ALPHAC zeroed in mread/main), OPAL
  Monte Carlo scaling dead (opalcoef1 pinned to 1, opalcoef2 ramp hits no table temperature), Blouin20 conductive opacity
  with cocoef in [-1,1] (W is run at 0 here), alexcoef live, LHS16/LdeBoer17 true (memory dsep3-fixed-tracks-stop-early,
  `emul_W14/catherine_dsep3_audit/README.md`).
- Var inputs: M15/47 Tuc = our DSEP4 var files (22 lines, ALPHAC 0); ying8 = Ying's Zenodo `var` tables, first 1000
  KTTAU 0/5 sets, ALPHAC -> 0, deboercoef 1 appended (`emul_W14/gc_v7/make_ying8_var.py`; ying8 README lines 9-25).
  ALPHAC = 0 changes nothing for W (its ALPHAC input is dead).
- Ages 8-17 Gyr (ying8), 10-16 (M15 W1000), 8-14 (47 Tuc), in 0.1 Gyr, absolute years in the files (`isochrone_age_yr`).
- Composition of the fitted run lists (`var` line 1-7; inline script): M15 [Fe/H] -2.269 +- 0.100, [a/Fe] 0.2/0.4 mostly;
  47 Tuc -0.770 +- 0.050 ([a/Fe] 0.2: 399, 0.4: 597); NGC 4147 -1.818 +- 0.099; NGC 5053 -2.253 +- 0.120; NGC 5466
  -2.005 +- 0.150; NGC 6362 -1.081 +- 0.050; M55 -1.900 +- 0.100 ([a/Fe] 0.2: 678, 0.0: 149, 0.4: 161); M30 -2.315 +- 0.098.
  All match the CONTEXT/ README Table-4 comparison.

## F8 (medium) ying8 W sets model 12 % less Z than Ying's own isochrones for the same var file (z-factor 1.121)
- Ying's runs used Martin's gs98getz (`Catherine/run/gs98getz`, = 1.121 x ours; memory gs98getz-two-builds-w-feh): for
  [Fe/H] 0.223690 ours 0.027891, Martin's 0.031266 (ratio 1.121, checked today). W was trained with Martin's getz, so W
  fed Ying's var [Fe/H] unchanged would reproduce *his* Z; `gen_gc_iso.py:241-245` instead converts to our Z (F7).
- So the "same physics" W vs Ying comparisons (NGC 4147 README lines 123-183; NGC 4147_yingiso vs NGC 4147 W) differ by
  -0.05 dex in Z. Measured size of this lever (M15, `emul_W14/gc_v7/feh_conversion_test/compare_z1.txt`, gc_v7 README
  "Why the M15 W fit differs" item 1): converted minus unconverted W at 13.5 Gyr: turn-off colour -2.0 mmag, turn-off
  M606 -16 mmag, worth about **+0.15-0.2 Gyr** (W older). It explains only ~1/4 of W's 0.067-mag brighter NGC 4147 turnoff
  and does not change the turnoff-subgiant gap much.
- Which is right? Against Brian Chaboyer's Z/X = 0.023 calibration our getz is accurate and Martin's is ~+0.05 dex
  metal-rich (memory gs98getz-two-builds-w-feh). So the conversion is the physically better choice, but it is a
  deliberate departure from Ying's models: Ying's published ages are expected to be ~0.15-0.2 Gyr younger than models
  with our Z would give, for all eight clusters.
- Affects: W fits of NGC 4147, 5053, 5466, 6362, M55, M30 (and M15, 47 Tuc W) when read as "replications" of Ying.
- Test: regenerate ~50 NGC 4147 W runs with `--z-factor 1.0` and refit only those (one-change test) to measure the age
  shift directly; it should be ~-0.2 Gyr and cannot close the 1.4 Gyr NGC 4147 gap.

## F9 (low) BC tables: one MIST ACS/WFC table per cluster at the node nearest the mean [Fe/H] (not [M/H]); Ying used PHOENIX
- Nodes (setup `bc`): M15, M30, NGC 5053 fehm225; M55, NGC 5466 fehm200; NGC 4147 fehm175; NGC 6362 fehm100; 47 Tuc
  fehm075. Each is the nearest 0.25-dex node to the cluster's mean set [Fe/H] (F7). Tables built by
  `ying8_W14v7/inputs/bc/make_bc.py` (Av = 0, Rv = 3.1, linear in (Teff, log g)); the same table is used for every run,
  so the run-to-run [Fe/H] spread (sd 0.05-0.15) and [a/Fe] are not followed.
- Sensitivity (`A6_work/bc_node2.py` -> `bc_node2.txt`; colours at fixed model points, one node = 0.25 dex):
  M15 (DSEP4 10000, 13.5 Gyr) fehm200 - fehm225: dVI -1.4 to -3.5 mmag (TO -1.4), *shape relative to TO* <= 2.1 mmag
  (RGB), dM606(TO) -8 mmag, SGB-TO gap -1.4 mmag. NGC 4147 (W, 13 Gyr) fehm150 - fehm175: dVI -2.2 to -3.6, shape <= 1.3,
  SGB-TO -1.3 mmag. 47 Tuc (DSEP4, 12 Gyr) fehm050 - fehm075: TO -3.3, shape up to +4.9 (RGB), +3.2 (lower MS);
  dM606(TO) -20 mmag, SGB-TO +1.0 mmag; fehm100: SGB-TO -11 mmag.
- With [a/Fe] +0.2-0.4, [M/H] ~ [Fe/H] + 0.15-0.3 (Salaris; M15 -2.04, NGC 4147 -1.52, NGC 6362 -0.81, 47 Tuc -0.52), i.e.
  about one node metal-richer. Using [M/H] would redden all colours by 1-4 mmag (absorbed by E) and change shapes by
  <= 2 mmag in the metal-poor clusters and up to ~5 mmag (and the SGB-TO gap by up to 11 mmag at fehm100) in 47 Tuc.
  The per-run [Fe/H] spread (+-0.1) is ~0.4 node: <= 1 mmag shape.
- Ying's isochrones (M15_yingiso, NGC4147_yingiso fits) carry his own magnitudes, from Dartmouth PHOENIX tables
  interpolated at the run's [Fe/H] and nearest [a/Fe]; the setup `bc` is not used for `iso_format: dsep`
  (`model.read_dsep`, `model.py:101-125`). PHOENIX - MIST at [Fe/H] -2.25: colour +0.035 (TO) to +0.056 (lower MS),
  F606W +0.04-0.09 (`scmd_tb/m15_isochrone_bc_test/README.md` result 1); swapping tables changes the SGB-TO gap by only
  0.006 mag (-0.049 -> -0.055, result 2).
- Effect on ages: small for the metal-poor clusters (few mmag of shape, below the W-vs-Ying differences of 13-80 mmag);
  for M15 the flat age-E-mu valley amplifies few-mmag shape changes (gc_v7 README), so a node change could move M15 by a
  few tenths of a Gyr (untested). 47 Tuc is the most node-sensitive but fixed by the D17 box.
- Test: rerun the best ~50 runs of M15 DSEP4 and NGC 4147 W with the fehm200 / fehm150 table (one change).

## F10 (low) 47 Tuc DSEP4 isochrones: the mid main sequence (0.68-0.80 Msun) is 3 patched track points 0.55 mag apart
- `A6_work/patch_count.py` -> `patch_count.txt` (top 8 runs of `tuc_final_mc_refined/posterior_strict_D17`, all their
  weighted ages): every block has a patched (EEP 0, from `scmd_tb/patch_lower_ms.py`) point inside the KS window and a
  largest M606 step of 0.53-0.62 mag inside the window (median 0.55), against ~0.065 mag for M15 DSEP4. Run 10567
  (bootstrap cell) at 11.6 Gyr: points at 0.68, 0.70, 0.75, 0.80 Msun, M606 6.14 -> 5.94 -> 5.40 -> 4.84
  (`jump_locate.txt`). 78.6 % of the top-8 runs' weight sits on such cells (the rest have no weight in the window check).
- Cause: tracks of 0.70-0.80 Msun at [Fe/H] -0.77 end on the MS at DSEP's endage, pyeep drops tracks above its
  very_low_mass_limit that do not reach the last EEP (memory dsep4-history-lum-columns-linear), the patch then restores
  only the track masses.
- Effect: the sampler interpolates linearly in mass across 0.05 Msun; a quadratic through the neighbours differs from the
  linear midpoint by 2.5-2.7 mmag in colour and 1.2-1.4 mmag in F606W (`jump_locate.txt`). Small; 47 Tuc W (dense
  points) and DSEP4 agree within 3 mmag and give 11.87 vs 11.72 Gyr, which bounds the effect at <~0.15 Gyr.
- Fix: rebuild with very_low_mass_limit set to the heaviest track that reached endage (the `emul_W14/testset_d4/build_iso.py`
  recipe), or interpolate the patch in EEP space rather than mass.

## F11 (info) 47 Tuc DSEP4 grid `scmd_tb/tuc_iso_d4v2_mcfix`: Monte Carlo physics on in all 996 fitted runs
- Fit `scmd_tb/tuc_final_mc_refined/setup.json`: iso = `scmd_tb/tuc_iso_d4v2_mcfix/{run}/isos/isochrones_example.txt`,
  bc fehm075, ages 8.0-14.0.
- Driver `tuc_dsep4_batch/run_tuc_dsep4_mcfix.batch:40`: `NML=M15/dsep4/env/nml_mc` (LMonteCarlo=.TRUE. in all six alpha
  files, F1); `run_tuc_dsep4_one_scratch.sh:38-42`: DSEP4 binary `M15/dsep4/env/dsep4/bin`, `vardir=scmd_tb/tuc_d4v2_build/var`;
  Z from our gs98getz (`:106`). Var [a/Fe]: 0.2 x399, 0.4 x601 (of 1000 files): both have LMonteCarlo on.
- Logs (`tuc_dsep4_batch/logs_mcfix/mass/<run>.<mass>.log`, sweep 2026-12-10): "triple-alpha luminosity reached 1% of total"
  is present at 0.9 or 1.0 Msun for **995/996** fitted runs; the remaining run 10655 prints it at every mass from 1.1 Msun
  up (16 logs) - its 0.9-1.0 Msun tracks end at the 18-Gyr endage before the tip (as do 0.8 Msun tracks in 295 runs, e.g.
  10002: 0.8 none, 0.9/1.0 yes). So MC is on for 996/996. Run 10655 carries no D17 weight.
- Isochrones: `tuc_d4v2_build/build_tuc_d4_iso_v2.sh` (MIST-style pyeep in `tuc_d4v2_build/pyeep`, max EEP 605, MS holes
  patched by `patch_lower_ms.py`; see F10). This pyeep does not use the mislabelled linear `log_LH/log_LHe` DSEP4 columns
  for its primary EEPs (isochrones reach the RGB tip region; M15 DSEP4 max log L 3.2-3.4), so the pyeep-1.4 issue of
  memory dsep4-history-lum-columns-linear does not apply.
- Known physics caveats shared with M15 DSEP4: ALPHAC = 0 in every var file; LBlouin20/LHS16/LdeBoer17 off (Hubbard
  conductive opacity x cocoef); `cco_param` commented out.
- Posterior note: the D17 strict weight is 100 % on KTTAU 5 runs for DSEP4 and 98.7 % for W (inline weight script);
  NGC 4147 puts 87.5 % (Ying iso) / 96 % (W) and M15 W 93 % on KTTAU 0. The surface boundary condition is a strong,
  cluster-dependent selector; KTTAU-1 runs (30 % of the 47 Tuc and 32 % of the M15 DSEP4 sets) cannot be emulated by W.

## F12 (info) Ying's M15 isochrones in our pipeline (`M15/iso_ying2025`): conversion exact, ages in Myr handled
- Zenodo `M15_MC_iso.h5` (md5 fa0161cd... checked in `scmd_tb/m15_ying_isochrones/README.md`): per set
  `isochrones/cmd/<age Myr>` with columns EEP, Mass, F606W, "F814W" (= F606W-F814W), 41 ages 8000-16000 Myr.
- Today: runs 10357 and 10002 at 13400 Myr: `read_dsep(M15/iso_ying2025/<run>/ying_cmd.<run>)` (age = header field x 1e6,
  `model.py:116`) reproduces the HDF5 mass, F606W and colour exactly (max |diff| 0, 0, 8.9e-16), 469 points each.
- `M15/iso_ying2025/age_limits_ying.json`: all 500 runs usable to 16.0 (F2). The fit's age grid is 8.0-16.0 in 0.2 Gyr
  (setup `ages`), i.e. Ying's own grid; our DSEP4/W fits use 0.1 Gyr.
- Var inputs equal ours except ALPHAC (`m15_ying_isochrones/README.md` result 1).

## F13 (high, for any use of Ying's isochrones or ages) Ying's 2024 model build: cocoef switch, alexcoef hack, Martin's Z
- Confirmed again for **M15** today (`A6_work/iso3way.py M15 13.4 30` -> `iso3way_M15.txt`, 30 KTTAU 0/5 runs): W - Ying
  colour is -8 mmag (TO), -10/-5 (MS at TO+1/+2), +16 (RGB) for his cocoef >= 1 sets but -40/-51/-57/-50 mmag for his
  cocoef < 1 sets: his cocoef < 1 isochrones are 0.03-0.05 mag redder everywhere, as in NGC 4147 (ying8 README lines
  150-156). Weight (strict posterior, inline script): `m15_final_yingiso_refined` 1.000 on cocoef >= 1 (runs with weight 175,
  99 % of them cocoef >= 1); `NGC4147_yingiso_refined` 0.998. By contrast W NGC 4147 0.509 and DSEP4 M15 0.493 - no switch.
- Other defects of his build (memory ying-dsep-code-bugs; `Catherine/dsep3/dsepX_stable/src/alex.f:117-118`): alexcoef
  forced to 1.5 whenever LMonteCarlo is on (no low-T opacity variation, 1.5x opacity in every model); /montec/ layout
  mismatch so that LMonteCarlo aliases alphafe in alex/opal95/engeb/main/neut - [a/Fe] = 0 sets lose those MC switches.
  In our yingiso fits [a/Fe] = 0 sets carry 0.016 (M15) and 0.000 (NGC 4147) of the weight, so that bug barely matters
  there; M55 (149 of 1000 sets at [a/Fe] = 0) is only fitted with W.
- His Z is Martin's (1.121 x ours, F8); his BCs are PHOENIX (F9).
- Effect: his published ages (Table 7) and our yingiso fits (M15 12.57, NGC 4147 12.55) are effectively fits with ~half his
  MC sample (cocoef >= 1, the bluer family), with a fixed 1.5x low-T opacity and +0.05 dex Z. These are not the physics
  W or DSEP4 model, so W/DSEP4-vs-Ying age differences are expected even with identical statistics.
- Fix/test: when quoting Ying-isochrone ages, also give them restricted to cocoef >= 1 W/DSEP4 sets (does W restricted to
  cocoef >= 1 shift? W ignores cocoef, so no) and note the alexcoef/Z differences; do not use his cocoef < 1 isochrones.

## F14 (critical if used; currently not used) Ying's Zenodo NGC 6362 isochrones are one copied isochrone
- Re-check of the known item (ying8 README lines 31-36; memory m15-dat-truncated-ying-zenodo-6362): all 10,000 sets
  identical (colour 0.729, F606W 6.134 at 12 Gyr, 0.7 Msun, sd 0). No current fit uses them (`fits/` has no
  NGC6362_yingiso; NGC 6362 is fitted with W only), so no fit is affected. His published NGC 6362 age cannot come
  from this file.

- F11 addendum (verified 2026-12-10): `tuc_d4v2_build/pyeep/pyeep/eep.py:285-310` places RGBTip at max log L / min log Teff;
  `RGBTip_require_He_ignition` (the only use of log_LHe/log_LH) defaults to False and is not set in
  `tuc_d4v2_build/nml/input.*`. Blocks reach the tip: 47 Tuc 10567 at 11.6 Gyr max EEP 605, log L 3.38 (210 points);
  M15 10357 at 13.4 Gyr EEP 605, log L 3.23 (245 points).

## F15 (info) Measured isochrone differences between sets that share physics (summary; A - B, mmag unless stated)
New measurements today: `A6_work/iso3way.py` (same var set, same age; W and DSEP4 with the fit's MIST node, Ying with his
own magnitudes; features on the mass-sorted isochrone: TO = bluest point, SGB = first post-TO point 0.10 mag redder than
the TO, gap = M606(SGB) - M606(TO); medians (16-84 %) over KTTAU 0/5 runs; W blocks with < 1500 points skipped).
Outputs `iso3way_M15.txt`, `iso3way_ying8.txt`, per-run CSVs `iso3way_<CL>_<age>.csv`.

| pair (cluster, age) | TO colour | TO M606 | MS colour TO+1 / TO+2 | SGB M606 | SGB-TO gap | RGB colour | source |
|---|---|---|---|---|---|---|---|
| W - DSEP4 (M15, 13.4, 30 runs) | +2 (-1..+6) | -2 (-21..+19) | -7 / 0 | **+22 (+14..+33)** | **+22 (+10..+43)** | -1 | today |
| Ying - DSEP4 (M15, 13.4, cocoef>=1, 18) | +10 | +71 | +2 / +3 | -5 | **-73 (-104..-35)** | -16 | today |
| W - Ying (M15, 13.4, cocoef>=1, 18) | -8 | -61 | -10 / -5 | +24 | +95 (+59..+117) | +16 | today |
| W - Ying (NGC 4147, 12.4, cocoef>=1, 14) | -11 | -79 | -10 / -10 | +6 | +77 (+18..+116) | +10 | today |
| W - Ying (NGC 5053, 12.4, 13) | -11 | -80 | -13 / -8 | +21 | +97 (+71..+111) | +13 | today |
| W - Ying (NGC 5466, 12.4, 17) | -12 | -76 | -13 / -9 | +15 | +108 (+75..+136) | +14 | today |
| W - Ying (M55, 12.4, 10) | -7 | -88 | -10 / -8 | +18 | +113 (+40..+130) | +19 | today |
| W - Ying (M30, 12.4, 10) | -9 | -82 | -12 / -7 | +21 | +106 (+79..+121) | +16 | today |
| W - Ying, his cocoef<1 sets (all six clusters) | -36..-44 | -99..-138 | -46..-58 | -68..-83 | +15..+58 | -42..-50 | today |
| W - DSEP4 (M15, 13.5 Gyr, 25 runs, colours) | TO +2 | | MS -6 / -5 | SGB colour +3 | | | `emul_W14/gc_v7/README.md` (colour_offsets) |
| W - DSEP4 at opalcoef2 = 1 (M15) | TO +1.5 | | MS -4.4 | SGB +2.3 | SGB-MS colour span +6.7 | | gc_v7 README item 3 |
| DSEP4 (OPAL MC scaling off) - W (M15) | ~2 mmag, 0.5 % in turn-off age | | | | | | `emul_W14/m15_code_diff_test/README.md` |
| W - DSEP4 (47 Tuc, 12 Gyr, 25 runs) | all offsets within 3 mmag | | | | | | gc_v7 README |
| Ying - DSEP4 MC-off (M15, 13.4, 29 runs) | +30 | +87 | +23 / +31 | | SGB-TO gap -49 (PHOENIX on ours: -55) | +38 | `m15_ying_isochrones`, `m15_isochrone_bc_test` |
| W v7 - DSEP4 (validation, log Teff/log L, mdex) | M15 10001 13/14 Gyr: TO dlogL +4.3/-6.2, dlogTe +0.31/+0.48; 47 Tuc 10002: MS 0.8-1.2, SGB 0.2 | | | | | | gc_v7 README validation table |
| NGC 6791 New - OG (8.5 Gyr, 15 runs) | TO +3 K (~-0.2 mmag BP-RP), lower MS +91 K, RGB +32 K, tip log L +0.115 dex | | | | | | `scmd_why_no_change.txt` s. 2-3 |
| NGC 6791 W14 (unconverted) - W14feh | TO 0.002 dex cooler (removed by conversion) | | | | | | memory gs98getz-two-builds-w-feh |

Reading: (1) For every metal-poor cluster, at the same physics set and age, W's turnoff is ~80 mmag brighter (part BC:
PHOENIX F606W is 0.04-0.09 fainter than MIST at fixed L, Teff) and ~10 mmag bluer than Ying's, and its subgiant point
6-24 mmag fainter, so the turnoff-to-subgiant magnitude gap is **77-113 mmag smaller in W**. BC swaps move that gap by
only 6 mmag (`m15_isochrone_bc_test`), and the Z convention by ~1/4 of the TO offset (F8). In M15, where all three exist,
DSEP4 sits between them: W - DSEP4 gap +22, Ying - DSEP4 gap -73. So most of the W-Ying gap is Ying vs DSEP4 (his 2024
build, his isochrone code, alexcoef 1.5, Martin's Z), and ~1/4 is W/Catherine-2025 vs DSEP4 (the OPAL MC scaling,
F16). (2) This structure difference is the same in all six clusters, so it is systematic, not cluster-specific; it is
consistent with W giving older ages than Ying in NGC 4147, M55, M30 and M15. (3) 47 Tuc W and DSEP4 agree within 3 mmag;
NGC 6791 legs differ by < 1 mmag in the turnoff window.

## F16 (medium) W's M15 subgiant is 22 mmag fainter than DSEP4's at the same set and age (turnoff identical)
- `iso3way_M15.txt`: W - DSEP4 (30 KTTAU 0/5 runs, 13.4 Gyr): TO colour +2, TO M606 -2 (-21..+19), SGB M606 +22 (+14..+33),
  gap +22 (+10..+43) mmag; every run in the 16-84 % range is positive. The earlier W-DSEP4 checks measured colours only
  (MS -6, TO +2, SGB +3 mmag; gc_v7 README), not the SGB magnitude.
- The README's age sensitivity (TO colour 6.6 mmag and TO M606 40 mmag per 0.5 Gyr at 13.5 Gyr; ying8 README: the
  TO-SGB gap moves only ~0.01 mag/Gyr) means a 22-mmag gap offset cannot be absorbed by age alone; the fit trades it
  against E and mu, which is the observed slide of the M15 W fit to the age ceiling (26 % of the Ying-box weight at
  >= 16 Gyr; `tests/edge_check.txt`) and low mu (15.31).
- Cause: per gc_v7 README item 5, DSEP4's OPAL Monte Carlo scaling (opalcoef1 = 0.98(2c-1) below log T 6, dead in
  Catherine's 2025 code and so in W) is the main W-vs-DSEP4 difference; at opalcoef2 = 1 it still lowers the opacity 2 %.
  Not yet shown which part of the 22 mmag is the scaling and which the code version.
- Affects: M15 W fits (whole grid 15.55, Ying box 15.83); likely all ying8 W fits (same emulator, same metal-poor regime).
- Test: `iso3way.py` on `emul_W14/m15_code_diff_test`'s DSEP4 OPAL-off runs (if their isochrones exist) to see if the
  22-mmag SGB offset disappears.

## F17 (low) KTTAU and run-list mismatches between legs that are compared
- W cannot emulate KTTAU 1, so all W fits use KTTAU 0/5 sets only; the DSEP4 fits use all sets (M15 500: 157/161/182 for
  KTTAU 0/1/5; 47 Tuc 996: 346/304/346). The headline M15 and 47 Tuc DSEP4 numbers (14.21 Ying box, 11.72 D17) therefore
  include KTTAU-1 physics that the W numbers cannot. Same-run baselines exist and differ little: M15 DSEP4 k05
  strict_yingbox 14.26 +- 0.16 (9 runs) vs 14.21 (12); 47 Tuc 11.72 either way (gc_v7 README "Runs" item 4).
- Effect: <= 0.05 Gyr; compare W with the `_k05` baselines, as the README does.

## F18 (info) Age grids, units and ranges
- All MIST-format sets store `isochrone_age_yr` in years and the fits use `exact_age: true` with ages in Gyr; Ying's files
  store Myr in the block header and `read_dsep` multiplies by 1e6 (F12). No unit errors found.
- Fit age ranges: M15 DSEP4 8.0-15.0 (isochrones built to 16.0, so the grid could be extended without new models);
  M15 W 10.0-16.0; M15 Ying 8.0-16.0 (step 0.2, his grid); 47 Tuc 8.0-14.0 (both); ying8 W 8.0-17.0; NGC 4147 Ying 8.0-16.0
  (0.2). NGC 6791 sets 4.0-12.0 (81 ages).
- Ceilings that bind (from `tests/edge_check.txt`): M15 W 26 % of the Ying-box weight at the age top, M30 4.4 %, M55 2.3 %
  (its best cell is at 17.0 = top), NGC 4147 1.5 %. M15 DSEP4's best cell 14.4 Gyr and 0 % at its 15.0 top.
- Not checked: how well W's age head performs at 16-17 Gyr. The DSEP4 comparisons of W (gc_v7 README) go to 14 Gyr only,
  while the M15, M55 and M30 W fits put weight at 15-17 Gyr.

## F19 (info) [a/Fe] handling
- DSEP4: namelist chosen by exact [a/Fe] string (-0.2..0.8, `subsrunmc.sh:169-237`), alpha-enhanced PHOENIX surface-BC
  tables for [a/Fe] != 0 (`bcswitch=alphastand`, `:357-375`), Z from gs98getz([Fe/H], [a/Fe]).
- W: [a/Fe] label from the var file (values on W's 0.2 grid, inside its -0.2..0.8 domain; NGC 5466 has 4 sets at -0.2);
  Z conversion done at the run's [a/Fe] (`gen_gc_iso.py:113-122,241-245`).
- M55's sets (Ying's own) are mostly [a/Fe] 0.2 (678/991), not Table 4's 0.40 +- 0.1 (ying8 README line 30). We use
  them as his models did, so this does not separate our M55 fit from his; it does mean both fits sample less alpha
  enhancement than his Table 4 states (if his Table 4 is right, Z is ~0.1 dex low in most sets: older ages).
- BC tables ignore [a/Fe] (F9).

## F20 (info) Var-file identity across legs and the NGC 4147 Ying conversion
- M15 W1000 var files (`emul_W14/gc_v7/m15_1000/var`) vs DSEP4 (`M15/dsep4/var`): run 10499 identical in all 22 values;
  10000 and 10357 are KTTAU 1 and are absent from the W set, as intended.
- `ying8_W14v7/iso_ying/NGC4147/10000/ying_cmd.10000` vs Zenodo `NGC4147_MC_iso.h5` at 12400 and 15000 Myr: 484/464 points,
  F606W and colour identical (max |diff| 0 and 8.9e-16). The conversion (`tests/convert_ying_iso.py`) is exact.

## F21 (low) NGC 6791 W legs: W14 is Z-mismatched, W14feh is the matched one
- `Isochrones_W14` (gen_W14_iso.py without z-factor) models Z = 1.121 x our getz for the same var file; `Isochrones_W14feh`
  (z-factor 1.121) matches the DSEP3 and OG Z. W14feh - W14 = +0.049 +- 0.022 Gyr; W14feh - New = -0.139 +- 0.017
  (`scmd_6way_comparison.txt`). W14 should not be used as a like-for-like leg. Truncated ages: W14 3 runs (20005, 20374,
  20710), W14feh 0 (`emul_W14/iso_truncation/README.md`).
- W14feh vs New remains -0.14 Gyr: W has no core overshoot and no OPAL MC scaling, but neither has New (F6), so the
  remaining offset is the Catherine-2025 vs dsepX_fixed code difference (Blouin20 demo routine, LHS16/LdeBoer17 off,
  doubled triple-alpha in New - none of which act in the turnoff window) or emulator error; not resolved.

## Glaring mistakes: summary and which fits they affect
| # | issue | severity | fits affected | size |
|---|---|---|---|---|
| F5 | NGC 6791 OG isochrones made with MC physics off (no LMonteCarlo in `~/nml`; only [Fe/H], Y, [a/Fe], CMIXLA live; plasma neutrinos x0) | high (paper), low (mock tests) | Dufresne+2026 NGC 6791 real-data age (2025-12-30 run, sCMD_July_11 from Isochrones_Only_July_10); OG legs of all 6-way / real comparisons | New - OG +0.05 Gyr on the mock; real-data comparison pending (`scmd_ngc6791_real`) |
| F13 | Ying's 2024 isochrones: cocoef switch at 1.0 (0.03-0.05 mag colour jump; only cocoef >= 1 ever fits, confirmed for M15 and five ying8 clusters), alexcoef = 1.5 hack, Martin's Z, PHOENIX BCs | high for any use of his ages | M15_yingiso (12.57), NGC4147_yingiso (12.55), every "Ying" age in the tables | his ages use half his MC sample and fixed physics; not comparable to W/DSEP4 physics |
| F15/F16 | W's turnoff-subgiant gap is 22 mmag smaller than DSEP4 (M15) and 77-113 mmag smaller than Ying's in all six metal-poor clusters | medium | all W GC fits (M15, M30, M55, NGC 4147/5053/5466/6362) | consistent with W's older / grid-edge ages; not a bug in our pipeline |
| F8 | ying8 W sets use our Z (z-factor 1.121), 0.05 dex below Ying's models for the same set | medium (framing) | ying8 W vs Ying comparisons | ~+0.15-0.2 Gyr (W older) |
| F6 | NGC 6791 New (dsepX_fixed) has doubled triple-alpha (early RGB stop), no core overshoot, OPAL scaling dead; all NGC 6791 legs lack overshoot and OPAL scaling | medium | all NGC 6791 legs | turnoff window unaffected by the tip bug; MC prior has ALPHAC uniform 0-0.2 Hp (median 0.10) but no leg applies it; 0.12-0.15 Hp lengthened DSEP4 1.0-1.2 Msun TAMS ages by 7-19 % (track test, not a fit) |
| F3 | W files hold broken "truncated" age blocks (turnoff-RGB missing, nonsense masses) | low | none weighted (0.0000 weight) | holes only |
| F9 | one MIST BC node per cluster at [Fe/H] (not [M/H]); Ying used PHOENIX | low | all fits | <= 2 mmag shape (metal-poor), <= 5 mmag (47 Tuc) |
| F10 | 47 Tuc DSEP4 mid-MS patched from 3-4 track points 0.55 mag apart | low | 47 Tuc DSEP4 (11.72) | ~2.5 mmag colour interpolation error; < 0.15 Gyr |
| F17 | DSEP4 fits include KTTAU 1, W cannot | low | M15/47 Tuc DSEP4 vs W | <= 0.05 Gyr |

Verified OK (info): M15 DSEP4 MC on 500/500 (F1); 47 Tuc DSEP4 MC on 996/996 (F11); W generation settings in every log
(F7); age limits (F2); weighted W blocks intact (F4); Ying conversions exact (F12, F20); age units (F18); [a/Fe]
handling (F19); Z conventions of OG, New, DSEP4 = ours, W converted, Ying = Martin's.

Not verified (gaps): the triple-alpha log line for NGC 6791 New (tracks/logs deleted); whether the NGC 6791 paper run's
`sCMD_July_11` was built from exactly `Isochrones_Only_July_10` (name and date only); the Y definition in Ying's 2024
runner (assumed X = 1 - Z - Y as in Catherine's and our runners); W's age-head accuracy above 14 Gyr.

END OF REPORT
