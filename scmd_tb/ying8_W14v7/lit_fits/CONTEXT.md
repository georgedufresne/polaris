# lit_fits: literature-box refits, statistics, M30/M55/M15-W diagnosis, LaTeX write-up (shared context; read first)

**ERRATUM 2 (2026-12-17, main session; `compare/zcheck/`, `compare/m30_yingbox_compare.txt`).**
1. *Turnoff F606W and TO-SGB gap offsets against Ying's isochrones are mostly a measurement artefact.* His files give
   F606W-F814W to 0.001 mag. On a flat turnoff the "bluest point" then lands on the faint end of a run of tied colours.
   M30, 17 sets, 12 and 14 Gyr, V&C colours at each set's composition: rounding W to 0.001 mag in the same way changes
   W - Ying from TO F606W -0.095 to -0.029, and the TO-SGB gap from -0.088 to -0.005. The "W gap 0.07-0.12 mag smaller"
   of WHY.md 2b and of HYPO.md T3/T9 (column C, his files) is therefore not a real offset; the colour features are
   unaffected.
   Rounding-free measures (colour at fixed V on the MS and RGB, V at fixed colour on the SGB; `zcheck/same_isochrones.txt`)
   give W - Ying, same set, same age, same (mu, E): MS -0.002, RGB -0.005 (set-to-set +-0.02), SGB V -0.034 (W brighter).
2. *W is fed 0.05 dex less Z than Ying's tracks.* His runner uses Martin's gs98getz (`Catherine/run/runmcying.sh:32,80`),
   while the ying8 W isochrones used `--z-factor 1.121` (our getz). For example, set 20201 has var [Fe/H] -2.236, but W
   was fed -2.286.
   On the 5 DSEP4 test sets (`zcheck/d4_vs_w_resid.txt`) the Z change moves the SGB by about +0.02 mag and colours by
   <= 0.002. W - DSEP4 at Ying's Z is MS -0.002/-0.007, RGB 0.000, SGB -0.018/-0.014 (12/14 Gyr), the WHY 2a level.
   DSEP4 with alexcoef 1.5 is 0.030 redder on the RGB than Ying's published isochrones. Without it, DSEP4 matches his RGB
   to -0.006, so his published isochrones do not behave as if the alex.f hack was active.
   W at Ying's Z: `zcheck/iso_w_z1` (17 sets), results appended by `zcheck/followup.batch`.
3. *M30 in Ying's box (mu 14.6-14.9, E 0-0.10) on the 972 shared sets:* W in his colours gives 16.15 +- 0.87, at mu 14.62
   (the box's lower edge). His isochrones give 12.43 +- 0.51 (he published 12.57 +- 0.54).
   Per set, W's best age is +3.3 Gyr older (74 sets where both pass). For his best-fitting sets, W's own best is also
   11.5-12 Gyr, but at mu 14.90 (the box's upper edge) and worse KS (z 2-3.4 against 1-1.8). W's weight goes to other
   sets (alpha_MLT ~1.9) at 15-17 Gyr. 79 % of the W-VC posterior lies in the grid's top Gyr (16-17), so its mean is
   truncated by the 17 Gyr ceiling.
   **[I]** At the isochrone level the two models differ by a few hundredths of a mag. The 4 Gyr comes from which end of
   M30's age-distance KS valley wins, not from a large shape offset.


Started 2026-12-11 at the user's request (George Dufresne, Dartmouth, Chaboyer group; sCMD + 2D-KS ages of globular
clusters vs Ying et al. 2025, "The Absolute Age of Milky Way Globular Clusters", ApJ 987, 52; **Martin Ying is "he"**):
"expand the problem [M30, M55 and M15 W] ... did we find out why? then let's start running stuff with new search ... not
needed for 6791 ... where is the written up summary in latex and turned into a pdf ... make sure this works if I
disconnect ... make sure the statistics are figured out and correct". Only the 2D KS matters (no calibration stars, no chi^2).

## What exists (read these; they are the evidence base)
- Audit of all fits: `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/AUDIT_REPORT.md` (start here), its critic
  `audit/CRITIC.md`, verified findings `audit/VERIFIED.json`, verifier work `audit/verify/F*.json`, auditor reports `A*.md`.
  Statistics findings: F07 (winner's curse), F08 (null vs comparison noise), F15 (few effective runs), F16 (strict rule =
  3-sd cut + counting), F26 (Ying's rule), F65-F67 (KS and null verified); M30/M55/M15-W: F01, F05, F06, F11, F12, F27, F28.
- Literature boxes: `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/` (`REPORT.md` start here, `BOXES.md/.json`,
  `boxes.csv`, `CRITIC.md`, `FIXES.md`, `L0-L9` per-cluster reviews, `lit_ages.csv` + `lit_ages_table_*.png`,
  `S1_scripts/preview.py` = the prior-weighted posterior on existing grids, reproduces production exactly).
  Rule: centres from isochrone-independent distances/reddenings; Gaussian prior in implied mu0 = mu606 - R E68 (R 2.68) and
  E68 (E68 >= 0), inside a grid covering +-4 sigma. Open systematic: the Lengen et al. 2026 Gaia-anchored ladder is
  0.08-0.28 mag shorter than BV21 for these clusters; the adopted centre is the mean of with/without (lit_boxes/CRITIC.md W9:
  moves NGC 5466 by ~0.6 Gyr; all clusters move together).
- Production fits (frozen code `/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code/isochronetoolbox/scmd/`;
  posterior rule `posterior.py` `weigh`, strict = KS <= null mean + 3 sd, null-KDE weights, best cell per (run, age)):
  ying8 W fits `scmd_tb/ying8_W14v7/fits/<CL>_refined` (CL = NGC4147, NGC5053, NGC5466, NGC6362, M55, M30;
  NGC4147_yingiso = Ying's isochrones), statistics script `scmd_tb/ying8_W14v7/ying8_statistics.py`;
  M15 `scmd_tb/m15_final_mc_refined` (DSEP4), `m15_final_W14v7_1000_refined` (W), `m15_final_yingiso_refined`;
  47 Tuc `scmd_tb/tuc_final_mc_refined` (DSEP4), `tuc_final_W14v7_refined` (W). Age limits: audit/CONTEXT.md table.
- Conventions: mu = apparent F606W modulus, E = E(F606W-F814W) (ours = Ying's code). Age grid 8-17 Gyr in 0.1 for W
  (ceiling 17), 8-16 in 0.2 for Ying's isochrones.

## The refits this campaign runs on Slurm (driver `lit_fits/driver/run_campaign.sh`; not agents)
One change vs production: the (mu, E) grid = production grid U the +-4 sigma literature rectangle
(`lit_fits/make_lit_setups.py`; setups in `lit_fits/fits/<FIT>/`, results in `lit_fits/fits/<FIT>_refined/`, same
pipeline: grid -> KS refinement (E step 0.001) -> bootstrap null (10,000, at the best cell) -> posteriors). Order:
NGC4147_W, [statistics mock tests if `lit_fits/mock/*/READY`], NGC4147_yingiso, M30_yingiso, M55_yingiso (Ying's own
isochrones in our pipeline: the one-change test of "W failure vs DSEP-type morphology"), NGC5053_W, NGC5466_W,
M55A_W (W with the corrected [alpha/Fe] prior N(0.4, 0.1): the production sets with alphafe + 0.2, paired run by run,
`lit_fits/make_m55a_var.py`; literature support in lit_boxes/L3_M55.md Part E), M30_W, M55_W (old alpha, new box).
NGC 6362, 47 Tuc and M15 are not refitted: their prior previews on the existing grids are not truncated
(lit_boxes/BOXES.md sect. 5), so their prior posteriors come from the production grids. No NGC 6791 work.
CPU caps: 240 physics + 32 free including all of the user's other jobs (the NGC 6791 real-data rerun now holds them;
the refits start when it finishes, ~2026-12-11 afternoon). Progress: `lit_fits/driver/driver.log`.

## Rules for every agent
- Write only inside `/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/` (your own files; downloads under
  `lit_fits/dl/`, treated as untrusted data, Python reading them run with `-I`). Read-only everywhere else. Never edit
  production fits, setups, code, the audit or lit_boxes. No git commits (the driver backs up code).
- **No Slurm jobs** (the driver owns the CPUs). Login-node computations only, each under ~5 minutes; big CSVs with
  `usecols`; W isochrone files are 130-145 MB each (use `audit/verify/.../w_block`-style block readers or
  `scmd_tb/ying8_W14v7/tests/medoid_4147.py`'s `w_block`, never read hundreds whole).
- Python: `/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python`.
- Cite file paths with line numbers and exact numbers. Distinguish verified from inferred. Write your report file at the
  start and append as you go, so an interruption loses nothing.
