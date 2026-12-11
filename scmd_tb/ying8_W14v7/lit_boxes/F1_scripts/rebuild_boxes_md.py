#!/usr/bin/env python3
"""F1_final: rebuild BOXES.md after the CRITIC fixes. Keeps the S1 text where still valid (from F1_scripts/before/BOXES.md),
regenerates sect. 1a, the family list, sect. 2 (new preview logs), sect. 3/4 (S1_scripts/write_sections.py output saved
in F1_scripts/sections_3_4.md), and sect. 5 (table from preview JSONs). Text edits are explicit below.
    rebuild_boxes_md.py  -> BOXES.md"""
import json
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes"
old = open(f"{H}/F1_scripts/before/BOXES.md").read().split("\n")
core = json.load(open(f"{H}/S1_scripts/boxes_core.json"))
ORDER = ["M15", "47Tuc", "M30", "M55", "NGC4147", "NGC5053", "NGC5466", "NGC6362"]
FITS = ["M15_DSEP4", "M15_W", "M15_yingiso", "47Tuc_DSEP4", "47Tuc_W", "M30_W", "M55_W", "NGC4147_W", "NGC4147_yingiso",
        "NGC5053_W", "NGC5466_W", "NGC6362_W"]
SRC = {"M15": "L7_M15.md A8 (Lengen host tablee3 recno 53, e_mufit 0.0226)", "47Tuc": "L8_47Tuc.md sect. 6 composites (Lengen anchor tablee2 recno 1, 1 RRab)",
       "M30": "L4_M30.md A5 (Lengen anchor tablee2 recno 37)", "M55": "L3_M55.md A5 (Lengen anchor tablee2 recno 36)",
       "NGC4147": "L1_NGC4147.md A7 (Lengen host tablee3 recno 6)", "NGC5053": "L5_NGC5053.md sect. 5 (Lengen host tablee3 recno 9)",
       "NGC5466": "L6_NGC5466.md sect. 5 (Lengen host tablee3 recno 11)",
       "NGC6362": "L2_NGC6362.md A9 (RR Lyrae at the Fourier/LMC scale, L2's '14.49 +- 0.05' variant; Lengen anchor tablee2 recno 26)"}
out = []
A = out.append
A("# BOXES: literature-based distance / reddening boxes for every fit (S1_boxes 2026-12-10; revised by F1_final 2026-12-11)")
A("")
A("Agent S1_boxes, revised by F1_final after the referee report `CRITIC.md` (changes listed in `FIXES.md`; the pre-fix")
A("version is kept at `F1_scripts/before/BOXES.md`). Rules: CONTEXT.md. Inputs: L0_conversions, L1-L9 reports, audit A3 and")
A("F05/F06/F12/F33. No Slurm; login-node only.")
A("")
sec1 = old[5:50]
txt = "\n".join(sec1)
rep = [
    ("which is 0.15-0.19 mag shorter than BV21 globally.",
     "which is shorter than BV21 by a mean 0.15 mag (37 anchors) and 0.17 mag (56 hosts), dispersions 0.08 and 0.15 mag\n  (Lengen+2026 main.tex l.552), and by 0.08-0.28 mag for our eight clusters (CRITIC W1)."),
    ("  BV21's mean distance (half isochrone/ZAHB fits, formal errors) and all isochrone fits (incl. Ying 2025 Table 7) are\n  cross-checks only.",
     "  BV21's mean distance (half isochrone/ZAHB fits, formal errors) and all isochrone fits (incl. Ying 2025 Table 7 and\n  CARMA II/III/V) are cross-checks only.\n"
     "  **F1 additions to the rule.** (a) Exact Lengen inputs from VizieR J/A+A/706/A87 (e.g. NGC 5466 15.7655 +- 0.0265, M15\n"
     "  14.8746 +- 0.0226). (b) Every reddening-dependent family distance with a documented reddening dependence is moved to the\n"
     "  adopted E(B-V): Cerny+2020 Table 1 with dmu0/dE(B-V) = -1.8 (all seven clusters), Kaluzny EBs with mu0 = (m-M)_V -\n"
     "  3.1 E(B-V) (M55, NGC 6362), L2's NGC 6362 RR Lyrae / SX Phe from E 0.070 to 0.068. Not moved: optical RR Lyrae\n"
     "  composites with mixed member reddenings (NGC 4147, 5053, M15; |dE| <= 0.005), and L8's 47 Tuc composites.\n"
     "  (c) **The BV21 subdwarf distances are not strictly isochrone-independent**: BV21 dereddened with the DSEP-fit E(6-8) of\n"
     "  Dotter+2010 and selected members with PARSEC isochrones (BV21 paper.tex l.299-308). Their values are kept, but\n"
     "  5 |E68_adopted - E68_Dotter| (estimated MS-fit slope, not a published number) is added in quadrature to the sigma of\n"
     "  every family containing them. The M30 SkyMapper-giant family (Huang+2019) is calibrated on GC fiducials placed at\n"
     "  compiled distances (empirical but partly circular)."),
    ("- mu0: only isochrone-independent distances (EB, Gaia parallax, Gaia/HST kinematics, subdwarf MS fitting,",
     "- mu0: only isochrone-independent distances (EB, Gaia parallax, Gaia/HST kinematics, subdwarf MS fitting (see (c) below),"),
]
for a, b in rep:
    assert txt.count(a) == 1, a[:50]
    txt = txt.replace(a, b)
A(txt)
A("")
A("**The distance-ladder choice is a common systematic.** mu0 = (m_all + m_noL)/2 is a choice between two distance ladders,")
A("not a measurement. Lengen's offset from BV21 is global, so moving the centre to m_noL or m_all moves every cluster the same")
A("way. Each prior preview is therefore bracketed by priors centred on m_noL and on m_all (sect. 4/5). When ages are combined")
A("over clusters, carry this as one correlated term (about half the m_noL..m_all age range), not as independent per-cluster")
A("errors.")
A("")
A("### 1a. Adopted values (all numbers from `S1_scripts/make_boxes.out`, after the F1 fixes)")
A("")
A(old[52]); A(old[53])
for cl in ORDER:
    b = core[cl]
    A(f"| {cl} | {b['m_all']:.3f} +- {b['s_all']:.3f} ({b['chi2_all']:.1f}/{b['nu_all']}) | {b['m_noL']:.3f} +- {b['s_noL']:.3f} "
      f"({b['chi2_noL']:.1f}/{b['nu_noL']}) | {b['lengen'][0]:.4f} +- {b['lengen'][1]:.3f} ({b['lengen_kind']}) | **{b['mu0']:.3f} +- "
      f"{b['mu0_sd']:.3f}** (sf {b['sf']:.3f}, sys {b['sys']:.2f}, half {b['half']:.3f}) | {b['ebv']:.3f} +- {b['ebv_sd_lit']:.3f} -> "
      f"{b['ebv']:.3f} +- {b['ebv_sd']:.3f} | **{b['E68']:.4f} +- {b['E68_sd']:.4f}** | {b['mu606']:.3f} +- {b['mu606_sd']:.3f} | "
      f"{b['box_mu0'][0]:.3f}-{b['box_mu0'][1]:.3f} | {b['box_E68'][0]:.4f}-{b['box_E68'][1]:.4f} | {b['grid3'][0][0]:.2f}-"
      f"{b['grid3'][0][1]:.2f} / {b['grid3'][1][0]:.3f}-{b['grid3'][1][1]:.3f} | {b['grid4'][0][0]:.2f}-{b['grid4'][0][1]:.2f} / "
      f"{b['grid4'][1][0]:.3f}-{b['grid4'][1][1]:.3f} |")
A("")
A("Lengen column: mu_fit (VizieR) with sigma = e_mufit (+) 0.04 zero point. 47 Tuc sys is 0.04, not 0.05: its distance is EBs +")
A("SMC-referenced Gaia parallax + kinematics, set by the EB Teff scale (L8 sect. 6).")
A("")
A("Family inputs (mu0, sigma) as used, transcribed from the L reports (each value read in the original by the L agent unless")
A("that report marks it otherwise), after the F1 reddening moves and sigma inflation (`S1_scripts/make_boxes.py`):")
for cl in ORDER:
    b = core[cl]
    fams = "; ".join(f"{n} {v:.3f} +- {s:.3f}" for n, v, s in b["families"])
    A(f"- **{cl}** ({SRC[cl]}): {fams}; Lengen 2026 {b['lengen'][0]:.4f} +- {b['lengen'][1]:.3f}. E(B-V) sources: {b['ebv_src']}.")
A("")
A("**Isochrone-fit cross-checks (not centres), new in F1: CARMA V** (arXiv:2608.27611, accepted A&A; BaSTI fits to HST ACS")
A("F606W/F814W; Table `tab:results` l.122-165 read in the original by CRITIC W10): NGC 4147 DM 16.43 +- 0.01, E(B-V) 0.00 +- 0.01")
A("(+0.14 mag beyond our mu0 16.29 and 2 sigma below our E(B-V) 0.021); NGC 5053 16.15 +0.02/-0.01, 0.01 +- 0.01 (our 16.13,")
A("0.015); NGC 5466 16.00 +0.01/-0.02, 0.00 +- 0.01 (our 15.95, 0.015); M15 15.08 +- 0.01, 0.08 +- 0.00 (our 15.12, 0.095). DM is a")
A("true modulus as in CARMA II (L4). Like the other isochrone fits, CARMA V sits at or beyond the long-distance side of the")
A("isochrone-independent centres for NGC 4147/5053/5466 and below them for M15.")
A("")
A("## 2. Preview log (raw output of the F1 rerun, `S1_scripts/F1_preview_<fit>.out`; the S1 log is in `F1_scripts/before/BOXES.md`)")
A("")
A("Script `S1_scripts/preview.py` (adapted copy of `audit/A3_scripts/distance_prior_test_v2.py`), frozen `posterior.weigh`.")
A("'REPRODUCES' = age mean, sd, rows and runs equal the production posterior_summary.csv. Variants: prod, box, prior, pr_noL /")
A("pr_all (prior centred on m_noL / m_all), pr_Ecl (sd(E68) (+) 0.02), pr_pcl (production cell x prior).")
A("```")
for f in FITS:
    A(open(f"{H}/S1_scripts/F1_preview_{f}.out").read().rstrip())
A("```")
A("")
A("NGC 6791 (`S1_scripts/ngc6791_box.py` -> `ngc6791_box.out`; unchanged by F1: no Lengen ladder, no Cerny/Kaluzny/BV21 inputs):")
i0 = old.index("NGC 6791 (`S1_scripts/ngc6791_box.py` -> `ngc6791_box.out`), paper real-data run, compare_real.py weighting:")
for ln in old[i0 + 1:i0 + 7]:
    A(ln)
A("")
A(open(f"{H}/F1_scripts/sections_3_4.md").read().strip("\n"))
A("")
j0 = [k for k, l in enumerate(old) if l.startswith("### NGC 6791 (own convention")][0]
j1 = [k for k, l in enumerate(old) if l.startswith("## 5. What the previews show")][0]
out.extend(old[j0:j1])
# section 5
A("## 5. What the previews show (existing grids; inference marked as such)")
A("")
A("* = truncated by the existing grid (>= 2 % weight on a grid edge that cuts into the new box; not a final number);")
A("‡ = >= 5 % at the age ceiling. Same flags for production. 'ladder range' = prior age with the centre at m_noL .. m_all.")
A("")
A("| fit | production | (i) new box | (ii) prior | ladder range (m_noL .. m_all) | prior - production | truncation of (ii) |")
A("|---|---|---|---|---|---|---|")


def fl(p):
    return ("*" if p["truncating_any"] >= 0.02 else "") + ("‡" if p["age_ceiling"] >= 0.05 else "")


for f in FITS:
    p = json.load(open(f"{H}/S1_scripts/preview_{f}.json"))
    pr = p["prior"]
    te = {k: v for k, v in pr["truncating_edge"].items() if v >= 0.005}
    tr = ", ".join(f"{100*v:.1f} % at {k.replace('_', ' ')}" for k, v in te.items()) or "none"
    if pr["age_ceiling"] >= 0.05:
        tr += f"; {100*pr['age_ceiling']:.0f} % at the age ceiling"
    bx = p["box"]
    A(f"| {f} | {p['prod']['age']:.2f} +- {p['prod']['sd']:.2f}{fl(p['prod'])} ({p['prod']['runs']}) | {bx['age']:.2f} +- {bx['sd']:.2f}{fl(bx)} ({bx['runs']}) | "
      f"**{pr['age']:.2f} +- {pr['sd']:.2f}{fl(pr)}** ({pr['runs']}) | {p['prior_noL']['age']:.2f} .. {p['prior_all']['age']:.2f} | "
      f"{pr['age']-p['prod']['age']:+.2f} | {tr} |")
A("| NGC 6791 (paper real run) | 8.37 +- 0.70* | 7.64 +- 0.62* | 7.25 +- 0.56* | (no ladder) | -1.12 | yes (BC problem first, sect. 4) |")
A("")
A("""- All 12 GC production posteriors are reproduced exactly (age mean, sd, rows, runs) by `preview.py`; NGC 6791 reproduces
  comparison_real.txt (8.370 +- 0.701, 9272 rows, 3404 sets).
- **The F1 fixes (exact Lengen inputs, consistent reddening moves, BV21-subdwarf sigma) move the adopted-centre prior ages
  by <= 0.06 Gyr** (NGC 5053 +0.06, NGC 6362 -0.05, all others <= 0.02).
- **The +-3 sigma flat boxes are wider than the old (Ying Table 4) boxes in mu606 for every cluster** (old 0.30-0.40 mag;
  new rectangles 0.48-0.75 mag), because the literature distances carry 0.05-0.10 mag total uncertainty and the box is
  +-3 sigma in implied mu0 plus the E68 shear. Inside the existing grids they cut little: for NGC 4147 and 5053 the new box
  contains the whole grid (age = production), for NGC 5466 and 6362 it removes < 2 % of the weight. Where they do cut
  (M15, 47 Tuc, M30, M55) they cut on E68 (and for 47 Tuc remove the D17 cut). A flat box this wide does not constrain the
  age along the KS valley; it only stops the fit leaving the literature range.
- **The Gaussian prior is what moves the ages**: +0.35 to +0.87 Gyr for NGC 4147 (both sets), 5053, 5466 and M55 (their W
  posteriors sit on the long-distance side: implied mu0 16.37/16.44 vs 16.29, 16.24 vs 16.13, 16.13 vs 15.95; M55 goes older
  because the prior raises E68 at fixed mu, as L3 found), ~0 for NGC 6362, 47 Tuc and M15, and it shrinks the sds of the
  broad posteriors (NGC 6362 1.31 -> 0.88, M55 1.20 -> 0.70).
- **The ladder choice is as large as the prior shift itself for the small-N clusters**: NGC 5053 13.43 .. 14.68 (1.26 Gyr),
  NGC 4147 W 14.14 .. 14.88, NGC 5466 11.66 .. 12.26, NGC 6362 12.14 .. 12.55, NGC 4147 Ying-iso 12.76 .. 13.07; <= 0.17 Gyr for
  M15, 47 Tuc, M30, M55. This is one common systematic (all clusters move together).
- **Still truncated by the existing grids** (not final numbers): NGC 4147 (both; mu top), NGC 5053 and 5466 (mu bottom:
  the true ages are older still, by the valley slope), M30 and M55 W (mu bottom; ~4 % already at the age ceiling),
  M15 DSEP4 (mu top, small), NGC 6791. Untruncated: NGC 6362, 47 Tuc (both), M15 W (but 18 % at the 16 Gyr ceiling), M15 Ying iso.
- **Isochrone failures stay failures**: M15 W puts 15 % of the prior-weighted posterior at or below the box's E68 floor
  (0.064; it wants ~0.03) and 18 % at the 16 Gyr ceiling; M30 W 16 % at/below its E68 floor 0.014; M15 DSEP4 sits at the box's
  high-mu0 edge (implied mu0 15.29 vs 15.12 +- 0.07, +2.4 sigma). The prior cannot rescue these (audit F12); it only stops the
  box from being what sets their ages.
- 47 Tuc: the literature prior gives the same ages as the D17 cut (11.64 / 11.88 vs 11.72 / 11.87): the D17 cut was doing,
  crudely, what the prior does. With the D17 cut removed and only the flat box, both go 0.2-0.5 Gyr younger (as the
  whole-grid fits in audit F06), with weight on the box's high-mu0 edge.
- **Cell selection does not matter**: taking the production cell per (run, age) and then multiplying by the prior gives the
  same ages within 0.03 Gyr as choosing the cell by KS-density x prior (variant ii-d in sect. 4).
- **An extra 0.02 isochrone-colour term on the E68 prior** (E68 also absorbs colour zero-point errors of the isochrones)
  changes the ages by <= 0.21 Gyr, except M15 DSEP4 (-0.27) and M15 Ying-iso (+0.33) (variant ii-c). A sensitivity check,
  not the default.
- Our L-report-to-rule changes matter little for the ages (inference from the L reports' own reweightings): L2's 12.40 +- 0.90
  for NGC 6362 vs ours 12.35 +- 0.88; L5's 14.44 (mu0 prior only, centre 16.15, sd 0.08) vs ours 14.14 (centre 16.13, sd 0.10,
  plus E68 prior); L6's 11.80 vs 11.93; L3's 15.80 vs 16.05.
""")
k6 = [k for k, l in enumerate(old) if l.startswith("## 6. Recommendation")][0]
k7 = [k for k, l in enumerate(old) if l.startswith("## 7. Caveats")][0]
s6 = "\n".join(old[k6:k7])
r6 = [("covers at least +-4 sigma of it** (the `prior4s` dm_grid / ebv_grid of section 3); report the flat +-3 sigma box only as a\nsensitivity check.",
       "covers at least +-4 sigma of it** (the `prior4s` dm_grid / ebv_grid of section 3); report the flat +-3 sigma box only as a\n"
       "sensitivity check, and report the m_noL / m_all ladder bracket with every age as a common systematic."),
      ("Practical points: (a) in the posterior, choose the best cell per (run, age) by the product KS-density x prior (as done\nhere; production's min-KS choice ignores the prior);",
       "Practical points: (a) in the posterior, choose the best cell per (run, age) by the product KS-density x prior (as done\n"
       "here). This is a change to the production rule, but it does not matter: the production cell then x prior agrees within\n0.03 Gyr (sect. 5);")]
for a, b in r6:
    assert s6.count(a) == 1, a[:40]
    s6 = s6.replace(a, b)
s6 = s6.replace("cost 2.3-6.3x the current cells per age (section 3); the 3-sigma rectangles\n1.6-4.1x;", "cost 2.3-5.7x the current cells per age (section 3); the 3-sigma rectangles\n1.6-3.7x;")
A(s6)
s7 = "\n".join(old[k7:])
s7 = s7.replace("- No git commit was made (CONTEXT: the driver backs up code at the end).\nEND OF REPORT", "")
A(s7.rstrip())
A("""- F1: the BV21-subdwarf reddening term uses an estimated MS-fit slope (5 mag per mag of E68, CRITIC W3), not a published
  number; the Cerny slope -1.8 and the Kaluzny -3.1 E relation ignore the partial compensation through the EB Teff / HB colour
  (L3's estimate for the M55 EB: d mu0/dE ~ 0). All of these move centres by <= 0.01 mag.
- F1: mu0 and E68 are still treated as independent. Reddening-dependent families (EBs, subdwarfs) imply a modest positive
  mu0-E68 correlation; its size was not computed (CRITIC optional, not done).
- No git commit was made (CONTEXT: the driver backs up code at the end).""")
open(f"{H}/BOXES.md", "w").write("\n".join(out) + "\n")
print("written", len(out))
