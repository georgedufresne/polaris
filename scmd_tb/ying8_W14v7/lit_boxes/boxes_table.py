#!/usr/bin/env python3
"""Literature distance / reddening boxes (PNG table), in the style of ../age_table.py (same colours, fonts, banding).
Reads S1_scripts/boxes_core.json (make_boxes.py), S1_scripts/preview_<fit>.json (preview.py) and
S1_scripts/ngc6791_box.json (ngc6791_box.py); writes boxes_table.png and boxes.csv next to this script.
    boxes_table.py"""
import csv
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

H = os.path.dirname(os.path.abspath(__file__))
S1 = f"{H}/S1_scripts"
core = json.load(open(f"{S1}/boxes_core.json"))
n6791 = json.load(open(f"{S1}/ngc6791_box.json"))

NAMES = {"M15": "M15 (NGC 7078)", "47Tuc": "47 Tuc (NGC 104)", "M30": "M30 (NGC 7099)", "M55": "M55 (NGC 6809)",
         "NGC4147": "NGC 4147", "NGC5053": "NGC 5053", "NGC5466": "NGC 5466", "NGC6362": "NGC 6362"}
MU_SRC = {"M15": "RRL T2C kin π HB L26", "47Tuc": "EB π kin WD SD L26", "M30": "π kin SD RRL HB L26",
          "M55": "EB π kin SD HB L26", "NGC4147": "RRL SD HB L26", "NGC5053": "RRL SD HB L26",
          "NGC5466": "RRL SD HB π L26", "NGC6362": "EB π kin RRL SD HB L26"}
E_SRC = {"M15": "SF11 VdB24", "47Tuc": "SF11 spec NaD", "M30": "SF11 DB00 S99", "M55": "SF11 NIR RRL Str",
         "NGC4147": "SF11 VdB24", "NGC5053": "SF11 VdB24", "NGC5466": "SF11 VdB24", "NGC6362": "SF11 RRL"}
FITS = [("M15", "M15_DSEP4", "DSEP4"), ("M15", "M15_W", "W v1.4"), ("M15", "M15_yingiso", "Ying iso"),
        ("47Tuc", "47Tuc_DSEP4", "DSEP4"), ("47Tuc", "47Tuc_W", "W v1.4"), ("M30", "M30_W", "W v1.4"),
        ("M55", "M55_W", "W v1.4"), ("NGC4147", "NGC4147_W", "W v1.4"), ("NGC4147", "NGC4147_yingiso", "Ying iso"),
        ("NGC5053", "NGC5053_W", "W v1.4"), ("NGC5466", "NGC5466_W", "W v1.4"), ("NGC6362", "NGC6362_W", "W v1.4")]
TRUNC = 0.02   # weight share on existing-grid edges that cut into the new box above which a preview is "truncated"


def flags(p, cov, kind):
    """'*' = truncated by the existing grid (not a final number); '‡' = >= 5 % at the age ceiling;
    '§' = >= 5 % on the new box's own edges (box variant only)."""
    f = ""
    if p is None:
        return f
    if p["truncating_any"] >= TRUNC and cov < 0.99:
        f += "*"
    if p["age_ceiling"] >= 0.05:
        f += "‡"
    if kind == "box" and sum(p["box_edge"].values()) >= 0.05:
        f += "§"
    return f


def a(p, f=""):
    return "no pass" if p is None else f"{p['age']:.2f} ± {p['sd']:.2f}{f}"


table, csvrows = [], []
prev = None
for cl, fit, model in FITS:
    b, fc = core[cl], core["fits"][fit]
    pv = json.load(open(f"{S1}/preview_{fit}.json"))
    cov = fc["coverage"]
    fb, fp = flags(pv["box"], cov["box3s"], "box"), flags(pv["prior"], cov["prior_mass"], "prior")
    fpr = flags(pv["prod"], cov["box3s"], "prod")      # F1: production flagged with the same rule (CRITIC fix 6a)
    br = f"{pv['prior_noL']['age']:.2f}–{pv['prior_all']['age']:.2f}"   # F1: ladder bracket (CRITIC fix 2)
    (yt_m, yt_e) = b["ying_t4"]
    first = cl != prev
    prev = cl
    g3 = b["grid3"]
    table.append([NAMES[cl] if first else "", model,
                  f"{b['mu0']:.2f} ± {b['mu0_sd']:.2f}" if first else "", MU_SRC[cl] if first else "",
                  f"{b['ebv']:.3f} ± {b['ebv_sd']:.3f}" if first else "", E_SRC[cl] if first else "",
                  f"{g3[0][0]:.2f}–{g3[0][1]:.2f}" if first else "", f"{g3[1][0]:.3f}–{g3[1][1]:.3f}" if first else "",
                  f"{yt_m[0]:.2f}–{yt_m[1]:.2f} / {yt_e[0]:.2f}–{yt_e[1]:.2f}" if first else "",
                  a(pv["prod"], fpr), a(pv["box"], fb), a(pv["prior"], fp), br])
    ad3, ad4 = fc["additions"]["box3s"], fc["additions"]["prior4s"]
    csvrows.append(dict(
        cluster=cl, fit=fit, isochrones=model, mu0=round(b["mu0"], 3), mu0_sd=round(b["mu0_sd"], 3),
        ebv=b["ebv"], ebv_sd=round(b["ebv_sd"], 3), E68=round(b["E68"], 4), E68_sd=round(b["E68_sd"], 4),
        mu606_center=round(b["mu606"], 3), R=2.68,
        box_mu0_lo=round(b["box_mu0"][0], 3), box_mu0_hi=round(b["box_mu0"][1], 3),
        box_E68_lo=round(b["box_E68"][0], 4), box_E68_hi=round(b["box_E68"][1], 4),
        grid3_mu606_lo=g3[0][0], grid3_mu606_hi=g3[0][1], grid3_E68_lo=g3[1][0], grid3_E68_hi=g3[1][1],
        grid4_mu606_lo=b["grid4"][0][0], grid4_mu606_hi=b["grid4"][0][1], grid4_E68_lo=b["grid4"][1][0],
        grid4_E68_hi=b["grid4"][1][1], ying_t4_mu=f"{yt_m[0]}-{yt_m[1]}", ying_t4_E=f"{yt_e[0]}-{yt_e[1]}",
        existing_grid_mu=f"{fc['grid_mu606'][0]}-{fc['grid_mu606'][1]}", existing_grid_E=f"{fc['grid_E68'][0]}-{fc['grid_E68'][1]}",
        coverage_box3s=round(cov["box3s"], 3), coverage_box2s=round(cov["box2s"], 3), coverage_prior_mass=round(cov["prior_mass"], 3),
        add3_dm_grid=ad3["dm_grid"], add3_ebv_grid=ad3["ebv_grid"], add4_dm_grid=ad4["dm_grid"], add4_ebv_grid=ad4["ebv_grid"],
        production=fc["production"],
        age_prod=round(pv["prod"]["age"], 2), age_prod_sd=round(pv["prod"]["sd"], 2), runs_prod=pv["prod"]["runs"],
        age_box=round(pv["box"]["age"], 2) if pv["box"] else None, age_box_sd=round(pv["box"]["sd"], 2) if pv["box"] else None,
        runs_box=pv["box"]["runs"] if pv["box"] else 0, flags_box=fb, flags_prod=fpr,
        age_prior=round(pv["prior"]["age"], 2), age_prior_sd=round(pv["prior"]["sd"], 2), runs_prior=pv["prior"]["runs"],
        flags_prior=fp, reproduces_production=pv["reproduces_production"],
        m_noL=round(b["m_noL"], 3), m_all=round(b["m_all"], 3), lengen_mu=b["lengen_input"][0], lengen_stat=b["lengen_input"][1],
        age_prior_noL=round(pv["prior_noL"]["age"], 2), age_prior_noL_sd=round(pv["prior_noL"]["sd"], 2), flags_prior_noL=flags(pv["prior_noL"], cov["prior_mass"], "prior"),
        age_prior_all=round(pv["prior_all"]["age"], 2), age_prior_all_sd=round(pv["prior_all"]["sd"], 2), flags_prior_all=flags(pv["prior_all"], cov["prior_mass"], "prior"),
        age_prior_Ecol=round(pv["prior_Ecol"]["age"], 2), age_prior_Ecol_sd=round(pv["prior_Ecol"]["sd"], 2),
        age_prior_prodcell=round(pv["prior_prodcell"]["age"], 2), age_prior_prodcell_sd=round(pv["prior_prodcell"]["sd"], 2)))

# NGC 6791 (own convention: apparent G modulus, code-scale E(B-V)); preview = paper real-data run
n = n6791
pr = n["preview_paper_real_run"]
cov6 = n["existing_grid"]["coverage"]


def f6(p, cov, kind):
    edge = sum(p["grid_edge"].values())
    return ("*" if (edge >= TRUNC and cov < 0.99) else "") + ("§" if kind == "box" and sum(p["box_edge"].values()) >= 0.05 else "")


table.append(["NGC 6791", "OG (paper fit)", f"{n['mu0_true']:.2f} ± {n['mu0_true_sd']:.2f}", "EB π astero",
              f"{n['ebv_nominal']:.3f} ± {n['ebv_nominal_sd']:.3f}", "SFD×0.88 B19 Str",
              f"G {n['rect3s']['DM'][0]:.2f}–{n['rect3s']['DM'][1]:.2f}", f"{n['rect3s']['E'][0]:.3f}–{n['rect3s']['E'][1]:.3f}",
              "grid 13.23–13.50 / 0.10–0.20 †", f"{pr['production']['age']:.2f} ± {pr['production']['sd']:.2f}{f6(pr['production'], cov6['box3s'], 'prod')}",
              f"{pr['box']['age']:.2f} ± {pr['box']['sd']:.2f}{f6(pr['box'], cov6['box3s'], 'box')}",
              f"{pr['prior']['age']:.2f} ± {pr['prior']['sd']:.2f}{f6(pr['prior'], cov6['prior_mass'], 'prior')}", "no ladder"])

INK, MUTED, RULE, BAND = "#1a1a1a", "#5f5e5a", "#d9d8d4", "#f4f3f0"
head1 = ["Cluster", "Isochrones", "μ0 ± sd", "sources", "E(B−V) ± sd", "sources", "μ606",
         "E68", "μ606 / E68", "production", "new box", "prior", "prior m_noL–m_all"]
GROUPS = [(0.148, "adopted, literature (isochrone-independent)"), (0.430, "new box (±3σ)"), (0.540, "old box (Ying T4)"),
          (0.676, "Age (Gyr), existing grids")]
xs = [0.006, 0.090, 0.148, 0.204, 0.300, 0.362, 0.430, 0.486, 0.540, 0.676, 0.760, 0.844, 0.928]
nrow = len(table)
notes = [
    "μ0: isochrone-independent only; centre = mean of the weighted family means with and without the Gaia-parallax Leavitt-law ladder (L26); sd = formal ⊕ 0.05 ladder (0.04 for 47 Tuc) ⊕ half the L26 split ⊕ 0.10·E68 (R) ⊕ 0.02 (ACS zero point).",
    "E(B−V) Johnson/SF11 scale, sd ≥ max(0.01, 10 %); E68 = 1.06 E(B−V) (sd ⊕ 4 % ⊕ differential reddening); μ606 = μ0 + 2.68 E68. New box = ±3σ in implied μ0 = μ606 − 2.68 E68 and in E68 (E68 ≥ 0); the columns give the rectangle containing it.",
    "Ages: frozen production rule on the EXISTING grids (all columns, production included).  * truncated by the existing grid (≥ 2 % weight on a grid edge that cuts into the new box: not a final number)   ‡ ≥ 5 % at the age ceiling   § ≥ 5 % on the new box's own edges.",
    "Prior range: prior age with the μ0 centre at m_noL (without L26) and at m_all (L26 at full weight). L26's offset from BV21 is a global scale difference, so this range is ONE common systematic for all clusters (do not average it down).",
    "NGC 6791: Gaia; μ0, E(B−V) true/nominal; box in pipeline units (apparent G modulus, code E = E(BP−RP)/1.339); ages = paper real-data run (fehm300 BCs, audit F34), not the mock.  † NGC 6791 is not in Ying+25: the 'old box' entry is the existing grid np.arange(13.23, 13.51, 0.01) × np.arange(0.10, 0.21, 0.01).",
    "Methods: EB eclipsing binaries; π Gaia parallax; kin Gaia/HST kinematics (BV21); SD subdwarf MS fitting; RRL RR Lyrae; T2C type II Cepheids; HB ZAHB alignment to ω Cen DEB (Cerny+20); WD white dwarfs; astero Kepler asteroseismology; L26 Lengen+26 Gaia Leavitt laws.",
    "Refs: BV21 Baumgardt & Vasiliev 2021 MNRAS 505 5957; L26 Lengen+ 2026 A&A 706 A87; SF11 Schlafly & Finkbeiner 2011 ApJ 737 103; VdB24 VandenBerg+ 2024 (arXiv:2311.06913); DB00 Dutra & Bica 2000; S99 Sandquist+ 1999 ApJ 518 262;",
    "      Str Strömgren (Richter+ 1999); NIR Alves+ 2014 via Kaluzny+ 2014; spec Gratton+ 2003; B19 Bayestar19 (Green+ 2019); Ying T4/T7 = Ying+ 2025 ApJ 987 52 Tables 4/7. Details and per-entry sources: BOXES.md.",
    "      HB: Cerny+ 2020 (arXiv:2012.09701); RRL/T2C M15: Bhardwaj+ 2021 ApJ 922 20, Li+ 2023 ApJ 944 88, Muraveva+ 2025 (arXiv:2407.05815); EB: Kaluzny+ 2014 AcA 64 11, Kaluzny+ 2015 AJ 150 155, Thompson+ 2020 MNRAS 492 4254, Brogaard+ 2011 A&A 525 A2 / 2012 A&A 543 A106 (NGC 6791);",
    "      SD: BV21 (dereddened with the DSEP-fit E(6−8) of Dotter+ 2010 ApJ 708 698: not strictly isochrone-free), O'Malley+ 2017 ApJ 838 162, Chaboyer+ 2017 ApJ 835 152; differential reddening Legnardi+ 2023 MNRAS 522 367; R = 2.68 from Fitzpatrick 1999 PASP 111 63 (L0).",
]
fig_h = 0.42 * (nrow + 2) + 0.30 * len(notes) + 0.6
fig, ax = plt.subplots(figsize=(21, fig_h))
ax.set_axis_off()
ax.set_xlim(0, 1)
y0 = nrow + 1.2
ax.text(0.006, nrow + 2.35, "Literature distance / reddening boxes (one rule for all clusters) and what they do to the ages",
        fontsize=14, weight="bold", color=INK, va="center")
for x, c in GROUPS:
    ax.text(x, y0 + 0.5, c, fontsize=9.6, weight="bold", color=INK, va="center")
for x, c in zip(xs, head1):
    ax.text(x, y0, c, fontsize=9.6, weight="bold", color=INK if c != "sources" else MUTED, va="center")
ax.plot([0.003, 0.997], [y0 - 0.45] * 2, color=INK, lw=1)
group = -1
for i, r in enumerate(table):
    y = y0 - 1 - i
    if r[0]:
        group += 1
        if i:
            ax.plot([0.003, 0.997], [y + 0.5] * 2, color=RULE, lw=0.8)
    if group % 2 == 1:
        ax.add_patch(plt.Rectangle((0.003, y - 0.5), 0.994, 1.0, color=BAND, zorder=0, lw=0))
    for j, (x, v) in enumerate(zip(xs, r)):
        ax.text(x, y, v, fontsize=9.6, color=MUTED if j in (1, 3, 5, 8) or v == "no pass" else INK, va="center",
                weight="bold" if j == 0 else "normal")
ax.plot([0.003, 0.997], [y0 - 0.5 - nrow] * 2, color=INK, lw=1)
for k, t in enumerate(notes):
    ax.text(0.006, y0 - 1.1 - nrow - 0.62 * k, t, fontsize=8.3, color=MUTED, va="center")
fig.subplots_adjust(left=0.005, right=0.995, top=0.99, bottom=0.01)
ax.set_ylim(y0 - 1.5 - nrow - 0.62 * len(notes), nrow + 2.8)
out = f"{H}/boxes_table.png"
fig.savefig(out, dpi=170, facecolor="white")
print(out)
for r in table:
    print(" | ".join(r))
with open(f"{H}/boxes.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(csvrows[0]))
    w.writeheader()
    w.writerows(csvrows)
print(f"{H}/boxes.csv")
