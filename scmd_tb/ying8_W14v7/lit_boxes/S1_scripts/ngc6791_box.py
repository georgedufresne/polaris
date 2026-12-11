#!/usr/bin/env python3
"""S1: NGC 6791 literature box in its own pipeline convention (DM = apparent G modulus of the TO stars, E = code-scale
E(B-V) = E(BP-RP)/1.339, code A_G = 2.740 per E) and a cheap preview on the paper's real-data run (read-only:
scmd_ngc6791_real/OG_paper/filtered_ks_scmd.csv = KS <= 0.0468 rows of ~/combined_2d_ks_results_20251230_000335.csv,
1182 real stars), with the weighting of scmd_ngc6791_real/compare_real.py (KTTAU 0/5 sets, null-KDE weight of the
paper bootstrap, best DM/E per (set, age), age from the 0.1 Gyr histogram).
    ngc6791_box.py -> stdout, S1_scripts/ngc6791_box.json"""
import json

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

S = "/dartfs-hpc/scratch/f007058"
X = f"{S}/scmd_ngc6791_real"
OUT = f"{S}/scmd_tb/ying8_W14v7/lit_boxes/S1_scripts"
RC = 2.740                       # code A_G per code E (A3 F10; L0 gaia_ngc6791.code_values)
# literature (L9_NGC6791.json 'recommended', joint isochrone-independent fit, L9 Part A5/D)
MU0_FORMAL, SYS = 0.051, 0.05    # joint-fit formal error; Gaia-ZP / EB-Teff systematic (L9 A5)
MU0_CODE = 13.08                 # implied code-scale true modulus DM - 2.740 E_code (L9 D: 13.085 CCM-like, 13.052 F99)
SD_RC, ZP = 0.14, 0.005          # R uncertainty (A_G/E_code: CCM-like 2.73, F99 2.51; A_G sd 0.08) ; Gaia G zero point
EBV, EBV_SD = 0.147, 0.020       # nominal E(B-V) (L9 A5, inflated)
K, K_SD = 0.99, 0.036            # E_code per nominal E(B-V): 1.30/1.339 = 0.971 (CCM/O94/CV18/F19), 1.355/1.339 = 1.012 (F99)
DR = 0.01 * K                    # differential reddening rms 0.01 in E(B-V) (Brogaard 2012 map; L9 B4)

e_c = 0.145                      # L9 adopted (mean of the two laws: 0.143 / 0.149)
e_sd = float(np.sqrt((K * max(EBV_SD, 0.01, 0.1 * EBV)) ** 2 + (EBV * K_SD) ** 2 + DR**2))
m_sd = float(max(0.03, np.sqrt(MU0_FORMAL**2 + SYS**2 + (SD_RC * e_c) ** 2 + ZP**2)))
dm_c = MU0_CODE + RC * e_c
res = dict(mu0_true=13.086, mu0_true_sd=0.07, ebv_nominal=EBV, ebv_nominal_sd=EBV_SD, mu0_code=MU0_CODE, mu0_code_sd=m_sd,
           E_code=e_c, E_code_sd=e_sd, DM_G=dm_c, DM_G_sd=float(np.hypot(m_sd, RC * e_sd)))
box_m0 = (MU0_CODE - 3 * m_sd, MU0_CODE + 3 * m_sd)
box_e = (max(0, e_c - 3 * e_sd), e_c + 3 * e_sd)
res.update(box_mu0_code=box_m0, box_E_code=box_e)
for k in (3, 4):
    lo, hi = MU0_CODE - k * m_sd + RC * max(0, e_c - k * e_sd), MU0_CODE + k * m_sd + RC * (e_c + k * e_sd)
    elo, ehi = max(0, e_c - k * e_sd), e_c + k * e_sd
    r = ((np.floor(lo * 100 + 1e-9) / 100, np.ceil(hi * 100 - 1e-9) / 100),
         (np.floor(elo * 200 + 1e-9) / 200, np.ceil(ehi * 200 - 1e-9) / 200))
    lat = ((r[0][0], r[0][1]), (np.floor(r[1][0] * 100 + 1e-9) / 100, np.ceil(r[1][1] * 100 - 1e-9) / 100))
    nm = int(round((lat[0][1] - lat[0][0]) / 0.01)) + 1
    ne = int(round((lat[1][1] - lat[1][0]) / 0.01)) + 1
    res[f"rect{k}s"] = dict(DM=r[0], E=r[1], lattice_DM=lat[0], lattice_E=lat[1], cells_per_age=nm * ne,
                            code=f"np.arange({lat[0][0]:.2f}, {lat[0][1] + 0.005:.3f}, 0.01) x np.arange({lat[1][0]:.2f}, "
                                 f"{lat[1][1] + 0.005:.3f}, 0.01)")
GRID = ((13.23, 13.50), (0.10, 0.20))   # np.arange(13.23,13.51,0.01) x np.arange(0.10,0.21,0.01) (F33; 28 x 11 = 308)
rng = np.random.default_rng(2)
N = 400000
cov = {}
for k in (3, 2):
    m0 = rng.uniform(MU0_CODE - k * m_sd, MU0_CODE + k * m_sd, N)
    e = rng.uniform(max(0, e_c - k * e_sd), e_c + k * e_sd, N)
    dm = m0 + RC * e
    cov[f"box{k}s"] = float(((dm >= GRID[0][0]) & (dm <= GRID[0][1]) & (e >= GRID[1][0]) & (e <= GRID[1][1])).mean())
m0 = rng.normal(MU0_CODE, m_sd, N); e = rng.normal(e_c, e_sd, N); dm = m0 + RC * e
cov["prior_mass"] = float(((dm >= GRID[0][0]) & (dm <= GRID[0][1]) & (e >= GRID[1][0]) & (e <= GRID[1][1])).mean())
res["existing_grid"] = dict(DM=GRID[0], E=GRID[1], cells_per_age=308, coverage=cov)
print(json.dumps({k: v for k, v in res.items()}, indent=1, default=float))

# ---- preview on the paper's real-data run
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
IV = pd.read_csv(f"{S}/analysis_W/initial_vars.csv").rename(columns={"file_id": "simulation_id"}).set_index("simulation_id")
KEEP = set(IV.index[IV.KTTAU.isin([0, 5])])
boot = pd.read_csv(f"{X}/inputs/bootstrap_2d_ks_results.csv")
kde = gaussian_kde(boot.ks_statistic.values, bw_method="scott")
bins = np.arange(3.95, 12.15, 0.1)
ctr = (bins[:-1] + bins[1:]) / 2
d = pd.read_csv(f"{X}/OG_paper/filtered_ks_scmd.csv", usecols=COLS)
d = d[d.simulation_id.isin(KEEP) & (d.ks_statistic <= 0.0468)].copy()
d["w"] = kde(d.ks_statistic.values)
print("paper run grid in file: DM", d.distance_modulus.min(), d.distance_modulus.max(), "E", d.extinction_ebv.min(), d.extinction_ebv.max())


def summ(t, w, tag):
    if t.empty:
        print(f"   {tag}: no cell"); return None
    h, _ = np.histogram(t.age_gyr, bins=bins, weights=w)
    a = float(np.sum(ctr * h / h.sum()))
    p = w / w.sum()
    sd = float(np.sqrt(np.sum(p * (t.age_gyr - np.sum(p * t.age_gyr)) ** 2)))
    dm, e = t.distance_modulus.values, t.extinction_ebv.values
    edge = dict(DM_bottom=float(p[np.abs(dm - 13.23) < 0.005].sum()), DM_top=float(p[np.abs(dm - 13.50) < 0.005].sum()),
                E_bottom=float(p[np.abs(e - 0.10) < 0.005].sum()), E_top=float(p[np.abs(e - 0.20) < 0.005].sum()))
    m0 = dm - RC * e
    bedge = dict(mu0_low=float(p[m0 - box_m0[0] < 0.01].sum()), mu0_high=float(p[box_m0[1] - m0 < 0.01].sum()))
    o = dict(age=a, sd=sd, rows=int(len(t)), runs=int(t.simulation_id.nunique()), DM=float(np.sum(p * dm)),
             E=float(np.sum(p * e)), mu0_code=float(np.sum(p * m0)), grid_edge=edge, box_edge=bedge)
    print(f"   {tag}: age {a:.3f} +- {sd:.3f} ({len(t)} rows, {o['runs']} sets) DM {o['DM']:.3f} E {o['E']:.3f} "
          f"mu0_code {o['mu0_code']:.3f}; grid edges {edge}; box edges {bedge}")
    return o


pv = {}
b = d.loc[d.groupby(["simulation_id", "age_gyr"])["ks_statistic"].idxmin()]
pv["production"] = summ(b, b.w.values, "production (whole grid)")
m0 = d.distance_modulus - RC * d.extinction_ebv
inb = (m0 >= box_m0[0]) & (m0 <= box_m0[1]) & (d.extinction_ebv >= box_e[0]) & (d.extinction_ebv <= box_e[1])
t = d[inb]
t = t.loc[t.groupby(["simulation_id", "age_gyr"])["ks_statistic"].idxmin()]
pv["box"] = summ(t, t.w.values, "new box  intersect grid")
d["pw"] = d.w * np.exp(-0.5 * ((m0 - MU0_CODE) / m_sd) ** 2) * np.exp(-0.5 * ((d.extinction_ebv - e_c) / e_sd) ** 2)
t = d.loc[d.groupby(["simulation_id", "age_gyr"])["pw"].idxmax()]
pv["prior"] = summ(t, t.pw.values, "Gaussian prior (grid)")
res["preview_paper_real_run"] = pv
json.dump(res, open(f"{OUT}/ngc6791_box.json", "w"), indent=1, default=float)
