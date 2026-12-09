#!/usr/bin/env python3
"""Share of each fit's strict posterior weight on the edges of its (mu, E) box and at the top age, plus the best cell.
    tests/edge_check.py   -> prints the table (saved as tests/edge_check.txt)
Box = the grid in setup.json (for M15 and 47 Tuc the posterior is the Ying/D17 box variant; see the data ranges)."""
import json, os, sys
import pandas as pd
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
FITS = [("M15 DSEP4 (Ying box)", f"{B}/m15_final_mc_refined", "strict_yingbox"),
        ("M15 W (Ying box)", f"{B}/m15_final_W14v7_1000_refined", "strict_yingbox"),
        ("47 Tuc DSEP4", f"{B}/tuc_final_mc_refined", "strict_D17"),
        ("47 Tuc W", f"{B}/tuc_final_W14v7_refined", "strict_D17")]
for cl in ["M30", "M55", "NGC4147", "NGC4147_yingiso", "NGC5053", "NGC5466", "NGC6362"]:
    FITS.append((cl, f"{B}/ying8_W14v7/fits/{cl}_refined", "strict"))
print(f"{'fit':24s} {'mu box':>15s} {'E box':>15s} {'w mu_lo':>7s} {'w mu_hi':>7s} {'w E_lo':>7s} {'w E_hi':>7s} {'w age>=top':>10s}  best cell (age, mu, E)")
for name, g, v in FITS:
    f = f"{g}/posterior_{v}/posterior_weights.csv"
    if not os.path.exists(f):
        print(name, "missing", f); continue
    s = json.load(open(f"{g}/setup.json")) if os.path.exists(f"{g}/setup.json") else {}
    t = pd.read_csv(f, usecols=["ks_statistic", "age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized"])
    w = t["P_KS_normalized"] / t["P_KS_normalized"].sum()
    # box from the posterior-variant box if any, else setup grids
    dm = s.get("dm_grid"); eb = s.get("ebv_grid")
    lo_mu, hi_mu = (dm[0], dm[1]) if dm else (t.distance_modulus.min(), t.distance_modulus.max())
    lo_e, hi_e = (eb[0], eb[1]) if eb else (t.extinction_ebv.min(), t.extinction_ebv.max())
    agetop = max(s.get("ages", [t.age_gyr.max()]))
    tol_mu, tol_e = 0.0051, 0.0011
    wl = w[t.distance_modulus <= lo_mu + tol_mu].sum(); wh = w[t.distance_modulus >= hi_mu - 0.0151].sum()
    el = w[t.extinction_ebv <= lo_e + tol_e].sum(); eh = w[t.extinction_ebv >= hi_e - 0.0036].sum()
    at = w[t.age_gyr >= agetop - 0.05].sum()
    b = t.loc[t.ks_statistic.idxmin()]
    print(f"{name:24s} {lo_mu:7.3f}-{hi_mu:<7.3f} {lo_e:7.4f}-{hi_e:<7.4f} {wl:7.3f} {wh:7.3f} {el:7.3f} {eh:7.3f} {at:10.3f}  "
          f"({b.age_gyr:.1f}, {b.distance_modulus:.3f}, {b.extinction_ebv:.3f}) KS {b.ks_statistic:.4f}; data mu {t.distance_modulus.min():.3f}-{t.distance_modulus.max():.3f} E {t.extinction_ebv.min():.3f}-{t.extinction_ebv.max():.3f}")
