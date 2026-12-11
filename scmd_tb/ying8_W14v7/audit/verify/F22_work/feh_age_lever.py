#!/usr/bin/env python3
"""F22 verify: age response of each W fit to a uniform Z rescaling (model Z x 1.121 = +0.0496 dex in the W [Fe/H] label).
Linear-response estimate: moving the Gaussian [Fe/H] prior mean by delta shifts the posterior mean age by
Cov_post(age, FeH) / Var_prior(FeH) * delta (exact for a Gaussian prior). Prior variance from the fit's var files (runs.txt).
Cross-check: OLS slope of each run's best-KS age on its var [Fe/H] (combined_2d_ks_results.csv) times delta.
Reads only posterior_weights.csv (usecols), combined results (usecols), var files. Output to stdout."""
import os
import numpy as np
import pandas as pd
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
G = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
DELTA = np.log10(1.121)
FITS = [  # name, fit dir, posterior variant, var dir, var prefix
    ("M15 W (yingbox)", f"{B}/m15_final_W14v7_1000_refined", "posterior_strict_yingbox", f"{G}/m15_1000/var", "varfeh-227."),
    ("M15 W (whole)", f"{B}/m15_final_W14v7_1000_refined", "posterior_strict", f"{G}/m15_1000/var", "varfeh-227."),
    ("47 Tuc W (D17)", f"{B}/tuc_final_W14v7_refined", "posterior_strict_D17", f"{B}/tuc_d4v2_build/var", "varfeh-077."),
    ("NGC 4147 W", f"{B}/ying8_W14v7/fits/NGC4147_refined", "posterior_strict", f"{G}/ngc4147_1000/var", "varfeh-182."),
    ("NGC 5053 W", f"{B}/ying8_W14v7/fits/NGC5053_refined", "posterior_strict", f"{G}/ngc5053_1000/var", "varfeh-225."),
    ("NGC 5466 W", f"{B}/ying8_W14v7/fits/NGC5466_refined", "posterior_strict", f"{G}/ngc5466_1000/var", "varfeh-200."),
    ("NGC 6362 W", f"{B}/ying8_W14v7/fits/NGC6362_refined", "posterior_strict", f"{G}/ngc6362_1000/var", "varfeh-108."),
    ("M55 W", f"{B}/ying8_W14v7/fits/M55_refined", "posterior_strict", f"{G}/m55_1000/var", "varfeh-190."),
    ("M30 W", f"{B}/ying8_W14v7/fits/M30_refined", "posterior_strict", f"{G}/m30_1000/var", "varfeh-231."),
]


def wcol(df):
    for c in ("P_KS_normalized", "weight", "posterior_weight"):
        if c in df.columns:
            return c
    raise KeyError(df.columns.tolist())


print(f"delta = log10(1.121) = {DELTA:.4f} dex (W label shift to reach Ying's Z)")
print(f"{'fit':18s} {'nrun':>5s} {'sd_prior':>8s} {'post<age>':>9s} {'sd_post_feh':>11s} {'corr':>6s} {'dAge(Ying Z - ours)':>20s} {'OLS slope dAge/dFeH':>20s} {'OLS dAge':>9s}")
for name, d, var, vd, pre in FITS:
    pw = f"{d}/{var}/posterior_weights.csv"
    if not os.path.exists(pw):
        print(name, "missing", pw); continue
    hdr = pd.read_csv(pw, nrows=0).columns
    w = wcol(pd.DataFrame(columns=hdr))
    p = pd.read_csv(pw, usecols=["simulation_id", "age_gyr", "FeH", w])
    p = p[p[w] > 0]
    ww = p[w].values / p[w].sum()
    a, x = p.age_gyr.values, p.FeH.values
    ma, mx = (ww * a).sum(), (ww * x).sum()
    cov = (ww * (a - ma) * (x - mx)).sum()
    sx = np.sqrt((ww * (x - mx) ** 2).sum()); sa = np.sqrt((ww * (a - ma) ** 2).sum())
    runs = [int(r) for r in open(f"{d}/runs.txt").read().split()] if os.path.exists(f"{d}/runs.txt") else sorted(set(p.simulation_id))
    feh = {}
    for r in runs:
        f = f"{vd}/{pre}{r}"
        if os.path.exists(f):
            feh[r] = float(open(f).readline().split()[0])
    pf = np.array(list(feh.values()))
    vp = pf.var()
    dage = cov / vp * DELTA
    # OLS of per-run best age on FeH
    c = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["simulation_id", "age_gyr", "ks_statistic"])
    c = c[c.simulation_id.isin(feh)]
    best = c.loc[c.groupby("simulation_id").ks_statistic.idxmin()]
    bx = best.simulation_id.map(feh).values; ba = best.age_gyr.values
    sl = np.polyfit(bx, ba, 1)[0]
    print(f"{name:18s} {len(pf):5d} {np.sqrt(vp):8.3f} {ma:9.2f} {sx:11.3f} {cov/(sx*sa):+6.2f} {dage:+20.3f} {sl:+20.2f} {sl*DELTA:+9.3f}")
