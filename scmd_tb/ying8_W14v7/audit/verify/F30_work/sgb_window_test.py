#!/usr/bin/env python3
"""F30 verification: NGC 6362 W fit, KS at sampled cells with the production setup (SGB 18.24, zp 31.6287/30.9003)
and with Ying's notebook values (SGB 18.19; + his zp 31.6087/30.88). SGB-tied settings (KS/KDE windows, zp_ref,
ridge_exclude magnitude box) are moved with the SGB exactly as make_setups.py:80-90 builds them.
CRN seed as in production, so variant A reproduces the grid KS.
usage: sgb_window_test.py <n_weighted> <seed>   -> F30_work/sgb_window_test.csv"""
import json, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts")
from slope_lf import iso_block                                    # noqa
from isochronetoolbox.scmd import Setup, context                  # noqa
from isochronetoolbox.scmd.model import apparent                  # noqa
from isochronetoolbox.scmd.ast import make_scmd_ast               # noqa

FIT = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/NGC6362_refined"
OUT = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/verify/F30_work"
nw, seed = int(sys.argv[1]), int(sys.argv[2])
js = json.load(open(f"{FIT}/setup.json"))


def variant(sgb, zp=None):
    d = dict(js)
    ds = round(sgb - js["sgb_v"], 4)
    d["sgb_v"] = sgb
    for k in ("kde_window", "ks_window"):
        d[k] = [js[k][0], [round(js[k][1][0] + ds, 3), round(js[k][1][1] + ds, 3)]]
    d["zp_ref"] = [round(js["zp_ref"][0] + ds, 3), round(js["zp_ref"][1] + ds, 3)]
    d["ridge_exclude"] = [[b[0], [round(b[1][0] + ds, 3), round(b[1][1] + ds, 3)]] for b in js["ridge_exclude"]]
    if zp:
        d["zp_v"], d["zp_i"] = zp
    return Setup(**{k: v for k, v in d.items() if k in Setup.__dataclass_fields__})


V = {"A_prod": variant(18.24), "B_sgb1819": variant(18.19), "C_sgb1819_hiszp": variant(18.19, (31.6087, 30.88))}
t0 = time.time()
C = {k: context(s) for k, s in V.items()}
for k, c in C.items():
    print(k, "n_target", c.n_target, "window", c.v_window, f"{time.time()-t0:.0f}s", flush=True)

w = pd.read_csv(f"{FIT}/posterior_strict/posterior_weights.csv",
                usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized"])
rng = np.random.RandomState(seed)
samp = w.iloc[rng.choice(len(w), nw, replace=False, p=w.P_KS_normalized / w.P_KS_normalized.sum())].copy()
samp["set"] = "strict_weighted"
g = pd.read_csv(f"{FIT}/combined_2d_ks_results.csv",
                usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
best = g.loc[g.groupby(g.age_gyr.round(1)).ks_statistic.idxmin()]
best = best[np.isclose((best.age_gyr * 2) % 1, 0)].copy()      # every 0.5 Gyr
best["set"] = "best_per_age"
cells = pd.concat([samp, best], ignore_index=True)
res = []
for i, r in cells.iterrows():
    S = V["A_prod"]
    rows = iso_block(S.iso.format(run=int(r.simulation_id)), float(r.age_gyr), S.iso_format)
    out = dict(set=r["set"], run=int(r.simulation_id), age=r.age_gyr, mu=r.distance_modulus, E=r.extinction_ebv,
               ks_grid=r.ks_statistic, w=r.get("P_KS_normalized", np.nan))
    for k, s in V.items():
        c = C[k]
        absmag = c.absolute(rows); mass = rows["initial_mass"].values
        phot = apparent(absmag, r.distance_modulus, r.extinction_ebv, {"F606W": 1.0, "F814W": 0.0}, "F606W")
        cat = make_scmd_ast(np.random.RandomState(s.crn_seed), mass, phot, c.ast, c.fid, c.n_target, c.v_window,
                            s.pad, s.imf_slope, s.binary_fraction, s.martin_sign, s.cut, s.fid_width, rcut=c.rcut,
                            errors=s.ast_errors, extra_sigma=(s.extra_sigma_v, s.extra_sigma_i),
                            extra_sigma_table=s.extra_sigma_table or None)
        out[k] = c.stage3(cat)["ks_statistic"]
    res.append(out)
    if i % 20 == 0:
        print(i, f"{time.time()-t0:.0f}s", out, flush=True)
pd.DataFrame(res).to_csv(f"{OUT}/sgb_window_test_s{seed}.csv", index=False)
print(f"done {time.time()-t0:.0f}s")
