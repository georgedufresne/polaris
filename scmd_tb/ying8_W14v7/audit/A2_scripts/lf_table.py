#!/usr/bin/env python3
"""A2 audit: observed vs sCMD F606W luminosity function of the fit stars (KS window) at a fit's best cell, for a few PDMF
slopes (sCMD with 5 x n_target stars, production seed, scaled to the observed total).  Shows where in magnitude the
model departs from the data (MS / turnoff / SGB / RGB).
usage: lf_table.py <fit dir> <run> <age> <mu> <E> <label> <alphas comma>"""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts")
from slope_lf import iso_block, Setup, context, apparent, make_scmd_ast, _window   # noqa: E402

fit, run, age, mu, E, lab = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
alphas = [float(x) for x in sys.argv[7].split(",")]
S = Setup(**{k: v for k, v in json.load(open(f"{fit}/setup.json")).items() if k in Setup.__dataclass_fields__})
ctx = context(S)
rows = iso_block(S.iso.format(run=run), age, S.iso_format)
phot = apparent(ctx.absolute(rows), mu, E, {"F606W": 1.0, "F814W": 0.0}, "F606W")
mass = rows["initial_mass"].values
o = np.argsort(mass); c = (phot["F606W"] - phot["F814W"])[o]; v = phot["F606W"][o]
v_to = v[np.argmin(c)]
obs = ctx.obs3
lo, hi = ctx.v_window
edges = np.arange(lo, hi + 1e-9, 0.25)
n_obs, _ = np.histogram(obs[:, 1], edges)
tab = pd.DataFrame({"V_lo": edges[:-1], "V-V_TO": edges[:-1] - v_to, "obs": n_obs})
for a in alphas:
    big = make_scmd_ast(np.random.RandomState(S.crn_seed), mass, phot, ctx.ast, ctx.fid, 5 * ctx.n_target, ctx.v_window,
                        S.pad, a, S.binary_fraction, S.martin_sign, S.cut, S.fid_width, rcut=ctx.rcut, errors=S.ast_errors,
                        extra_sigma=(S.extra_sigma_v, S.extra_sigma_i), extra_sigma_table=S.extra_sigma_table or None)
    p = ctx.points(big); p = p[_window(p, S.ks_window)]
    n, _ = np.histogram(p[:, 1], edges)
    mod = n * len(obs) / len(p)
    tab[f"a{a:+.2f}"] = mod
    tab[f"(o-m)/sig a{a:+.2f}"] = (n_obs - mod) / np.sqrt(mod + 1e-9)
print(f"[{lab}] run {run} {age} Gyr mu {mu} E {E}; V_TO {v_to:.3f}; observed {len(obs)}")
print(tab.to_string(index=False, float_format=lambda x: f"{x:.2f}"))
