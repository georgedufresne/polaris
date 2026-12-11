#!/usr/bin/env python3
"""F18 verification: at a fit's bootstrap cell, observed minus model fraction of KS-window stars fainter than
V_TO + d, for a range of d, with the production alpha and two seeds (5 x n_target each).  A pure count-ratio
(PDMF) offset gives a smooth, monotone difference; a magnitude/shape mismatch near the turnoff gives structure.
usage: fms_profile.py <fit dir> <run> <age> <mu> <E> <label>"""
import json, sys
import numpy as np
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts")
from slope_lf import iso_block, Setup, context, apparent, make_scmd_ast, _window  # noqa
fit, run, age, mu, E, lab = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
js = json.load(open(f"{fit}/setup.json"))
S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})
ctx = context(S)
rows = iso_block(S.iso.format(run=run), age, S.iso_format)
absmag = ctx.absolute(rows); mass = rows["initial_mass"].values
coef = {"F606W": 1.0, "F814W": 0.0} if S.reddening == "evi" else None
phot = apparent(absmag, mu, E, coef, "F606W")
V, I = phot["F606W"], phot["F814W"]
o = np.argsort(mass); m, Vs, Is = mass[o], V[o], I[o]
ito = np.argmin(np.where(m < m.max(), Vs - Is, 9)); v_to = Vs[ito]
obs = ctx.obs3; n = len(obs)
ds = np.array([-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.25])
mods = []
for sd in (0, 7):
    big = make_scmd_ast(np.random.RandomState(S.crn_seed + sd), mass, phot, ctx.ast, ctx.fid, 5 * n, ctx.v_window,
                        S.pad, S.imf_slope, S.binary_fraction, S.martin_sign, S.cut, S.fid_width, rcut=ctx.rcut,
                        errors=S.ast_errors, extra_sigma=(S.extra_sigma_v, S.extra_sigma_i),
                        extra_sigma_table=S.extra_sigma_table or None)
    p = ctx.points(big); p = p[_window(p, S.ks_window)]; mods.append(p)
print(f"[{lab}] n_obs {n}, n_mod {len(mods[0])},{len(mods[1])}, V_TO {v_to:.3f}, alpha {S.imf_slope}")
print("  d    f_obs   f_mod(s0) f_mod(s7)  z(s0)  z(s7)")
for d in ds:
    fo = np.mean(obs[:, 1] > v_to + d)
    f0 = np.mean(mods[0][:, 1] > v_to + d); f1 = np.mean(mods[1][:, 1] > v_to + d)
    se = np.sqrt(fo * (1 - fo) / n * 1.2)
    print(f"{d:+5.2f} {fo:.4f}  {f0:.4f}   {f1:.4f}   {(f0-fo)/se:+5.1f} {(f1-fo)/se:+5.1f}")
# magnitude shift of the observed LF that would remove the d=0.5 offset
fo = np.mean(obs[:, 1] > v_to + 0.5); f0 = np.mean(mods[0][:, 1] > v_to + 0.5)
sh = np.linspace(-0.1, 0.1, 201); fs = [np.mean(mods[0][:, 1] > v_to + 0.5 + s) for s in sh]
print(f"  V shift of the d=0.5 cut that brings the model to f_obs: {sh[np.argmin(np.abs(np.array(fs) - fo))]:+.3f} mag")
