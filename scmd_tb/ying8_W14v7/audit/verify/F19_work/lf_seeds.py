#!/usr/bin/env python3
"""F19 verify: MS luminosity-function lnL vs alpha at a fit's bootstrap cell, with several model seeds and a 20x model,
so model noise can be judged. Reuses A2's iso_block; frozen code. usage: lf_seeds.py fitdir run age mu E label"""
import json, os, sys, time
import numpy as np
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts")
import slope_lf as A
from isochronetoolbox.scmd import Setup, context
from isochronetoolbox.scmd.model import apparent
from isochronetoolbox.scmd.ast import make_scmd_ast
from isochronetoolbox.scmd.pipeline import _window
fit, run, age, mu, E, lab = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
js = json.load(open(f"{fit}/setup.json"))
S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})
ctx = context(S)
rows = A.iso_block(S.iso.format(run=run), age, S.iso_format)
absmag = ctx.absolute(rows); mass = rows["initial_mass"].values
phot = apparent(absmag, mu, E, {"F606W": 1.0, "F814W": 0.0}, "F606W")
V, I = phot["F606W"], phot["F814W"]; o = np.argsort(mass); m, Vs, Is = mass[o], V[o], I[o]
lo, hi = ctx.v_window
win = np.where((Vs >= lo - S.pad) & (Vs <= hi + S.pad))[0]; m_hi = m[win[0]:win[-1]+1].max()
ito = np.argmin(np.where(m < m_hi, Vs - Is, 9)); v_to = Vs[ito]
vcut = v_to + 0.5
msk = np.arange(len(m)) <= ito
m_cut = np.interp(vcut, Vs[msk][::-1], m[msk][::-1]); m_faint = np.interp(hi, Vs[msk][::-1], m[msk][::-1])
obs = ctx.obs3; ms_obs = obs[obs[:, 1] > vcut, 1]
bins = np.arange(vcut, hi + 1e-9, 0.1); n_obs, _ = np.histogram(ms_obs, bins)
ALPHAS = [-2.5, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0]
print(f"[{lab}] MS-LF part: F606W {vcut:.2f}-{hi:.2f}, mass {m_faint:.3f}-{m_cut:.3f} (ratio {m_cut/m_faint:.3f}); n_ms_obs {len(ms_obs)}; alpha used {S.imf_slope}")
out = []
import os
for sd in [int(x) for x in os.environ.get("SEEDS", "11,12,13,14").split(",")]:
    for a in ALPHAS:
        big = make_scmd_ast(np.random.RandomState(S.crn_seed + 1000 * sd), mass, phot, ctx.ast, ctx.fid, int(os.environ.get("MULT", "20")) * ctx.n_target,
                            ctx.v_window, S.pad, a, S.binary_fraction, S.martin_sign, S.cut, S.fid_width, rcut=ctx.rcut,
                            errors=S.ast_errors, extra_sigma=(S.extra_sigma_v, S.extra_sigma_i),
                            extra_sigma_table=S.extra_sigma_table or None)
        p = ctx.points(big); p = p[_window(p, S.ks_window)]
        n_mod, _ = np.histogram(p[p[:, 1] > vcut, 1], bins)
        q = (n_mod + 0.5) / (n_mod + 0.5).sum()
        out.append((sd, a, float((n_obs * np.log(q)).sum()), np.mean(p[:, 1] > vcut)))
out = np.array(out)
for sd in np.unique(out[:, 0]):
    r = out[out[:, 0] == sd]; cf = np.polyfit(r[:, 1], r[:, 2], 2)
    ab = -cf[1] / (2 * cf[0]); ae = np.sqrt(-1 / (2 * cf[0])) if cf[0] < 0 else np.nan
    print(f"  seed {int(sd)}: lnL-lnLmax " + " ".join(f"{a:+.1f}:{l - r[:, 2].max():+.2f}" for a, l in zip(r[:, 1], r[:, 2]))
          + f" | full-range parabola alpha={ab:+.2f}+-{ae:.2f}")
mean = np.array([out[out[:, 1] == a, 2].mean() for a in ALPHAS]); cf = np.polyfit(ALPHAS, mean, 2)
ab = -cf[1] / (2 * cf[0]); ae = np.sqrt(-1 / (2 * cf[0])) if cf[0] < 0 else np.nan
print(f"  seed-mean: " + " ".join(f"{a:+.1f}:{l - mean.max():+.2f}" for a, l in zip(ALPHAS, mean)) + f" | parabola alpha={ab:+.2f}+-{ae:.2f}")
