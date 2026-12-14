#!/usr/bin/env python3
"""Item 3: where in the CMD a cell misfits. For each (run, age, mu, E) cell of a setup (frozen production code,
m15_final_W14v7_1000/code): (1) the production catalogue (RandomState(crn_seed), n_target) and its KS, to check that the
cell reproduces the production table; (2) a big model, NBIG catalogues with seeds crn_seed+1.. concatenated; observed minus
model per CMD region (star-count fraction, median colour offset of the ridge in 0.05-mag V bins, colour width) and the
share of observed stars whose 2D-ECDF difference d exceeds the cell's 95th percentile, by region; (3) a Hess residual map
saved to npz for the figure.
usage: residuals.py <setup.json> <label> <msto_v> run:age:mu:E[:tag] ...   -> why/resid_<label>.csv, why/resid_<label>_<tag>.npz"""
import json, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context                # noqa
from isochronetoolbox.scmd.pipeline import _window              # noqa
from isochronetoolbox.scmd.stats import ks_2d                   # noqa
OUT = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo/t7"   # copy of lit_fits/why/residuals.py; only OUT changed
NBIG = 20
setup, lab, msto = sys.argv[1], sys.argv[2], float(sys.argv[3])
js = json.load(open(setup)); S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})
t0 = time.time(); ctx = context(S); print(f"context {time.time() - t0:.0f}s, n_target {ctx.n_target}", flush=True)
obs = ctx.obs3; sgb = S.sgb_v
REG = [("lower RGB", -9, sgb - 0.4), ("SGB", sgb - 0.4, sgb + 0.15), ("turnoff", sgb + 0.15, msto + 0.4),
       ("upper MS", msto + 0.4, msto + 1.0), ("lower MS", msto + 1.0, 99)]
CB = np.arange(S.ks_window[0][0], S.ks_window[0][1] + 1e-9, 0.01); VB = np.arange(S.ks_window[1][0], S.ks_window[1][1] + 1e-9, 0.1)

def ridge(p, lo, hi):
    vb = np.arange(lo, hi, 0.05); out = []
    for a in vb:
        s = (p[:, 1] >= a) & (p[:, 1] < a + 0.05)
        out.append(np.median(p[s, 0]) if s.sum() >= 5 else np.nan)
    return np.array(out)

def width(p):
    c = p[:, 0]; q = np.percentile(c, [16, 84]); return (q[1] - q[0]) / 2

rows = []
for spec in sys.argv[4:]:
    f = spec.split(":"); run, age, mu, E = int(f[0]), float(f[1]), float(f[2]), float(f[3]); tag = f[4] if len(f) > 4 else f"{run}_{age}"
    t1 = time.time()
    _, make = ctx.model(run, age)
    cat = make(np.random.RandomState(S.crn_seed), mu, E)
    ks = ctx.stage3(cat)["ks_statistic"]
    big = np.vstack([make(np.random.RandomState(S.crn_seed + k), mu, E) for k in range(1, NBIG + 1)])
    p = ctx.points(big); p = p[_window(p, S.ks_window)]
    ksb, d = ks_2d(obs, p, ctx.obs3_cdf, S.ks_percentile)
    thr = np.percentile(d, 95)
    r = dict(label=lab, tag=tag, run=run, age=age, mu=mu, E=E, ks_prod=ks, ks_big=ksb, n_obs=len(obs), n_mod=len(p))
    for nm, lo, hi in REG:
        so = (obs[:, 1] >= lo) & (obs[:, 1] < hi); sm = (p[:, 1] >= lo) & (p[:, 1] < hi)
        fo, fm = so.mean(), sm.mean()
        r[f"{nm}|f_obs"] = fo; r[f"{nm}|f_mod"] = fm; r[f"{nm}|z_count"] = (fo - fm) / np.sqrt(fm * (1 - fm) / len(obs))
        vlo, vhi = max(lo, S.ks_window[1][0]), min(hi, S.ks_window[1][1])
        ro, rm = ridge(obs[so], vlo, vhi), ridge(p[sm], vlo, vhi)
        r[f"{nm}|dcol_ridge"] = np.nanmedian(ro - rm)
        r[f"{nm}|width_obs"] = width(obs[so]) if so.sum() > 10 else np.nan; r[f"{nm}|width_mod"] = width(p[sm]) if sm.sum() > 10 else np.nan
        r[f"{nm}|share_d>p95"] = np.mean(d[so] > thr) / 0.05 if so.any() else np.nan   # 1 = average
        r[f"{nm}|mean_d"] = d[so].mean() if so.any() else np.nan
    # KS restricted to parts of the CMD (big model; observed ECDF recomputed in each sub-window)
    for nm, lo, hi in (("noRGB", sgb - 0.4, 99), ("MS+TO", sgb + 0.15, 99), ("RGB+SGB", -9, sgb + 0.15), ("MS only", msto + 0.4, 99)):
        so = (obs[:, 1] >= lo) & (obs[:, 1] < hi); sm = (p[:, 1] >= lo) & (p[:, 1] < hi)
        r[f"KS[{nm}]"] = ks_2d(obs[so], p[sm], None, S.ks_percentile)[0]
    print("   sub-window KS (big model): " + "  ".join(f"{k} {v:.5f}" for k, v in r.items() if k.startswith("KS[")), flush=True)
    rows.append(r)
    Ho, _, _ = np.histogram2d(obs[:, 0], obs[:, 1], [CB, VB]); Hm, _, _ = np.histogram2d(p[:, 0], p[:, 1], [CB, VB])
    Hm = Hm * len(obs) / len(p)
    np.savez(f"{OUT}/resid_{lab}_{tag}.npz", Ho=Ho, Hm=Hm, CB=CB, VB=VB, obs=obs, d=d, ridge_v=np.arange(S.ks_window[1][0], S.ks_window[1][1], 0.05),
             ridge_obs=ridge(obs, *S.ks_window[1]), ridge_mod=ridge(p, *S.ks_window[1]), mu=mu, E=E, age=age, run=run, ks=ks, ksb=ksb)
    print(f"{tag}: run {run} age {age} mu {mu} E {E}: KS prod-seed {ks:.5f}, vs big model {ksb:.5f} ({time.time() - t1:.0f}s)", flush=True)
    for nm, lo, hi in REG:
        print(f"   {nm:10s} f_obs {r[nm+'|f_obs']:.4f} f_mod {r[nm+'|f_mod']:.4f} z {r[nm+'|z_count']:+5.1f} | ridge obs-mod {r[nm+'|dcol_ridge']:+.4f} | "
              f"width obs {r[nm+'|width_obs']:.4f} mod {r[nm+'|width_mod']:.4f} | share of d>p95 {r[nm+'|share_d>p95']:.2f} mean d {r[nm+'|mean_d']:.4f}", flush=True)
import os
fo = f"{OUT}/resid_{lab}.csv"; pd.DataFrame(rows).to_csv(fo, mode="a", header=not os.path.exists(fo), index=False)
