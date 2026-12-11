#!/usr/bin/env python3
"""Item 4: rescore Ying's own isochrones (his Zenodo HDF5 -> why/iso_ying via convert_ying_iso_why.py) in our pipeline
(frozen code, the production M30/M55 setup with only iso/iso_format changed: why/setup_<CL>_yingiso.json), for chosen
(run, age): KS at his own best (mu, E) for that (run, age) (from Catherine/<CL>/utile/*2dks*.csv), then a local (mu, E)
optimisation (coarse 7x7: mu +-0.06 by 0.02, E +-0.03 by 0.01, E >= 0; fine 5x5: mu +-0.01 by 0.005, E +-0.005 by 0.0025),
all with RandomState(crn_seed) and n_target as production.  z uses the production null of the cluster's W fit (the null
does not depend on the isochrones, audit F65-F67).
usage: rescore.py <CL> <label> run:age ...    -> why/rescore_<CL>.csv (appended)"""
import json, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context   # noqa
W = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/why"
CL, lab = sys.argv[1], sys.argv[2]
YF = {"M30": "M30/utile/M30_chi2_2dks.csv", "M55": "M55/utile/M55_2dks_chi2.csv"}[CL]
his = pd.read_csv(f"/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/{YF}")
nul = json.load(open(f"/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/{CL}_refined/bootstrap_summary.json"))
nm, ns = nul["ks_mean"], nul["ks_std"]
js = json.load(open(f"{W}/setup_{CL}_yingiso.json")); S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})
ctx = context(S); rows = []
for spec in sys.argv[3:]:
    run, age = int(spec.split(":")[0]), float(spec.split(":")[1]); t0 = time.time()
    h = his[(his.mc_num == run) & (his.age == int(round(age * 1000)))]
    mu0, E0, ksh = (float(h.dm.iloc[0]), float(h.red.iloc[0]), float(h.chi2.iloc[0])) if len(h) else (np.nan, np.nan, np.nan)
    _, make = ctx.model(run, age)
    ks = lambda mu, E: ctx.stage3(make(np.random.RandomState(S.crn_seed), mu, E))["ks_statistic"]
    k_his = ks(mu0, E0) if len(h) else np.nan
    best = (k_his, mu0, E0) if len(h) else (9, float(np.mean(S.dm_grid[:2])), 0.05)
    for dmu, dE, n in ((0.02, 0.01, 3), (0.005, 0.0025, 2)):
        c0 = best
        for i in range(-n, n + 1):
            for j in range(-n, n + 1):
                mu, E = c0[1] + i * dmu, max(0.0, c0[2] + j * dE)
                k = ks(mu, E)
                if k < best[0]: best = (k, mu, E)
    r = dict(cluster=CL, label=lab, run=run, age=age, cocoef=float(open(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/{CL.lower()}_1000/var/" +
             [f for f in os.listdir(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/{CL.lower()}_1000/var") if f.endswith(f".{run}")][0]).read().split("\n")[20].split()[0]),
             his_mu=mu0, his_E=E0, his_ks_hispipe=ksh, ks_at_his_cell=k_his, z_at_his_cell=(k_his - nm) / ns,
             best_ks=best[0], best_mu=best[1], best_E=best[2], best_z=(best[0] - nm) / ns, passes=(best[0] - nm) / ns <= 3)
    rows.append(r)
    f = f"{W}/rescore_{CL}.csv"; pd.DataFrame([r]).to_csv(f, mode="a", header=not os.path.exists(f), index=False)
    print(f"{CL} {run} {age}: cocoef {r['cocoef']:.3f}; his cell ({mu0:.3f}, {E0:.4f}) his KS {ksh:.4f} -> ours {k_his:.5f} (z {r['z_at_his_cell']:+.2f}); "
          f"local best ({best[1]:.3f}, {best[2]:.4f}) KS {best[0]:.5f} z {r['best_z']:+.2f}  [{time.time() - t0:.0f}s]", flush=True)
