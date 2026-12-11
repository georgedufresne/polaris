"""F13 verify: rescore 47 Tuc DSEP4 D17-box cells (best (mu,E) per (run, age), top-N per age band by production KS)
with the original preset's extra_sigma_table, CRN seed only (as production). Output CSV."""
import json, sys, time
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A7_work")
import numpy as np, pandas as pd
from A7_common import setup
from isochronetoolbox.scmd import context
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
TAB = ((16.0, 0.0074), (17.8, 0.0031), (18.2, 0.004), (18.6, 0.0049), (18.9, 0.0059))
bands = [float(a) for a in sys.argv[1].split(",")]; N = int(sys.argv[2]); out = sys.argv[3]
t0 = time.time()
s = setup("47Tuc", **json.load(open(f"{B}/tuc_final_mc_refined/setup.json")))
ctx = context(s)
c = pd.read_csv(f"{B}/tuc_final_mc_refined/combined_2d_ks_results.csv",
                usecols=['ks_statistic', 'simulation_id', 'age_gyr', 'distance_modulus', 'extinction_ebv'])
c = c[(c.distance_modulus >= 13.15 - 1e-6) & (c.distance_modulus <= 13.45 + 1e-6) & (c.extinction_ebv <= 0.05 + 1e-6)]
c = c.loc[c.groupby(['simulation_id', 'age_gyr']).ks_statistic.idxmin()]
c['band'] = c.age_gyr.round(0)
rows = []
for bnd in bands:
    sel = c[c.band == bnd].nsmallest(N, 'ks_statistic')
    for k, r in enumerate(sel.itertuples()):
        run, age, mu, E = int(r.simulation_id), float(r.age_gyr), float(r.distance_modulus), float(r.extinction_ebv)
        _, make = ctx.model(run, age)
        res = {}
        for lab, tab in (("prod", ()), ("table", TAB)):
            if lab == "prod" and k >= 2:
                continue
            ctx.s.extra_sigma_table = tab
            res[lab] = ctx.compare(ctx.obs3, ctx.obs3_cdf, make(np.random.RandomState(s.crn_seed), mu, E))["ks_statistic"]
            ctx.s.extra_sigma_table = ()
        rows.append(dict(band=bnd, run=run, age=age, mu=mu, E=E, ks_grid=r.ks_statistic,
                         ks_prod_recomp=res.get("prod", np.nan), ks_table=res["table"]))
        print(rows[-1], f"{time.time()-t0:.0f}s", flush=True)
        pd.DataFrame(rows).to_csv(out, index=False)
        if time.time() - t0 > 280:
            sys.exit(0)
