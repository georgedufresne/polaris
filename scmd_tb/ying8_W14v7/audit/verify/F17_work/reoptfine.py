"""F17 verify: re-optimise (mu,E) at alpha=-0.84 vs -0.45 for the best 47 Tuc DSEP4 run at one age (seed crn+13).
usage: reopt.py run age mu0 E0"""
import json, sys, time, numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts")
from slope_lf import iso_block, Setup, context, apparent, make_scmd_ast
fit = "/dartfs-hpc/scratch/f007058/scmd_tb/tuc_final_mc_refined"
run, age, mu0, E0 = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
js = json.load(open(f"{fit}/setup.json"))
S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__}); ctx = context(S)
rows = iso_block(S.iso.format(run=run), age, S.iso_format); absmag = ctx.absolute(rows); mass = rows["initial_mass"].values
out = []; t0 = time.time()
for dmu in (-0.01, 0.0, 0.01):
    for dE in (-0.003, -0.0015, 0.0, 0.0015, 0.003):
        mu, E = round(mu0 + dmu, 3), round(max(E0 + dE, 0.0), 4)
        phot = apparent(absmag, mu, E, {"F606W": 1.0, "F814W": 0.0}, "F606W")
        for a in (-0.45, -0.84):
            cat = make_scmd_ast(np.random.RandomState(S.crn_seed + 13), mass, phot, ctx.ast, ctx.fid, ctx.n_target,
                                ctx.v_window, S.pad, a, S.binary_fraction, S.martin_sign, S.cut, S.fid_width,
                                rcut=ctx.rcut, errors=S.ast_errors, extra_sigma=(S.extra_sigma_v, S.extra_sigma_i),
                                extra_sigma_table=S.extra_sigma_table or None)
            ks = np.nan if cat is None else ctx.stage3(cat)["ks_statistic"]
            out.append(dict(run=run, age=age, mu=mu, E=E, alpha=a, ks=ks))
    print(f"dmu {dmu} done {time.time()-t0:.0f}s", flush=True)
r = pd.DataFrame(out); r.to_csv(f"reoptfine_{run}_{age}.csv", index=False)
print(r.pivot_table(index=["mu", "E"], columns="alpha", values="ks").to_string(float_format=lambda v: f"{v:.4f}"))
print(r.groupby("alpha").ks.min())
