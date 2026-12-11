import json, sys, time, numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts")
from slope_lf import iso_block, Setup, context, apparent, make_scmd_ast
fit = "/dartfs-hpc/scratch/f007058/scmd_tb/tuc_final_mc_refined"
run, age, mu0, E0 = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
js = json.load(open(f"{fit}/setup.json"))
S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__}); ctx = context(S)
rows = iso_block(S.iso.format(run=run), age, S.iso_format); absmag = ctx.absolute(rows); mass = rows["initial_mass"].values
out = []
for a, dEs in ((-0.84, (-0.002, -0.001, -0.0005, 0.0005)), (-0.45, (-0.001, 0.001))):
    for dE in dEs:
        E = round(E0 + dE, 4); phot = apparent(absmag, mu0, E, {"F606W": 1.0, "F814W": 0.0}, "F606W")
        for sd in (13, 21):
            cat = make_scmd_ast(np.random.RandomState(S.crn_seed + sd), mass, phot, ctx.ast, ctx.fid, ctx.n_target,
                                ctx.v_window, S.pad, a, S.binary_fraction, S.martin_sign, S.cut, S.fid_width,
                                rcut=ctx.rcut, errors=S.ast_errors, extra_sigma=(S.extra_sigma_v, S.extra_sigma_i),
                                extra_sigma_table=S.extra_sigma_table or None)
            out.append(dict(run=run, age=age, mu=mu0, E=E, alpha=a, seed=sd, ks=ctx.stage3(cat)["ks_statistic"]))
r = pd.DataFrame(out); r.to_csv(f"reoptE_{run}_{age}.csv", index=False)
print(r.pivot_table(index=["alpha", "E"], columns="seed", values="ks").to_string(float_format=lambda v: f"{v:.4f}"))
