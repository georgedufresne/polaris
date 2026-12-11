#!/usr/bin/env python3
"""A2 audit (read-only on the fits): how the 2D-KS age landscape moves with the PDMF slope.
For each age (1-Gyr steps) take the NCELL lowest-KS cells of the refined production results at that age; re-draw each
cell with the frozen code and setup (common random numbers, production seed crn_seed and one extra seed) for every
alpha in the list, and report per age the minimum and the mean KS over those cells, and how many pass the strict cut
(null mean + 3 sigma from bootstrap_summary.json).  The alpha_used / production-seed KS must reproduce the production
values (checked and printed).
usage: age_impact.py <fit dir> <alphas, comma-separated> <ages, comma-separated> <ncell> <label> [max cells per run]
       [mu_lo mu_hi E_lo E_hi]  (optional prior box applied when picking the cells, as the reported posteriors)"""
import json, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts")
from slope_lf import iso_block, Setup, context, apparent, make_scmd_ast   # noqa: E402

SEEDS = tuple(int(x) for x in os.environ.get("A2_SEEDS", "0,7").split(","))
OUT = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/verify/F19_work"


def main():
    fit, alphas, ages, ncell, lab = sys.argv[1], [float(x) for x in sys.argv[2].split(",")], \
        [float(x) for x in sys.argv[3].split(",")], int(sys.argv[4]), sys.argv[5]
    per_run = int(sys.argv[6]) if len(sys.argv) > 6 else 2
    box = [float(x) for x in sys.argv[7:11]] if len(sys.argv) > 10 else None
    t0 = time.time()
    js = json.load(open(f"{fit}/setup.json"))
    S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})
    ctx = context(S)
    boot = json.load(open(f"{fit}/bootstrap_summary.json"))
    cut = boot["ks_mean"] + 3 * boot["ks_std"]
    res = pd.read_csv(f"{fit}/combined_2d_ks_results.csv",
                      usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    coef = {"F606W": 1.0, "F814W": 0.0}
    rows_out = []
    for age in ages:
        sub = res[np.isclose(res.age_gyr, age)].sort_values("ks_statistic")
        if box:
            sub = sub[(sub.distance_modulus >= box[0] - 1e-6) & (sub.distance_modulus <= box[1] + 1e-6)
                      & (sub.extinction_ebv >= box[2] - 1e-6) & (sub.extinction_ebv <= box[3] + 1e-6)]
        sub = sub.groupby("simulation_id", sort=False).head(per_run).head(ncell)   # at most per_run cells per run
        for _, c in sub.iterrows():
            run = int(c.simulation_id)
            rows = iso_block(S.iso.format(run=run), age, S.iso_format)
            absmag = ctx.absolute(rows)
            mass = rows["initial_mass"].values
            phot = apparent(absmag, c.distance_modulus, c.extinction_ebv, coef, "F606W")
            for a in alphas:
                for sd in SEEDS:
                    cat = make_scmd_ast(np.random.RandomState(S.crn_seed + sd), mass, phot, ctx.ast, ctx.fid,
                                        ctx.n_target, ctx.v_window, S.pad, a, S.binary_fraction, S.martin_sign, S.cut,
                                        S.fid_width, rcut=ctx.rcut, errors=S.ast_errors,
                                        extra_sigma=(S.extra_sigma_v, S.extra_sigma_i),
                                        extra_sigma_table=S.extra_sigma_table or None)
                    ks = np.nan if cat is None else ctx.stage3(cat)["ks_statistic"]
                    rows_out.append(dict(label=lab, age=age, run=run, mu=c.distance_modulus, E=c.extinction_ebv,
                                         ks_prod=c.ks_statistic, alpha=a, seed=sd, ks=ks))
        print(f"  age {age}: {len(sub)} cells done ({time.time() - t0:.0f}s)", flush=True)
    r = pd.DataFrame(rows_out)
    f = f"{OUT}/age_impact_seeds.csv"
    r.to_csv(f, mode="a", header=not os.path.exists(f), index=False)
    au = S.imf_slope
    chk = r[(np.isclose(r.alpha, au)) & (r.seed == 0)]
    print(f"[{lab}] alpha used {au}; strict cut {cut:.5f}; check vs production (alpha used, seed 0): "
          f"max |dKS| = {np.nanmax(np.abs(chk.ks - chk.ks_prod)):.2e} over {len(chk)} cells")
    g = r.groupby(["age", "alpha"])
    t = pd.DataFrame({"min_seed0": g.apply(lambda x: x[x.seed == 0].ks.min()),
                      "min_2seed": g.apply(lambda x: x.groupby(["run", "mu", "E"]).ks.mean().min()),
                      "mean_seed7": g.apply(lambda x: x[x.seed == 7].ks.mean()),
                      "n_pass_seed0": g.apply(lambda x: int((x[x.seed == 0].ks <= cut).sum())),
                      "n_pass_seed7": g.apply(lambda x: int((x[x.seed == 7].ks <= cut).sum()))}).reset_index()
    print(t.pivot(index="age", columns="alpha", values="min_2seed").to_string(float_format=lambda v: f"{v:.4f}"))
    print("  mean KS over the cells, independent seed (crn_seed+7):")
    print(t.pivot(index="age", columns="alpha", values="mean_seed7").to_string(float_format=lambda v: f"{v:.4f}"))
    print("  cells passing the strict cut (seed 0 / seed 7):")
    t["np"] = t.n_pass_seed0.astype(str) + "/" + t.n_pass_seed7.astype(str)
    print(t.pivot(index="age", columns="alpha", values="np").to_string())
    print(f"  total {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
