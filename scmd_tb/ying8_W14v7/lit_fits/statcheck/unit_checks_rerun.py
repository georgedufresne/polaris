#!/usr/bin/env python3
"""Unit checks of posterior_lit.py on a 150-run subset of the production NGC 4147 W table (STATS.md sect. 3.3).
Each check edits a copy of the table/inputs in tests_stat/unit_dir and compares every variant with the baseline.
    unit_checks.py   -> tests_stat/unit_checks.json (and stdout)"""
import io
import json
import os
import shutil
import sys
from contextlib import redirect_stdout

import numpy as np
import pandas as pd

L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
sys.path.insert(0, L)
import posterior_lit as PL                                           # noqa: E402

SRC = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/NGC4147_refined"
U = f"{L}/statcheck/unit_dir"
os.makedirs(U, exist_ok=True)
rng = np.random.default_rng(5)
cols = PL.COLS
full = pd.read_csv(f"{SRC}/combined_2d_ks_results.csv", usecols=cols)
runs_all = [int(x) for x in open(f"{SRC}/runs.txt").read().split()]
runs = sorted(rng.choice(runs_all, 150, replace=False).tolist())
spare = sorted(set(runs_all) - set(runs))[:5]
base = full[full.simulation_id.isin(runs)].reset_index(drop=True)
lim = json.load(open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/NGC4147/age_limits.json"))
setup = json.load(open(f"{SRC}/setup.json"))
shutil.copy(f"{SRC}/bootstrap_2d_ks_results.csv", f"{U}/bootstrap_2d_ks_results.csv")
json.dump(setup, open(f"{U}/setup.json", "w"))
json.dump(lim, open(f"{U}/age_limits.json", "w"))
boot = pd.read_csv(f"{U}/bootstrap_2d_ks_results.csv").ks_statistic.values
m0, s0 = boot.mean(), boot.std()
pr = PL.prior_of("NGC4147")
KEYS = ["age_mean", "age_sd", "age_median", "rows", "runs", "mu0_mean", "E_mean", "n_eff"]


def run(rows, runs_txt, tag):
    rows.to_csv(f"{U}/combined_2d_ks_results.csv", index=False)
    open(f"{U}/runs.txt", "w").write("".join(f"{r}\n" for r in runs_txt))
    f = io.StringIO()
    with redirect_stdout(f):
        info = PL.main([U, "NGC4147_W", "--out", f"{U}/out_{tag}", "--boot", "300", "--no-plots"])
    return info


def comp(a, b, keys=KEYS):
    d = 0.0
    for k, v in a["variants"].items():
        w = b["variants"].get(k)
        if (v is None) != (w is None):
            return np.inf
        if v is None:
            continue
        for kk in keys:
            d = max(d, abs(v[kk] - w[kk]))
    return d


res = {}
B0 = run(base, runs, "base")
print("baseline prior:", round(B0["variants"]["prior"]["age_mean"], 4), "+-", round(B0["variants"]["prior"]["age_sd"], 4))
# 1 row order
B1 = run(base.sample(frac=1.0, random_state=1), runs, "shuffled")
res["row_order_shuffled_max_diff"] = comp(B0, B1)
res["row_order_mc_sd_equal"] = all(B0["variants"][k]["mc_sd_mean"] == B1["variants"][k]["mc_sd_mean"]
                                   for k in B0["variants"] if B0["variants"][k])
# 2 duplicate rows (30 % of the rows appended again, shuffled)
dup = pd.concat([base, base.sample(frac=0.3, random_state=2)]).sample(frac=1.0, random_state=3)
B2 = run(dup, runs, "dup")
res["duplicate_rows_max_diff"] = comp(B0, B2)
# 3 runs with no passing cell (5 more runs, all their rows KS = m0 + 10 s0)
nop = full[full.simulation_id.isin(spare)].assign(ks_statistic=m0 + 10 * s0)
B3 = run(pd.concat([base, nop]), runs + spare, "nopass")
res["no_pass_runs_max_diff"] = comp(B0, B3, ["age_mean", "age_sd", "rows", "runs", "mu0_mean", "E_mean"])
res["no_pass_runs_total"] = (B0["variants"]["prior"]["runs_total"], B3["variants"]["prior"]["runs_total"])
res["no_pass_runs_n_eff"] = (B0["variants"]["prior"]["n_eff"], B3["variants"]["prior"]["n_eff"])
# 4 E68 truncation: gprior is zero below E = 0 and continuous at E = 0
g = PL.gprior(np.array([16.35, 16.35, 16.35]), np.array([-0.001, 0.0, 0.001]), pr)
res["gprior_E_minus_0.001"] = float(g[0])
res["gprior_E_0_and_0.001"] = [float(g[1]), float(g[2])]
#   rows with E < 0 and a very low KS (outside the grid): no effect on the literature variants, counted as outside
neg = base.sample(200, random_state=4).assign(extinction_ebv=-0.003, ks_statistic=m0 - 2 * s0)
B4 = run(pd.concat([base, neg]), runs, "negE")
res["negative_E_rows_max_diff_lit"] = comp({"variants": {k: v for k, v in B0["variants"].items() if k != "prod"}},
                                           {"variants": {k: v for k, v in B4["variants"].items() if k != "prod"}})
res["negative_E_rows_counted_outside"] = B4["rows_outside_grid"]
res["negative_E_rows_change_prod_rule"] = comp({"variants": {"prod": B0["variants"]["prod"]}},
                                               {"variants": {"prod": B4["variants"]["prod"]}})
# 5 age limits applied: rows at/above each run's age limit with a very low KS must not count
above = base.drop_duplicates(["simulation_id"]).copy()
above["age_gyr"] = above.simulation_id.map(lambda r: float(lim[str(int(r))]))
above["ks_statistic"] = m0 - 2 * s0
B5 = run(pd.concat([base, above]), runs, "agelim")
res["rows_at_age_limit_max_diff"] = comp(B0, B5)
# 6 rows outside the grid in mu with a very low KS: excluded from the literature variants
out_g = base.sample(200, random_state=6).assign(distance_modulus=16.90, ks_statistic=m0 - 2 * s0)
B6 = run(pd.concat([base, out_g]), runs, "outgrid")
res["outside_grid_rows_max_diff_lit"] = comp({"variants": {k: v for k, v in B0["variants"].items() if k != "prod"}},
                                             {"variants": {k: v for k, v in B6["variants"].items() if k != "prod"}})
res["outside_grid_rows_counted"] = B6["rows_outside_grid"]
# 7 rows outside the flat literature box but inside the grid (the refit's wider dm_grid), very low KS: the box variant
#   ignores them (the production NGC 4147 grid lies inside the box, so the grid is widened for this check)
json.dump(dict(setup, dm_grid=[15.99, 16.785, 0.01]), open(f"{U}/setup.json", "w"))
B7a = run(base, runs, "outbox_ref")
mu_out = 16.60                                                     # implied mu0 >= 16.60 - 2.68 * 0.03 > box top 16.516
cand = base[(base.extinction_ebv <= 0.03)].sample(200, random_state=7).assign(distance_modulus=mu_out, ks_statistic=m0 - 2.5 * s0)
B7 = run(pd.concat([base, cand]), runs, "outbox")
res["outside_box_rows_n"] = int(len(cand))
res["outside_box_rows_box_variant_diff"] = comp({"variants": {"box": B7a["variants"]["box"]}},
                                                {"variants": {"box": B7["variants"]["box"]}})
res["outside_box_rows_prior_variant_age_shift"] = B7["variants"]["prior"]["age_mean"] - B7a["variants"]["prior"]["age_mean"]
res["outside_box_rows_prod_rule_age_shift"] = B7["variants"]["prod"]["age_mean"] - B7a["variants"]["prod"]["age_mean"]
json.dump(setup, open(f"{U}/setup.json", "w"))
# 9 no cell passes anywhere: every variant is None, the script still writes its outputs
B9 = run(base.assign(ks_statistic=m0 + 10 * s0), runs, "nonepass")
res["no_cell_passes_all_none"] = (all(v is None for k, v in B9["variants"].items() if k not in ("prior_shift", "prior_dgauss"))
                                  and B9["primary"] is None)      # shifted null / dgauss admit the best cell by construction
res["no_cell_passes_prior_shift_rows"] = None if B9["variants"]["prior_shift"] is None else B9["variants"]["prior_shift"]["rows"]
res["no_cell_passes_outputs"] = sorted(os.listdir(f"{U}/out_nonepass"))
# 8 the strict rule re-implemented with a canonical tie-break = posterior.weigh
res["reimplementation_vs_weigh_age_diff_base"] = B0["reimplementation_vs_weigh_age_diff"]
ok = (res["row_order_shuffled_max_diff"] < 1e-9 and res["row_order_mc_sd_equal"] and res["duplicate_rows_max_diff"] < 1e-9
      and res["no_pass_runs_max_diff"] < 1e-9 and res["gprior_E_minus_0.001"] == 0 and res["gprior_E_0_and_0.001"][0] > 0
      and res["negative_E_rows_max_diff_lit"] < 1e-9 and res["rows_at_age_limit_max_diff"] < 1e-9
      and res["outside_grid_rows_max_diff_lit"] < 1e-9 and res["outside_box_rows_box_variant_diff"] < 1e-9
      and res["outside_box_rows_n"] > 0 and res["no_cell_passes_all_none"])
res["ALL_PASS"] = bool(ok)
json.dump(res, open(f"{L}/statcheck/unit_checks_rerun.json", "w"), indent=1, default=float)
print(json.dumps(res, indent=1, default=float))
