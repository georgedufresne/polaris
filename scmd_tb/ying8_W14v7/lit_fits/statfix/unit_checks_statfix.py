#!/usr/bin/env python3
"""Unit checks of the STATFIX changes to posterior_lit.py (STATCHECK R1, R2, R4, R7, R8a, O3).
    unit_checks_statfix.py  -> statfix/unit_checks_statfix.json (and stdout); scratch inputs in statfix/unit_dir2/"""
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

E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
U = f"{L}/statfix/unit_dir2"
os.makedirs(U, exist_ok=True)
res = {}


def run(d, fit, tag, extra=()):
    f = io.StringIO()
    with redirect_stdout(f):
        return PL.main([d, fit, "--out", f"{U}/out_{tag}", "--boot", "300", "--no-plots", *extra])


def stage(src, runs, tag, rows=None, setup=None, lim_file=None):
    d = f"{U}/{tag}"
    os.makedirs(d, exist_ok=True)
    shutil.copy(f"{src}/bootstrap_2d_ks_results.csv", f"{d}/bootstrap_2d_ks_results.csv")
    json.dump(setup or json.load(open(f"{src}/setup.json")), open(f"{d}/setup.json", "w"))
    shutil.copy(lim_file, f"{d}/age_limits.json")
    open(f"{d}/runs.txt", "w").write("".join(f"{r}\n" for r in runs))
    rows.to_csv(f"{d}/combined_2d_ks_results.csv", index=False)
    return d


rng = np.random.default_rng(11)
# ---------------------------------------------------------------- R1: ceiling flag on a 0.2-Gyr grid (Ying-iso 4147)
SRC = f"{E8}/fits/NGC4147_yingiso_refined"
LIMF = f"{E8}/fits/NGC4147_yingiso/age_limits.json"
lim = {int(k): v for k, v in json.load(open(LIMF)).items()}
full = pd.read_csv(f"{SRC}/combined_2d_ks_results.csv", usecols=PL.COLS)
runs = sorted(rng.choice(sorted(int(x) for x in open(f"{SRC}/runs.txt").read().split()), 200, replace=False).tolist())
sub = full[full.simulation_id.isin(runs)]
d1 = stage(SRC, runs, "yi", sub, lim_file=LIMF)
I1 = run(d1, "NGC4147_yingiso", "yi")
setup = json.load(open(f"{SRC}/setup.json"))
step, tmax = PL.age_step(setup), max(setup["ages"])
# independent: the prior variant's weighted table recomputed, weight at a >= min(lim - 0.2, 16.0)
rows = sub[sub.age_gyr < sub.simulation_id.map(lim) - 1e-6]
boot = pd.read_csv(f"{SRC}/bootstrap_2d_ks_results.csv").ks_statistic.values
m0, s0 = boot.mean(), boot.std()
w = PL.variant(rows, PL.Kernel(boot), m0, s0, PL.prior_of("NGC4147"), mode="prior")
top = np.minimum(w.simulation_id.map(lim).values - 0.2, tmax)
indep = float(w.P_KS_normalized.values[w.age_gyr.values >= top - 1e-6].sum())
old = float(w.P_KS_normalized.values[w.age_gyr.values >= w.simulation_id.map(lim).values - 0.1 - 1e-6].sum())
res["R1_age_step"] = step
res["R1_runs_with_limit_16.2"] = int(sum(1 for r in runs if abs(lim[r] - 16.2) < 1e-6))
res["R1_ceiling_new"] = I1["variants"]["prior"]["age_ceiling"]
res["R1_ceiling_independent"] = indep
res["R1_ceiling_old_rule"] = old
res["R1_ok"] = bool(abs(res["R1_ceiling_new"] - indep) < 1e-12 and (indep > 0) and old == 0.0)

# ---------------------------------------------------------------- base: 150 runs of the production NGC 4147 W table
SRC = f"{E8}/fits/NGC4147_refined"
LIMF = f"{E8}/fits/NGC4147/age_limits.json"
lim = {int(k): v for k, v in json.load(open(LIMF)).items()}
full = pd.read_csv(f"{SRC}/combined_2d_ks_results.csv", usecols=PL.COLS)
runs = sorted(rng.choice(sorted(int(x) for x in open(f"{SRC}/runs.txt").read().split()), 150, replace=False).tolist())
base = full[full.simulation_id.isin(runs)].reset_index(drop=True)
d0 = stage(SRC, runs, "base", base, lim_file=LIMF)
B0 = run(d0, "NGC4147_W", "base")
res["base_prior"] = B0["variants"]["prior"]["age_mean"]

# ---------------------------------------------------------------- R2: pairing and independence of the variant list
bc = PL.BootCounts(300)
c1, c2 = bc(runs), PL.BootCounts(300)(runs)
res["R2_counts_reproducible"] = bool(np.array_equal(c1, c2))
res["R2_counts_cached_same_object"] = bool(bc(runs) is c1)
# paired diff recomputed independently from the weighted tables (posterior_summary files do not hold weights:
# recompute with variant())
rows = base[base.age_gyr < base.simulation_id.map(lim) - 1e-6]
boot = pd.read_csv(f"{SRC}/bootstrap_2d_ks_results.csv").ks_statistic.values
m0, s0 = boot.mean(), boot.std()
kern, pr = PL.Kernel(boot), PL.prior_of("NGC4147")
idx = pd.Index(sorted(rows.simulation_id.unique()))
cnt = PL.BootCounts(300)(list(idx))


def bmeans(wt):
    p, a = wt.P_KS_normalized.values, wt.age_gyr.values
    Wr = pd.Series(p, index=wt.simulation_id.values).groupby(level=0).sum().reindex(idx, fill_value=0.0).values
    Ar = pd.Series(p * a, index=wt.simulation_id.values).groupby(level=0).sum().reindex(idx, fill_value=0.0).values
    return (cnt @ Ar) / (cnt @ Wr)


bp = bmeans(PL.variant(rows, kern, m0, s0, pr, mode="prior"))
bk = bmeans(PL.variant(rows, kern, m0, s0, pr, k=4.0, mode="prior"))
res["R2_paired_sd_k4_indep"] = float(np.std(bk - bp))
res["R2_paired_sd_k4_code"] = B0["variants"]["prior_k4"]["mc_sd_diff_vs_prior"]
res["R2_mc_prior_indep"] = float(bp.std())
res["R2_mc_prior_code"] = B0["variants"]["prior"]["mc_sd_mean"]
# the same prior MC from a production-like run (no 'oldbox' variant before 'prior'): run on the production dir itself
#   is too large here; instead run the base with the variant dict order irrelevant by construction -> compare two runs
#   whose variant lists differ: is_prod adds/removes 'oldbox'. Emulate by checking the MC equals the independent value.
res["R2_ok"] = bool(res["R2_counts_reproducible"] and abs(res["R2_paired_sd_k4_indep"] - res["R2_paired_sd_k4_code"]) < 1e-9
                    and abs(res["R2_mc_prior_indep"] - res["R2_mc_prior_code"]) < 1e-9)

# ---------------------------------------------------------------- R4: centre shift 0,0 = no shift; drop runs
B4a = run(d0, "NGC4147_W", "shift00", ["--centre-shift=0,0"])
res["R4_shift00_max_diff"] = max(abs(B4a["variants"][k]["age_mean"] - B0["variants"][k]["age_mean"])
                                 for k in B0["variants"] if B0["variants"][k])
B4b = run(d0, "NGC4147_W", "shiftp1", ["--centre-shift=1,0"])
B4c = run(d0, "NGC4147_W", "shiftm1", ["--centre-shift=-1,0"])
res["R4_prior_centre_mu0_plus1"] = B4b["prior"]["mu0"] - B0["prior"]["mu0"]
res["R4_prior_sd_mu0"] = B0["prior"]["mu0_sd"]
res["R4_age_plus1_minus1"] = [B4b["variants"]["prior"]["age_mean"], B4c["variants"]["prior"]["age_mean"]]
zero_w = [r for r in runs if r not in set(PL.variant(rows, kern, m0, s0, pr, mode="prior").simulation_id)]
B4d = run(d0, "NGC4147_W", "dropzero", ["--drop-runs", ",".join(str(r) for r in zero_w[:5])])
res["R4_drop_zero_weight_runs_prior_diff"] = abs(B4d["variants"]["prior"]["age_mean"] - B0["variants"]["prior"]["age_mean"])
res["R4_drop_zero_weight_runs_runs_total"] = [B0["variants"]["prior"]["runs_total"], B4d["variants"]["prior"]["runs_total"]]
res["R4_ok"] = bool(res["R4_shift00_max_diff"] < 1e-12 and abs(res["R4_prior_centre_mu0_plus1"] - res["R4_prior_sd_mu0"]) < 1e-12
                    and res["R4_drop_zero_weight_runs_prior_diff"] < 1e-9)

# ---------------------------------------------------------------- R7: conditional sd of the ladder variants
half = abs(pr["m_all"] - pr["m_noL"]) / 2
res["R7_sd_c_expected"] = float(np.sqrt(pr["mu0_sd"] ** 2 - half ** 2))
res["R7_sd_c_code"] = B0["ladder"]["sd_mu0_conditional"]
res["R7_prior_noL_sd_used"] = B0["variants"]["prior_noL"]["prior_sd_mu0"]
res["R7_prior_noL_centre"] = [B0["variants"]["prior_noL"]["prior_centre_mu0"], pr["m_noL"]]
res["R7_ok"] = bool(abs(res["R7_sd_c_expected"] - res["R7_sd_c_code"]) < 1e-12
                    and abs(res["R7_prior_noL_sd_used"] - res["R7_sd_c_expected"]) < 1e-12
                    and abs(res["R7_prior_noL_centre"][0] - pr["m_noL"]) < 1e-12)

# ---------------------------------------------------------------- R8a: frontier = 0 on a fully scored lattice
st = json.load(open(f"{SRC}/setup.json"))
dm = np.round(np.arange(*st["dm_grid"]), 3)
eb = np.round(np.arange(*st["ebv_grid"]), 4)
tr = [r for r in runs if lim[r] > 15.0][:3]
ages = [12.0, 13.0, 14.0]
M, Eg = np.meshgrid(dm, eb, indexing="ij")
syn = []
for r in tr:
    for a in ages:
        syn.append(pd.DataFrame(dict(ks_statistic=m0 + s0 * rng.normal(0, 0.5, M.size), simulation_id=r, age_gyr=a,
                                     distance_modulus=M.ravel(), extinction_ebv=Eg.ravel())))
syn = pd.concat(syn, ignore_index=True)[PL.COLS]
d8 = stage(SRC, tr, "lattice", syn, lim_file=LIMF)
B8 = run(d8, "NGC4147_W", "lattice")
res["R8a_full_lattice_frontier_pairs"] = B8["frontier"]["prior"]["frontier_pairs"]
res["R8a_full_lattice_pairs"] = B8["frontier"]["prior"]["pairs"]
# now remove every cell with a higher prior than the chosen one around each pair's choice -> frontier = all pairs
wch = PL.variant(syn[syn.ks_statistic <= m0 + 3 * s0], kern, m0, s0, pr, mode="prior")
keep = np.ones(len(syn), bool)
for _, c in wch.iterrows():
    p0 = PL.gprior(c.distance_modulus, c.extinction_ebv, pr)
    m = ((syn.simulation_id == c.simulation_id) & (syn.age_gyr == c.age_gyr)
         & ((syn.distance_modulus - c.distance_modulus).abs() < 0.0105)
         & ((syn.extinction_ebv - c.extinction_ebv).abs() < 0.00105)
         & (PL.gprior(syn.distance_modulus.values, syn.extinction_ebv.values, pr) > p0))
    keep &= ~m.values
syn2 = syn[keep]
d9 = stage(SRC, tr, "lattice_holes", syn2, lim_file=LIMF)
B9 = run(d9, "NGC4147_W", "lattice_holes")
res["R8a_holes_frontier_pairs"] = B9["frontier"]["prior"]["frontier_pairs"]
res["R8a_holes_pairs"] = B9["frontier"]["prior"]["pairs"]
res["R8a_holes_removed_cells"] = int((~keep).sum())
res["R8a_ok"] = bool(res["R8a_full_lattice_frontier_pairs"] == 0
                     and (res["R8a_holes_removed_cells"] == 0 or res["R8a_holes_frontier_pairs"] > 0))

# ---------------------------------------------------------------- O3: prior_sum on duplicated rows = unchanged
dup = pd.concat([base, base.sample(frac=0.3, random_state=2)]).sample(frac=1.0, random_state=3)
d10 = stage(SRC, runs, "dup", dup, lim_file=LIMF)
B10 = run(d10, "NGC4147_W", "dup")
res["O3_prior_sum_dup_diff"] = abs(B10["variants"]["prior_sum"]["age_mean"] - B0["variants"]["prior_sum"]["age_mean"])
res["O3_all_variants_dup_max_diff"] = max(abs(B10["variants"][k]["age_mean"] - B0["variants"][k]["age_mean"])
                                          for k in B0["variants"] if B0["variants"][k])
res["O3_ok"] = bool(res["O3_all_variants_dup_max_diff"] < 1e-9)
res["ALL_PASS"] = bool(all(v for k, v in res.items() if k.endswith("_ok")))
json.dump(res, open(f"{L}/statfix/unit_checks_statfix.json", "w"), indent=1, default=float)
print(json.dumps(res, indent=1, default=float))
