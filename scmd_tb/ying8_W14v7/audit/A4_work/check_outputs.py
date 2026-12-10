#!/usr/bin/env python3
"""A4 audit: silent problems in a refined fit's outputs (read-only).
  check_outputs.py REFINED_DIR BASE_DIR AGE_LIMITS_JSON
Checks: run lists (runs.txt / runs_all / runs_dropped), ages present per run vs setup ages below the age limit,
E and mu grids of the refined table (0.001 / 0.01 steps, ranges), rows per (run, age), source column,
bootstrap cell = best refined cell within age limits, posterior run set."""
import json, os, sys, glob
import numpy as np, pandas as pd
V, O, LIM = sys.argv[1], sys.argv[2], sys.argv[3]
s = json.load(open(f"{V}/setup.json"))
lim = {int(k): float(v) for k, v in json.load(open(LIM)).items()}
cols = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
hdr = open(f"{V}/combined_2d_ks_results.csv").readline().strip().split(",")
if "source" in hdr: cols.append("source")
t = pd.read_csv(f"{V}/combined_2d_ks_results.csv", usecols=cols)
runs_v = [int(x) for x in open(f"{V}/runs.txt").read().split()]
runs_o = [int(x) for x in open(f"{O}/runs.txt").read().split()] if os.path.exists(f"{O}/runs.txt") else []
runs_all = [int(x) for x in open(f"{O}/runs_all.txt").read().split()] if os.path.exists(f"{O}/runs_all.txt") else None
dropped = [int(x) for x in open(f"{O}/runs_dropped.txt").read().split()] if os.path.exists(f"{O}/runs_dropped.txt") else []
tr = set(t.simulation_id.unique())
print(f"== {V}")
print(f"rows {len(t)}; runs in table {len(tr)}; runs.txt (refined) {len(runs_v)}; base runs.txt {len(runs_o)}; "
      f"runs_all {len(runs_all) if runs_all is not None else 'n/a'}; runs_dropped {len(dropped)} {sorted(set(dropped))[:20]}")
print(f"  table runs not in runs.txt: {sorted(tr - set(runs_v))[:10]}; runs.txt not in table: {sorted(set(runs_v) - tr)[:10]}")
print(f"  runs.txt without an age limit: {sorted(set(runs_v) - set(lim))[:10]}; age limits not in runs.txt: {len(set(lim) - set(runs_v))}")
# E and mu grids
E = np.round(t.extinction_ebv.values, 6); M = np.round(t.distance_modulus.values, 6)
uE, uM = np.unique(E), np.unique(M)
offE = np.abs(E * 1000 - np.round(E * 1000)).max(); offM = np.abs(M * 100 - np.round(M * 100)).max()
eg = s["ebv_grid"]; dg = s["dm_grid"]
print(f"  E: {len(uE)} unique, {uE.min():.4f}-{uE.max():.4f} (setup ebv_grid {eg}: {len(np.arange(*eg))} values); max off 0.001-grid {offE/1000:.2e}")
print(f"  mu: {len(uM)} unique, {uM.min():.3f}-{uM.max():.3f} (setup dm_grid {dg}: {len(np.arange(*dg))} values); max off 0.01-grid {offM/100:.2e}")
if "source" in t.columns:
    sc = t.source.value_counts().to_dict()
    r = t[t.source == "refine"]
    print(f"  source counts {sc}; refine rows unique E {r.extinction_ebv.round(4).nunique()}, "
          f"share of refine rows off the coarse grid {np.mean(np.abs(r.extinction_ebv*100 - np.round(r.extinction_ebv*100)) > 1e-6):.3f}")
# per (run, age) best
b = t.loc[t.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()]
ages = np.round(np.array(s["ages"]), 1)
miss, extra, nrun_ages = {}, {}, []
for r_, g in b.groupby("simulation_id"):
    have = set(np.round(g.age_gyr.values, 1))
    L = lim.get(int(r_), np.inf)
    exp = set(a for a in ages if a < L - 1e-6)
    m = sorted(exp - have); x = sorted(have - set(ages))
    if m: miss[int(r_)] = m
    if x: extra[int(r_)] = x
    nrun_ages.append(len(have))
nrun_ages = np.array(nrun_ages)
limited = {r_: L for r_, L in lim.items() if r_ in tr and L <= ages.max()}
print(f"  ages per run: setup {len(ages)} ({ages.min()}-{ages.max()}); per-run count min {nrun_ages.min()} median {np.median(nrun_ages):.0f} max {nrun_ages.max()}; "
      f"runs age-limited below the top age: {len(limited)} (lowest limit {min(limited.values()) if limited else '-'})")
print(f"  runs missing expected ages: {len(miss)}" + (f" e.g. {list(miss.items())[:5]}" if miss else "") +
      f"; runs with ages off the setup list: {len(extra)}" + (f" e.g. {list(extra.items())[:3]}" if extra else ""))
# rows above the age limit (should be excluded downstream)
above = t[t.age_gyr.values >= t.simulation_id.map(lim).values - 1e-6]
print(f"  rows at/above the run's age limit: {len(above)} (runs {above.simulation_id.nunique()})")
# rows per (run, age)
n_ra = t.groupby(["simulation_id", "age_gyr"]).size()
print(f"  rows per (run, age): min {n_ra.min()} median {n_ra.median():.0f} max {n_ra.max()}")
# bootstrap cell
bs = json.load(open(f"{V}/bootstrap_summary.json"))
g = t[t.age_gyr.values < t.simulation_id.map(lim).values - 1e-6]
best = g.loc[g.ks_statistic.idxmin()]
same = (int(best.simulation_id) == bs["simulation_id"] and abs(best.age_gyr - bs["age_gyr"]) < 1e-6 and
        abs(best.distance_modulus - bs["distance_modulus"]) < 1e-6 and abs(best.extinction_ebv - bs["extinction_ebv"]) < 1e-6)
edge = []
if abs(best.age_gyr - ages.max()) < 1e-6: edge.append("age top")
if abs(best.age_gyr - ages.min()) < 1e-6: edge.append("age bottom")
if abs(best.distance_modulus - uM.min()) < 1e-6: edge.append("mu min")
if abs(best.distance_modulus - uM.max()) < 1e-6: edge.append("mu max")
if abs(best.extinction_ebv - uE.min()) < 1e-6: edge.append("E min")
if abs(best.extinction_ebv - uE.max()) < 1e-6: edge.append("E max")
print(f"  best refined cell (within limits): run {int(best.simulation_id)} {best.age_gyr} Gyr mu {best.distance_modulus:.3f} E {best.extinction_ebv:.3f} "
      f"KS {best.ks_statistic:.5f}; bootstrap cell {bs['simulation_id']} {bs['age_gyr']} {bs['distance_modulus']} {bs['extinction_ebv']}: same {same}; "
      f"edges: {edge or 'none'}; null {bs['ks_mean']:.5f} +- {bs['ks_std']:.5f}, n {bs['n']}, missing {bs.get('missing')}")
# bootstrap table sanity
bt = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv")
kcol = [c for c in bt.columns if "ks" in c.lower()][:1]
print(f"  bootstrap table rows {len(bt)}, columns {list(bt.columns)[:8]}; NaN KS {int(bt[kcol[0]].isna().sum()) if kcol else 'n/a'}")
# posterior run sets
for pv in sorted(glob.glob(f"{V}/posterior_*/posterior_weights.csv")):
    hh = open(pv).readline().strip().split(",")
    p = pd.read_csv(pv, usecols=["simulation_id", "age_gyr", "ks_statistic", "P_KS_normalized"])
    nr = p.simulation_id.nunique()
    notin = set(p.simulation_id.unique()) - set(runs_v)
    ab = p[p.age_gyr.values >= p.simulation_id.map(lim).values - 1e-6]
    print(f"  {os.path.basename(os.path.dirname(pv))}: rows {len(p)} runs {nr}; runs not in runs.txt {len(notin)}; rows at/above age limit {len(ab)}; "
          f"max KS {p.ks_statistic.max():.5f}; weight sum {p.P_KS_normalized.sum():.4f}")
