#!/usr/bin/env python3
"""STATCHECK R8b on the login node, as a SAMPLE: continue the (mu, E) search of passing (run, age) pairs with the
objective f(KS) x prior (the primary's own score) instead of KS, from the pair's product-max cell, until a local maximum
on the fit's lattice (mu step 0.01, E step 0.001, inside the grid). Cells already in the table keep their KS; new cells
are scored exactly as refine.py scores them (CRN replay: make(RandomState(crn_seed), mu, E) -> ctx.stage3).
Pairs: a probability-proportional-to-weight sample WITH replacement of the primary's frontier pairs (STATCHECK R8a) and
of the other pairs (control). Resumable: results append to results.jsonl; each call stops after --seconds.
    ascent.py FIT_REFINED_DIR CLUSTER FIT [--n-front 40] [--n-ctrl 12] [--seconds 230]
    ascent.py ... --summary          -> summary.json (Hansen-Hurwitz estimate of the corrected primary + bootstrap)
Production NGC 4147 W: ascent.py /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/NGC4147_refined NGC4147 NGC4147_W"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
sys.path.insert(0, L)
import posterior_lit as PL                                       # noqa: E402  (also puts the frozen code on sys.path)
from isochronetoolbox.scmd import Setup, context                 # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("G")
ap.add_argument("cluster")
ap.add_argument("fit")
ap.add_argument("--n-front", type=int, default=40)
ap.add_argument("--n-ctrl", type=int, default=12)
ap.add_argument("--seconds", type=float, default=230)
ap.add_argument("--summary", action="store_true")
ap.add_argument("--tag", default="", help="separate sample/results directory suffix (e.g. a larger sample)")
a = ap.parse_args()
T0 = time.time()
O = f"{L}/statfix/ascent/{a.fit}{a.tag}"
os.makedirs(O, exist_ok=True)
sp = PL.SPEC[a.fit]
G = a.G
setup = json.load(open(f"{G}/setup.json"))
lim = {int(k): v for k, v in json.load(open(sp["prod_lim"] if os.path.realpath(G) == os.path.realpath(sp.get("prod_dir") or "")
                                             else f"{G}/age_limits.json")).items()}
rows = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=PL.COLS)
rows = rows[rows.age_gyr < rows.simulation_id.map(lim) - 1e-6]
rows = rows[rows.simulation_id.isin(set(int(x) for x in open(f"{G}/runs.txt").read().split()))]
grid = (PL.nodes(setup["dm_grid"]), PL.nodes(setup["ebv_grid"]))
rows = rows[(rows.distance_modulus >= grid[0][0] - 5e-4) & (rows.distance_modulus <= grid[0][1] + 5e-4)
            & (rows.extinction_ebv >= grid[1][0] - 5e-4) & (rows.extinction_ebv <= grid[1][1] + 5e-4)]
boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values
m0, s0 = float(boot.mean()), float(boot.std())
cut = m0 + 3 * s0
kern, pr = PL.Kernel(boot), PL.prior_of(a.cluster)
w = PL.variant(rows, kern, m0, s0, pr, mode="prior").reset_index(drop=True)
fr, gain = PL.frontier(w, rows, pr, grid, (setup["dm_grid"][2], setup["ebv_grid"][2]), flags=True)
p = w.P_KS_normalized.values


def obj(ks, mu, e):
    return float(kern(ks) * (ks <= cut) * PL.gprior(mu, e, pr)) if np.isfinite(ks) else 0.0


sfile = f"{O}/sample.json"
if not os.path.exists(sfile):
    rng = np.random.default_rng(20261211)
    fi, ci = np.flatnonzero(fr), np.flatnonzero(~fr)
    rng = np.random.default_rng(20261211 + len(a.tag))
    sf = rng.choice(fi, a.n_front, replace=True, p=p[fi] / p[fi].sum()).tolist()
    sc = rng.choice(ci, a.n_ctrl, replace=True, p=p[ci] / p[ci].sum()).tolist()
    json.dump(dict(front=[int(x) for x in sf], ctrl=[int(x) for x in sc], P_front=float(p[fr].sum()),
                   P_ctrl=float(p[~fr].sum()), n_pairs=int(len(w)), n_front_pairs=int(fr.sum()),
                   mean_front=float(np.sum(p[fr] * w.age_gyr.values[fr]) / p[fr].sum()),
                   mean_ctrl=float(np.sum(p[~fr] * w.age_gyr.values[~fr]) / p[~fr].sum()),
                   primary=float(np.sum(p * w.age_gyr.values)), m0=m0, s0=s0), open(sfile, "w"), indent=1)
S = json.load(open(sfile))
rfile = f"{O}/results.jsonl"
done = {}
if os.path.exists(rfile):
    for ln in open(rfile):
        r = json.loads(ln)
        done[r["i"]] = r

if a.summary:
    rng = np.random.default_rng(1)
    F = [done[i] for i in S["front"] if i in done]
    C = [done[i] for i in S["ctrl"] if i in done]
    Pf, Pc = S["P_front"], S["P_ctrl"]

    def corrected(Fs, Cs):
        gF = np.array([x["g"] for x in Fs])
        aF = np.array([x["age"] for x in Fs])
        gC = np.array([x["g"] for x in Cs]) if Cs else np.ones(1)
        aC = np.array([x["age"] for x in Cs]) if Cs else np.array([S["mean_ctrl"]])
        # Hansen-Hurwitz (PPS with replacement): sum_fr p g a ~ P_f mean(g a); controls scale the rest
        num = Pf * np.mean(gF * aF) + Pc * S["mean_ctrl"] * (np.mean(gC * aC) / np.mean(aC) if Cs else 1.0)
        den = Pf * np.mean(gF) + Pc * (np.mean(gC) if Cs else 1.0)
        return num / den

    def corrected_front_only(Fs):
        gF = np.array([x["g"] for x in Fs])
        aF = np.array([x["age"] for x in Fs])
        return (Pf * np.mean(gF * aF) + Pc * S["mean_ctrl"]) / (Pf * np.mean(gF) + Pc)

    est0 = corrected(F, C)
    est1 = corrected_front_only(F)
    bs = [corrected([F[j] for j in rng.integers(0, len(F), len(F))], [C[j] for j in rng.integers(0, len(C), len(C))] if C else [])
          for _ in range(2000)]
    bs1 = [corrected_front_only([F[j] for j in rng.integers(0, len(F), len(F))]) for _ in range(2000)]
    out = dict(fit=a.fit, G=G, n_front_done=len(F), n_ctrl_done=len(C), primary=S["primary"],
               frontier_weight=Pf, mean_front=S["mean_front"], mean_ctrl=S["mean_ctrl"],
               g_front=dict(mean=float(np.mean([x["g"] for x in F])), median=float(np.median([x["g"] for x in F])),
                            max=float(np.max([x["g"] for x in F])), share_moved=float(np.mean([x["steps"] > 0 for x in F]))),
               g_ctrl=dict(mean=float(np.mean([x["g"] for x in C])) if C else None,
                           share_moved=float(np.mean([x["steps"] > 0 for x in C])) if C else None),
               corrected_front_only=float(est1), corrected_front_only_sd=float(np.std(bs1)),
               corrected_with_ctrl=float(est0), corrected_with_ctrl_sd=float(np.std(bs)),
               shift_front_only=float(est1 - S["primary"]), shift_with_ctrl=float(est0 - S["primary"]),
               new_cells_scored=int(sum(x["n_new"] for x in F + C)),
               seconds_total=float(sum(x["seconds"] for x in F + C)))
    json.dump(out, open(f"{O}/summary.json", "w"), indent=1)
    print(json.dumps(out, indent=1))
    sys.exit()

s = Setup(**{k: v for k, v in setup.items() if k in Setup.__dataclass_fields__})
assert s.crn
t = time.time()
ctx = context(s)
print(f"context {time.time() - t:.1f} s", flush=True)
dmv, ebv = np.asarray(s.dm), np.asarray(s.ebv)
key = rows.assign(_i=np.round((rows.distance_modulus - dmv[0]) / setup["dm_grid"][2]).astype(int),
                  _j=np.round((rows.extinction_ebv - ebv[0]) / setup["ebv_grid"][2]).astype(int))
todo = sorted(set(S["front"]) | set(S["ctrl"]), key=lambda i: (int(w.simulation_id[i]), float(w.age_gyr[i])))
todo = [i for i in todo if i not in done]
print(f"{len(todo)} pairs to do ({len(done)} done)", flush=True)
for i in todo:
    if time.time() - T0 > a.seconds:
        print("time budget reached; rerun to continue", flush=True)
        break
    t = time.time()
    run, age = int(w.simulation_id[i]), float(w.age_gyr[i])
    kr = key[(key.simulation_id == run) & ((key.age_gyr - age).abs() < 1e-6)]
    score = {(int(x), int(y)): float(k) for x, y, k in zip(kr._i, kr._j, kr.ks_statistic)}
    age_yr, make = ctx.model(run, age)
    n_new = n_fail = 0

    def ks_of(c):
        global n_new
        global n_fail
        if c not in score:
            try:
                cat = make(np.random.RandomState(s.crn_seed), dmv[c[0]], ebv[c[1]])
                score[c] = float(ctx.stage3(cat)["ks_statistic"]) if cat is not None else np.inf
            except ValueError:                            # non-finite model magnitudes: the grid cannot score it either
                score[c] = np.inf
                n_fail += 1
            n_new += 1
        return score[c]

    val = lambda c: obj(ks_of(c), dmv[c[0]], ebv[c[1]])
    c0 = (int(round((w.distance_modulus[i] - dmv[0]) / setup["dm_grid"][2])),
          int(round((w.extinction_ebv[i] - ebv[0]) / setup["ebv_grid"][2])))
    cur, v0, steps = c0, val(c0), 0
    while steps < 25:
        nb = [(cur[0] + di, cur[1] + dj) for di in (-1, 0, 1) for dj in (-1, 0, 1) if (di, dj) != (0, 0)
              and 0 <= cur[0] + di < len(dmv) and 0 <= cur[1] + dj < len(ebv)]
        best = max(nb, key=val)
        if val(best) > val(cur) * (1 + 1e-12):
            cur, steps = best, steps + 1
        else:
            break
    r = dict(i=int(i), run=run, age=age, group="front" if fr[i] else "ctrl", p=float(p[i]), obj0=v0, obj1=val(cur),
             g=val(cur) / v0 if v0 > 0 else 1.0, ks0=score[c0], ks1=score[cur], mu0=float(dmv[c0[0]]), E0=float(ebv[c0[1]]),
             mu1=float(dmv[cur[0]]), E1=float(ebv[cur[1]]), steps=steps, n_new=n_new, n_fail=n_fail, seconds=time.time() - t)
    open(rfile, "a").write(json.dumps(r) + "\n")
    print(f"{r['group']} {run} {age}: g {r['g']:.3f} steps {steps} new cells {n_new} ({r['seconds']:.1f} s)", flush=True)
