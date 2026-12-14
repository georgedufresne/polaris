#!/usr/bin/env python3
"""Truth-run choice for the second mock set (lit_fits/mock2), with the rule of the first mocks (STATS.md sect. 4.1):
among runs whose best KS at the truth age (over all scored cells of the reference table) is in the best 10 % of runs,
whose age limit allows the truth age (W: limit >= 17; Ying's isochrones: limit > truth age), the best-fitting one with
near-median physics: Euclidean distance of the standardised ([x - median] / sd over the table's runs) [Fe/H], Y,
[alpha/Fe] and mixing length <= 0.6 (relaxed in steps of 0.2 if nothing qualifies). Ying's sets additionally need
cocoef >= 1 (half his sets never used the 1.0-switched Z coefficient; memory ying-dsep-code-bugs), and every truth set
must be a run of the FIT model's run list (so the fit contains the truth set number).
    select_truths.py KEY [KEY ...]     KEY in SPECS; appends to mock2/selection.json"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import posterior as P          # noqa: E402

E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
L = f"{E8}/lit_fits"
GC = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
OUT = f"{L}/mock2/selection.json"
V4147 = f"{GC}/ngc4147_1000/var/varfeh-182.{{run}}"
VM30 = f"{GC}/m30_1000/var/varfeh-231.{{run}}"
W4147 = (f"{E8}/fits/NGC4147_refined", f"{E8}/fits/NGC4147/age_limits.json")       # production NGC 4147 W (as mocks A/B)
EXCLUDE_AB = (10423, 11249)                                                          # first mocks' truths: other runs here
# key -> (reference table dir, its age limits, truth ages, var, min limit rule, cocoef>=1, fit run list, excluded runs)
SPECS = {
    "W4147": (*W4147, (11.0, 12.5, 14.5), V4147, "W", False, f"{L}/fits/NGC4147_W/runs.txt", EXCLUDE_AB),
    "YN": (f"{L}/fits/NGC4147_yingiso_refined", f"{E8}/iso_ying/NGC4147/age_limits_ying.json", (12.4,), V4147, "Y", True,
           f"{L}/fits/NGC4147_W/runs.txt", ()),
    "YM": (f"{L}/fits/M30_yingiso_refined", f"{E8}/iso_ying/M30/age_limits_ying.json", (12.4,), VM30, "Y", True,
           f"{E8}/fits/M30/runs_all.txt", ()),
    "WM": (f"{E8}/fits/M30_refined", f"{E8}/fits/M30/age_limits.json", (16.4,), VM30, "W", False,
           f"{L}/fits/M30_yingiso/runs.txt", ()),
}


def main():
    sel = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for key in sys.argv[1:]:
        G, limf, ages, var, rule, coco, fitruns, excl = SPECS[key]
        lim = {int(k): float(v) for k, v in json.load(open(limf)).items()}
        runs = set(int(x) for x in open(f"{G}/runs.txt").read().split())
        fr = set(int(x) for x in open(fitruns).read().split())
        tab = pd.read_csv(f"{G}/combined_2d_ks_results.csv",
                          usecols=["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "ks_statistic"])
        tab = tab[tab.simulation_id.isin(runs)]
        boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values
        m0, s0 = boot.mean(), boot.std()
        mc = P.read_mc_inputs(var, sorted(runs)).set_index("simulation_id")
        cols = ["FeH", "Y", "alphafe", "CMIXLA"]
        zphys = (mc[cols] - mc[cols].median()) / mc[cols].std()
        dist = np.sqrt((zphys ** 2).sum(axis=1))
        for age in ages:
            t = tab[(tab.age_gyr - age).abs() < 1e-6]
            best = t.groupby("simulation_id").ks_statistic.min()
            thr = best.quantile(0.10)
            ok = best[(best <= thr)]
            ok = ok[[(lim.get(r, 0) >= 17.0 - 1e-6) if rule == "W" else (lim.get(r, 0) > age + 1e-6) for r in ok.index]]
            ok = ok[[r in fr and r not in excl for r in ok.index]]
            if coco:
                ok = ok[[mc.loc[r, "cocoef"] >= 1.0 for r in ok.index]]
            dmax, pick = 0.6, None
            while pick is None and dmax < 3.0:
                c = ok[[dist.get(r, 9) <= dmax + 1e-9 for r in ok.index]]
                if len(c):
                    pick = int(c.idxmin())
                else:
                    dmax += 0.2
            r = pick
            cell = t[t.simulation_id == r].sort_values("ks_statistic").iloc[0]
            rec = dict(key=key, age=age, run=r, table=G, best_ks=float(best[r]), z=float((best[r] - m0) / s0),
                       null=[float(m0), float(s0)], top10_threshold_ks=float(thr),
                       top10_threshold_z=float((thr - m0) / s0), n_runs_scored=int(len(best)),
                       n_candidates_after_filters=int(len(ok)), physics_distance=float(dist[r]), distance_limit=dmax,
                       age_limit=lim.get(r), best_cell=dict(mu=float(cell.distance_modulus), E=float(cell.extinction_ebv)),
                       physics={k: float(mc.loc[r, k]) for k in cols + ["cocoef"]}, in_fit_runs=r in fr,
                       rank_in_table=int((best < best[r]).sum()) + 1)
            sel[f"{key}_{age}"] = rec
            print(json.dumps(rec))
        json.dump(sel, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()
