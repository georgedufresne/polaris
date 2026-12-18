#!/usr/bin/env python3
"""Is the old tail just marginal cells? For every fit of best_per_cluster.py: the production-style strict posterior
(lowest-KS cell per (set, age) with KS <= null mean + 3 sd, weighted by the null's KDE density) against the same rule
restricted to cells that fit about as well as the best one (z <= z_best + 1, and z_best + 0.5), and the per-set vote
(each set's best age, sets with z <= z_best + 1). Ying's box, below the age limits.
    posterior_topcells.py -> posterior_topcells.txt"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
import posterior_lit as PL  # noqa: E402
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "best_per_cluster.py")).read().split("rows, out = [], []")[0])
out = ["strict = all (set, age) cells with z <= 3 (null-KDE weights); top1 / top0.5 = only cells with z <= z_best + 1 / + 0.5; "
       "vote = each set's best age (sets with z <= z_best + 1). Age mean +- sd [cells]"]
for cl, (box, fits) in FITS.items():
    for lab, d, limf in fits:
        if not os.path.exists(f"{d}/combined_2d_ks_results.csv"):
            continue
        x = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=COLS)
        lim = None
        for p in (limf, f"{d}/age_limits.json"):
            if p and os.path.exists(p):
                lim = {int(k): v for k, v in json.load(open(p)).items()}; break
        if lim:
            x = x[x.age_gyr < x.simulation_id.map(lim).fillna(99) - 1e-6]
        if box[0] is not None:
            x = x[x.distance_modulus.between(box[0][0] - 1e-6, box[0][1] + 1e-6) & x.extinction_ebv.between(box[1][0] - 1e-6, box[1][1] + 1e-6)]
        null = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv").ks_statistic.values; m0, s0 = null.mean(), null.std(); K = PL.Kernel(null)
        b = x.sort_values("ks_statistic").drop_duplicates(["simulation_id", "age_gyr"]).assign(z=lambda t: (t.ks_statistic - m0) / s0)
        zb = b.z.min()
        res = []
        for name, cut in (("strict", 3.0), ("top1", zb + 1.0), ("top0.5", zb + 0.5)):
            s = b[b.z <= cut]
            if s.empty:
                res.append(f"{name} -"); continue
            w = K(s.ks_statistic.values); w = w / w.sum(); a = np.sum(w * s.age_gyr); sd = np.sqrt(np.sum(w * (s.age_gyr - a) ** 2))
            res.append(f"{name} {a:5.2f} +- {sd:4.2f} [{len(s)}]")
        v = b[b.z <= zb + 1.0].drop_duplicates("simulation_id")
        res.append(f"vote {v.age_gyr.median():5.2f} ({v.age_gyr.quantile(.16):.1f}-{v.age_gyr.quantile(.84):.1f}) [{len(v)} sets]")
        out.append(f"{cl:8s} {lab:20s} z_best {zb:+.2f}: " + "  ".join(res) + f"   | Ying 2025 {YING[cl]}")
txt = "\n".join(out); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "posterior_topcells.txt"), "w").write(txt + "\n"); print(txt)
