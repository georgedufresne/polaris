"""A6: integrity of the isochrone blocks that carry the strict-posterior weight in each fit (top cells by weight):
point count vs neighbours, largest EEP step between initial EEP 250 and the RGB (log L < 2.5), mass monotonic in EEP."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from trunc_weight import w_block, G, FITS
S = "/dartfs-hpc/scratch/f007058/scmd_tb"
FITS = dict(FITS)
FITS["m15w1000"] = f"{S}/m15_final_W14v7_1000_refined"
POST = {"m15w1000": "posterior_strict_yingbox", "47tuc": "posterior_strict_D17"}
for key, fit in FITS.items():
    W = pd.read_csv(f"{fit}/{POST.get(key, 'posterior_strict')}/posterior_weights.csv", usecols=["simulation_id", "age_gyr", "P_KS_normalized"])
    g = W.groupby(["simulation_id", "age_gyr"]).P_KS_normalized.sum().sort_values(ascending=False)
    top = g.head(12)
    bad = []; stat = []
    for (r, a), w in top.items():
        d = w_block(f"{G}/iso_{key}/{int(r)}/isos/isochrones_example.txt", round(a, 1))
        d = d[np.argsort(d[:, 0])]
        k = d[:, 2] < 2.5
        e = d[k, 0]; m = d[k, 1]
        gap = np.max(np.diff(e)) if len(e) > 1 else np.nan
        nonmono = int(np.sum(np.diff(m) < -1e-6))
        stat.append((int(r), a, len(d), gap, nonmono))
        if gap > 5 or nonmono > 0: bad.append((int(r), a, len(d), gap, nonmono))
    print(f"{key}: top {len(top)} cells carry {top.sum():.3f} of the weight; npts {min(s[2] for s in stat)}-{max(s[2] for s in stat)}; "
          f"max EEP step (log L<2.5) {max(s[3] for s in stat):.1f}; mass reversals {sum(s[4] for s in stat)}; flagged {bad}", flush=True)
