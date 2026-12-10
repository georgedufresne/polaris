#!/usr/bin/env python3
"""A4: share of posterior weight outside each histogram's bin edges (np.histogram drops it silently), and the
posterior_summary mean vs the direct weighted mean of posterior_weights.csv. Bins rebuilt as each statistics script does."""
import json, sys, numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_grid_d4/code")
from isochronetoolbox.scmd import posterior as P
B = "/dartfs-hpc/scratch/f007058/scmd_tb"; Y = f"{B}/ying8_W14v7/fits"
def ed(a, b, s): return np.arange(a, b, s)
def bins_m15(age): b = {k: v["edges"] for k, v in P.BINS["47tuc"]().items()}; b.update(age=ed(*age), feh=ed(-2.605, -1.895, 0.02)); return b
def bins_tuc(): b = {k: v["edges"] for k, v in P.BINS["47tuc"]().items()}; b["dm"] = ed(13.145, 13.565, 0.01); return b
def bins_y8(G, w):
    S = json.load(open(f"{G}/setup.json")); b = {k: v["edges"] for k, v in P.BINS["47tuc"]().items()}
    return b, S
fits = [("M15 DSEP4", f"{B}/m15_final_mc_refined", ["strict", "strict_yingbox"], lambda G: bins_m15((7.95, 15.15, 0.1))),
        ("M15 W", f"{B}/m15_final_W14v7_1000_refined", ["strict", "strict_yingbox"], lambda G: bins_m15((9.95, 16.15, 0.1))),
        ("M15 Ying-iso", f"{B}/m15_final_yingiso_refined", ["strict"], lambda G: bins_m15((7.9, 16.15, 0.2))),
        ("47Tuc DSEP4", f"{B}/tuc_final_mc_refined", ["strict", "strict_D17"], lambda G: bins_tuc()),
        ("47Tuc W", f"{B}/tuc_final_W14v7_refined", ["strict", "strict_D17"], lambda G: bins_tuc())]
fits += [(c, f"{Y}/{c}_refined", ["strict"], None) for c in ["M30", "M55", "NGC4147", "NGC4147_yingiso", "NGC5053", "NGC5466", "NGC6362"]]
COL = {"age": "age_gyr", "feh": "FeH", "Y": "Y", "afe": "alphafe", "cmix": "CMIXLA", "dm": "distance_modulus", "ebv": "extinction_ebv"}
for name, G, variants, bf in fits:
    for v in variants:
        w = pd.read_csv(f"{G}/posterior_{v}/posterior_weights.csv")
        if bf is None:   # ying8_statistics.py bins: feh around the mean of the MC inputs of all rows' runs (approximated by the weights' runs)
            b = {k: x["edges"] for k, x in P.BINS["47tuc"]().items()}; S = json.load(open(f"{G}/setup.json"))
            (d0, d1, _), (e0, e1, _) = S["dm_grid"], S["ebv_grid"]
            summ = pd.read_csv(f"{G}/posterior_{v}/posterior_summary.csv").set_index("parameter")
            hf = pd.read_csv(f"{G}/posterior_{v}/hist_feh.csv").center.values
            b.update(age=ed(7.95, 17.15, 0.1), dm=ed(d0 - 0.005, d1 + 0.01, 0.01), ebv=ed(e0 - 0.0025, e1 + 0.0026, 0.005),
                     feh=np.r_[hf - 0.01, hf[-1] + 0.01])
        else:
            b = bf(G)
        summ = pd.read_csv(f"{G}/posterior_{v}/posterior_summary.csv").set_index("parameter")
        out = []
        for k, c in COL.items():
            if c not in w or k not in b: continue
            x, p = w[c].values, w.P_KS_normalized.values
            e = b[k]; outw = p[(x < e[0]) | (x > e[-1])].sum()
            direct = np.sum(p * x) / p.sum()
            out.append(f"{k}: out {outw:.4f} (range {x.min():.3g}..{x.max():.3g} vs bins {e[0]:.4g}..{e[-1]:.4g}), mean summ {summ.loc[k,'mean']:.4f} direct {direct:.4f}" if k in summ.index else f"{k}: out {outw:.4f} (no summary)")
        print(f"{name} [{v}]:\n   " + "\n   ".join(out))
