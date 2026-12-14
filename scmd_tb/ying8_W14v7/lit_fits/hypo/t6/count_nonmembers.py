#!/usr/bin/env python3
"""T6: HUGS membership of the production M55 fit stars (after the production ridge cut + zp correction), per CMD region
(regions of lit_fits/why/residuals.py: lower RGB V < sgb-0.4; SGB sgb-0.4..sgb+0.15; turnoff ..msto+0.4; upper MS
..msto+1.0; lower MS below), at membership cuts 50 % (the T6 cut) and 90 %. -> t6/nonmembers.txt"""
import json, sys
import numpy as np, pandas as pd
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.path.insert(0, f"{H}/code")
from hypo_rescore import FITS, load_setup_dict, Setup, context                     # noqa
setup = load_setup_dict(f"{FITS['M55_W']['dir']}/setup.json")
s = Setup(**{k: v for k, v in setup.items() if k in Setup.__dataclass_fields__})
ctx = context(s)
lo, hi = ctx.v_window
m = pd.read_csv(f"{H}/t6/m55_hugs_match.csv")
key = {(round(a, 3), round(b, 3)): (mt, p) for a, b, mt, p in zip(m.x, m.y, m.matched, m.memb)}
# the fit stars = the observed stars of the production context in the window
raw = pd.read_csv(s.obs_raw, sep=r"\s+")
# rebuild the obs table the context used (ridge-cut, zp-corrected), with x, y
from isochronetoolbox.scmd.pipeline import ASTContext
class C(ASTContext):
    def _model_inputs(self, s, obs):
        o = super()._model_inputs(s, obs); self.obs_df = o; return o
c = C(s)
o = c.obs_df
o = o[(o.v > lo) & (o.v < hi)].copy()
mm = [key.get((round(a, 3), round(b, 3)), (0, np.nan)) for a, b in zip(o.x, o.y)]
o["matched"] = [x[0] for x in mm]; o["memb"] = [x[1] for x in mm]
msto = json.load(open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/M55/prep.json"))["msto_v"]
sgb = s.sgb_v
reg = np.select([o.v < sgb - 0.4, o.v < sgb + 0.15, o.v < msto + 0.4, o.v < msto + 1.0], ["lower RGB", "SGB", "turnoff", "upper MS"], "lower MS")
o["region"] = reg
ks = (o.vi >= s.ks_window[0][0]) & (o.vi <= s.ks_window[0][1]) & (o.v >= s.ks_window[1][0]) & (o.v <= s.ks_window[1][1])
L = [f"M55 production fit stars in the window {lo:.2f}-{hi:.2f}: {len(o)} (n_target {c.n_target}); in the KS window {int(ks.sum())}",
     f"regions: lower RGB V < {sgb - 0.4:.2f}; SGB {sgb - 0.4:.2f}-{sgb + 0.15:.2f}; turnoff to {msto + 0.4:.2f}; upper MS to {msto + 1.0:.2f}; lower MS below"]
L.append(f"{'region':10s} {'stars':>6s} {'matched':>7s} {'with PM':>7s} {'memb<50%':>8s} {'memb<90%':>8s}")
for r in ["lower RGB", "SGB", "turnoff", "upper MS", "lower MS"]:
    x = o[o.region == r]
    pm = x.memb >= 0
    L.append(f"{r:10s} {len(x):6d} {int(x.matched.sum()):7d} {int(pm.sum()):7d} {int((pm & (x.memb < 50)).sum()):8d} {int((pm & (x.memb < 90)).sum()):8d}")
x = o; pm = x.memb >= 0
L.append(f"{'all':10s} {len(x):6d} {int(x.matched.sum()):7d} {int(pm.sum()):7d} {int((pm & (x.memb < 50)).sum()):8d} {int((pm & (x.memb < 90)).sum()):8d}")
bad = o[(o.memb >= 0) & (o.memb < 50)]
L.append("non-members (<50 %) V, V-I, memb: " + "; ".join(f"{a:.2f} {b:.3f} {p:.0f}" for a, b, p in zip(bad.v, bad.vi, bad.memb)))
open(f"{H}/t6/nonmembers.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
