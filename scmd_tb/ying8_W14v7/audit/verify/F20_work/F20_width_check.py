"""F20 check: MS colour width (robust sigma about each sample's own ridge) of the observed fit stars vs the best cell's
sCMD (CRN seed + 3 others) with and without the constant per-band extra scatter (colour excess / sqrt 2); also the
width of the lower RGB/SGB region (F606W sgb-1.0..sgb+0.3) to see whether the deficit exists outside the MS.
   F20_width_check.py CLUSTER FITDIR COLOUR_EXCESS"""
import json, sys
import numpy as np
from A7_common import setup, robust_sigma
from isochronetoolbox.scmd import context
cl, fd, exc = sys.argv[1], sys.argv[2], float(sys.argv[3])
s = setup(cl, **json.load(open(f"{fd}/setup.json")))
ctx = context(s)
fit = ctx.ast._args[0]
bs = json.load(open(f"{fd}/bootstrap_summary.json"))
run, age, dm, e = bs["simulation_id"], bs["age_gyr"], bs["distance_modulus"], bs["extinction_ebv"]
_, make = ctx.model(run, age)
def off(c, m, ridge):
    o = np.argsort(ridge.mag)
    return c - np.interp(m, ridge.mag[o], ridge.color[o])
do = off(fit.vi.values, fit.v.values, ctx.rcut.ridge); mo_v = fit.v.values
sg = s.sgb_v
regs = {"MS sgb+0.6..+1.9": (sg + 0.6, sg + 1.9), "SGB/RGB sgb-1.0..+0.3": (sg - 1.0, sg + 0.3)}
print(f"{cl} best cell run {run} {age} Gyr mu {dm} E {e}; per-band extra sigma {exc/np.sqrt(2):.4f}")
for name, (lo, hi) in regs.items():
    m = (mo_v > lo) & (mo_v < hi)
    print(f"  {name}: obs width {robust_sigma(do[m]):.4f} (n {m.sum()})")
for sv in (0.0, exc / np.sqrt(2)):
    ctx.s.extra_sigma_v = ctx.s.extra_sigma_i = sv
    for seed in (s.crn_seed, 1000, 1001, 1002):
        cat = make(np.random.RandomState(seed), dm, e)
        c, v = cat[:, 0] - cat[:, 1], cat[:, 0]
        r = ctx.rcut.trace(c, v)
        d = off(c, v, r)
        w = []
        for name, (lo, hi) in regs.items():
            m = (v > lo) & (v < hi)
            w.append(f"{robust_sigma(d[m]):.4f}")
        print(f"  sigma/band {sv:.4f} seed {seed}: sCMD widths MS / SGB-RGB {' / '.join(w)}")
ctx.s.extra_sigma_v = ctx.s.extra_sigma_i = 0.0
