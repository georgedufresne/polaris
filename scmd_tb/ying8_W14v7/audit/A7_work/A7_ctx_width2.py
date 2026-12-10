"""Per cluster, with the production context (pipeline.ASTContext): AST vs fit-star centres, completeness of the stars
behind the radial distribution (cfloor), and the main-sequence colour width of the observed fit stars against the best
cell's sCMD (CRN draw), overall, per F606W bin and per radius bin (crowding).
    A7_ctx_width.py CLUSTER"""
import json
import sys
import time
import numpy as np
import pandas as pd
from A7_common import setup, robust_sigma
from isochronetoolbox.scmd import context
from isochronetoolbox.scmd.ast import centre

B = "/dartfs-hpc/scratch/f007058/scmd_tb"
BEST = {  # fit dir (bootstrap_summary.json gives the best cell), setup key
    "M15": f"{B}/m15_final_mc_refined", "47Tuc": f"{B}/tuc_final_mc_refined",
    "NGC4147": f"{B}/ying8_W14v7/fits/NGC4147_refined", "NGC5053": f"{B}/ying8_W14v7/fits/NGC5053_refined",
    "NGC5466": f"{B}/ying8_W14v7/fits/NGC5466_refined", "NGC6362": f"{B}/ying8_W14v7/fits/NGC6362_refined",
    "M55": f"{B}/ying8_W14v7/fits/M55_refined", "M30": f"{B}/ying8_W14v7/fits/M30_refined"}
cl = sys.argv[1]
t0 = time.time()
over = {}
if BEST[cl]:
    over = {k: v for k, v in json.load(open(f"{BEST[cl]}/setup.json")).items() if k in ("ebv_grid", "dm_grid", "iso")}
s = setup(cl, **over)
ctx = context(s)
ast = ctx.ast
fit = ast._args[0]                                   # the fit stars (ridge cut, zp-corrected), with x, y
a = ast._full
xa, ya = a["InputX"].values, a["InputY"].values
ca = centre(xa, ya, (3000.0, 3000.0), 200.0)
cf = ast.centre_xy
print(f"{cl}: fit stars {ctx.n_target}; centre of fit stars {cf[0]:.1f},{cf[1]:.1f}; of ASTs {ca[0]:.1f},{ca[1]:.1f}; "
      f"offset {np.hypot(cf[0] - ca[0], cf[1] - ca[1]):.1f} px; fit stars within 200 px of (3000,3000): "
      f"{int((np.hypot(fit.x - 3000, fit.y - 3000) <= 200).sum())}")
# completeness of the radial stars (the 1/c weights) and of the fit stars
rs_ = ctx.radial_stars
d = np.hypot(rs_.x.values - cf[0], rs_.y.values - cf[1])
c = ast.nearest.completeness(rs_.v.values - s.zp_v, rs_.i.values - s.zp_i, d)
print(f"  radial stars {len(rs_)}: completeness median {np.median(c):.3f}; share c < 0.1 (floored) {np.mean(c < 0.1):.4f}; "
      f"c < 0.3 {np.mean(c < 0.3):.4f}; c < 0.5 {np.mean(c < 0.5):.4f}")
for lo, hi in ((0, 100), (100, 200), (200, 400), (400, 800), (800, 1600), (1600, 4000)):
    m = (d >= lo) & (d < hi)
    if m.sum():
        print(f"    r {lo:4d}-{hi:4d} px: {m.sum():6d} stars, completeness median {np.median(c[m]):.3f}, min {c[m].min():.2f}, floored {np.mean(c[m] < 0.1):.3f}")
print(f"  per-magnitude-bin mean completeness of the radial model (_rcomp): {np.round(ast._rcomp, 3).tolist()}")
# best cell sCMD with radii (CRN draw as scored)
bs = json.load(open(f"{BEST[cl]}/bootstrap_summary.json")) if BEST[cl] else None
if bs:
    run, age, dm, e = bs["simulation_id"], bs["age_gyr"], bs["distance_modulus"], bs["extinction_ebv"]
    _, make = ctx.model(run, age)
    cat = make(np.random.RandomState(s.crn_seed), dm, e, with_radius=True)
    sim = np.column_stack([cat[:, 0] - cat[:, 1], cat[:, 0], cat[:, 2]])
    print(f"  best cell: run {run} {age} Gyr mu {dm} E {e}; sCMD stars {len(sim)}")
    from isochronetoolbox.scmd.pipeline import _window
    from isochronetoolbox.scmd.stats import ks_2d
    w = _window(sim[:, :2], s.ks_window)
    ks, _ = ks_2d(ctx.obs3, sim[w, :2], ctx.obs3_cdf, s.ks_percentile)
    print(f"  KS of this draw {ks:.5f} (bootstrap null mean {bs['ks_mean']:.5f} sd {bs['ks_std']:.5f})")
    sr = ctx.rcut.trace(sim[:, 0], sim[:, 1])
    obs = np.column_stack([fit.vi.values, fit.v.values, np.hypot(fit.x.values - cf[0], fit.y.values - cf[1])])
    def off(p, ridge):
        o = np.argsort(ridge.mag)
        return p[:, 0] - np.interp(p[:, 1], ridge.mag[o], ridge.color[o])
    do, dsim = off(obs, ctx.rcut.ridge), off(sim, sr)
    sg = s.sgb_v
    lo, hi = sg + 0.6, sg + 1.9
    mo, ms = (obs[:, 1] > lo) & (obs[:, 1] < hi), (sim[:, 1] > lo) & (sim[:, 1] < hi)
    wo, ws = robust_sigma(do[mo]), robust_sigma(dsim[ms])
    print(f"  MS width F606W {lo:.2f}-{hi:.2f}: obs {wo:.4f} ({mo.sum()}), sCMD {ws:.4f} ({ms.sum()}), quadrature excess {np.sqrt(max(wo**2 - ws**2, 0)):.4f}")
    # tails: fraction beyond 3 robust sigma of the sCMD core
    print(f"    share |offset| > 0.03: obs {np.mean(np.abs(do[mo] - np.median(do[mo])) > 0.03):.3f}, sCMD {np.mean(np.abs(dsim[ms] - np.median(dsim[ms])) > 0.03):.3f}")
    print("  F606W bin | obs width (n) | sCMD width (n) | excess (quadrature)")
    for b0 in np.arange(sg + 0.4, sg + 2.0, 0.4):
        mo2, ms2 = (obs[:, 1] > b0) & (obs[:, 1] < b0 + 0.4), (sim[:, 1] > b0) & (sim[:, 1] < b0 + 0.4)
        a1, a2 = robust_sigma(do[mo2]), robust_sigma(dsim[ms2])
        print(f"    {b0:.2f}-{b0 + 0.4:.2f} | {a1:.4f} ({mo2.sum()}) | {a2:.4f} ({ms2.sum()}) | {np.sqrt(max(a1**2 - a2**2, 0)):.4f}")
    print("  radius bin (px) | obs width (n) | sCMD width (n) | excess | AST completeness at the MS (median)")
    q = np.percentile(obs[mo, 2], [0, 25, 50, 75, 100])
    for r0, r1 in zip(q[:-1], q[1:]):
        mo3 = mo & (obs[:, 2] >= r0) & (obs[:, 2] <= r1)
        ms3 = ms & (sim[:, 2] >= r0) & (sim[:, 2] <= r1)
        a1, a2 = robust_sigma(do[mo3]), robust_sigma(dsim[ms3])
        cc = ast.nearest.completeness(fit.v.values[mo3] - s.zp_v, fit.i.values[mo3] - s.zp_i, obs[mo3, 2])
        print(f"    {r0:6.0f}-{r1:6.0f} | {a1:.4f} ({mo3.sum()}) | {a2:.4f} ({ms3.sum()}) | {np.sqrt(max(a1**2 - a2**2, 0)):.4f} | {np.median(cc):.3f}")
    # radius distributions obs vs sCMD (all fit stars in the window)
    print(f"  radius percentiles 10/50/90: obs {np.percentile(obs[:, 2], [10, 50, 90]).round(0)}, sCMD {np.percentile(sim[:, 2], [10, 50, 90]).round(0)}")
    # zp map summary
    print(f"  zp map on the fit stars: rms of the correction (from the raw stars) - see A7_zp.py")
print(f"  done in {time.time() - t0:.0f} s")
