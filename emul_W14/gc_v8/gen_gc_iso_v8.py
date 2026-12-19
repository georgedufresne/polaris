#!/usr/bin/env python3
"""W ext + age head v8 isochrones for the GC fits (2026-12-19; user: "let's then redo all the clusters ... with W ext +
v8"; Z: "Ying's Z for his sets").

The production generator, emul_W14/gc_v7/gen_gc_iso.py (v1.4 recipe: pyeep-1.4 EEP grid, tol 5, tip-anchored
monotonic mass, the flow's mode, 1200 masses 0.10-2.5, cond zero, MIST-format output), loaded as a module and run with:
  - the package of CONF1DENCE-W commit 5fc61d1 (2026-12-18): flow W ext (W_v14.pt, md5 336e3b9a) + age_head_v8.pt.
    The same wrapper with the interim flow + v7 reproduced production iso_m30w1000 exactly (scmd_tb/ying8_W14v7/
    lit_fits/compare/agehead_v8, check_val.py);
  - two changes to invert(), both acting only on rows that crash or corrupt the sCMD code
    (compare/agehead_v8/README.md):
    1. jump guard: below the first selected EEP, a root more than JUMP = 25 mass-grid steps (0.05 Msun) below the
       running cap is treated as absent. In 5436 good e8 M30 blocks the largest step between neighbouring rows is 5.9
       steps; in all 24 broken blocks the spurious drop is 127-180 steps (a ~0.35 Msun root at an RGB EEP, which set the
       cap so low that every lower EEP was skipped: no main sequence, log L up to 9, NaN colours, crashed grid units);
    2. bottom plateau: of the leading rows that share the lowest mass (the running minimum clamps v8's rising
       bottom-of-MS roots), only the last is kept (= compare/agehead_v8/fix_bottom.py);
  - output under emul_W14/gc_v8/iso_<cluster>; cluster m55aw1000 (the alpha-corrected M55 sets, as lit_fits' M55A_W);
    m15w1000 ages extended to 8-17 Gyr (the production W fit hit its 16 Gyr top).
Z: pass --z-factor 1.0 for Ying's physics sets (M15, M30, M55A, NGC 4147, 5053, 5466, 6362: his runner's gs98getz),
1.121 for 47 Tuc (our DSEP4 sets, our gs98getz). The generator prints the W [Fe/H] it uses per run.
    gen_gc_iso_v8.py --cluster KEY --z-factor F [--outdir DIR] RUN...      (same arguments as gen_gc_iso.py)"""
import importlib.util
import os
import sys

import numpy as np

S = "/dartfs-hpc/scratch/f007058/emul_W14"
N = f"{S}/CONF1DENCE-W_5fc61d1"
V8 = f"{S}/gc_v8"
JUMP = 25
sys.path.insert(0, N)
import predict_W  # noqa: E402
import isochrone_W  # noqa: E402,F401
assert os.path.dirname(os.path.abspath(predict_W.__file__)) == N
predict_W.MODELS["v14"]["ckpt"] = f"{N}/data/model/DSEE_W_v14/W_v14.pt"
predict_W.MODELS["v14"]["age"] = f"{N}/data/model/DSEE_W_v14/age_head_v8.pt"
_spec = importlib.util.spec_from_file_location("gen_gc_iso", f"{S}/gc_v7/gen_gc_iso.py")
g = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(g)        # its imports find the 5fc61d1 predict_W / isochrone_W already loaded above


def invert(ah, p22, eg, mg, LA, age_gyr, mlo, mhi, tol=5, nbis=44):
    """gen_gc_iso.invert (= isochrone_W.age_inversion v1.4) + the jump guard + the bottom-plateau drop."""
    tgt = np.log10(age_gyr * 1e9)
    F = LA - tgt
    neep, nm = F.shape
    desc = (F[:, :-1] > 0) & (F[:, 1:] <= 0)
    sel = np.full(neep, -1, int); cap = nm - 2; started = False
    for r in range(neep - 1, -1, -1):
        c0 = np.nonzero(desc[r])[0]
        c = c0[(c0 <= cap) & (c0 >= cap - JUMP)] if started else c0[c0 <= cap]
        if len(c) == 0:
            a = c0[(c0 > cap) & (c0 <= cap + tol)]
            if len(a): sel[r] = a[0]
            continue
        sel[r] = c[-1]; cap = c[-1]; started = True
    rows = np.nonzero(sel >= 0)[0]
    if len(rows) == 0:
        return np.array([]), np.array([])
    j = sel[rows]; e = eg[rows]; lo = mg[j].copy(); hi = mg[j + 1].copy(); flo = F[rows, j]
    for _ in range(nbis):
        mid = 0.5 * (lo + hi); fm = ah.log_age(e, mid, p22) - tgt
        same = np.sign(fm) == np.sign(flo)
        lo = np.where(same, mid, lo); hi = np.where(same, hi, mid); flo = np.where(same, fm, flo)
    m = 0.5 * (lo + hi)
    m = np.maximum.accumulate(m) if tol == 0 else np.minimum.accumulate(m[::-1])[::-1]
    ok = (m > mlo + 1e-6) & (m < mhi - 1e-6)
    m, e = m[ok], e[ok]
    k = 0
    while k + 1 < len(m) and m[k + 1] == m[0]:
        k += 1
    return m[k:], e[k:]


g.invert = invert
for key, cfg in g.CLUSTERS.items():
    cfg["outdir"] = f"{V8}/iso_{key}"
g.CLUSTERS["m15w1000"]["ages"] = (8.0, 17.0)
g.CLUSTERS["m55aw1000"] = dict(vardir=f"{S}/gc_v7/m55a_1000/var", prefix="varfeh-190.", ages=(8.0, 17.0),
                               outdir=f"{V8}/iso_m55aw1000")
g.predict_age_ckpt = lambda: predict_W.MODELS["v14"]["age"]
print(f"gen_gc_iso_v8: flow {predict_W.MODELS['v14']['ckpt']}, age head {predict_W.MODELS['v14']['age']}, "
      f"jump guard {JUMP} steps, bottom-plateau drop", flush=True)
if __name__ == "__main__":
    g.main()
