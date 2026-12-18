#!/usr/bin/env python3
"""Which physics inputs make W differ from Ying's isochrones for the same set? M30, 150 shared sets, 12 and 16 Gyr, both in
Ying's colours (W through the V&C table at the set's composition), absolute magnitudes, turnoff-point-free measures:
  ms   MS colour at fixed M606, mean over 4.6-5.4      rgb  RGB colour at fixed M606, mean over 1.0-2.5
  sgb  SGB M606 at fixed colour, mean over turnoff colour + 0.02..0.05
  mass mass at fixed M606, mean over 4.6-5.4           tom  mass on the lower RGB (M606 2.5), the age clock
For each measure: W - Ying per set, then an OLS on the standardised inputs (each input's sd over these sets): the
coefficient is the W - Ying change per sd of that input. An input that both codes treat the same has coefficient ~0;
one that is live in W and dead in Ying (or the reverse) shows up with W's (or minus Ying's) own sensitivity.
    w_vs_ying_inputs.py -> w_vs_ying_inputs.txt, w_vs_ying_inputs.csv"""
import os, sys
import h5py, numpy as np, pandas as pd
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"; H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, f"{E8}/lit_fits"); sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, y_block   # noqa: E402
import posterior_lit as PL                           # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__))
VAR = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{run}"
T9 = f"{H}/t9/bc"
shared = sorted(set(int(x) for x in open(f"{E8}/lit_fits/fits/M30_WVC_refined/runs.txt").read().split())
                & set(int(x) for x in open(f"{E8}/lit_fits/fits/M30_yingiso_refined/runs.txt").read().split()))
runs = shared[::2][:400]
mc = PL.P.read_mc_inputs(VAR, runs).set_index("simulation_id")


def feats(m, v, c):
    m, v, c = (np.asarray(x) for x in (m, v, c)); o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    tip = int(np.argmin(v)); m, v, c = m[:tip + 1], v[:tip + 1], c[:tip + 1]
    i = int(np.argmin(np.where(m < 1.2, c, 9))); j = i + int(np.argmax(c[i:] >= c[i] + 0.05))
    vm, cm, mm = v[:i + 1], c[:i + 1], m[:i + 1]; om = np.argsort(vm)
    vg, cg, mg = v[j:], c[j:], m[j:]; og = np.argsort(vg)
    k = np.maximum.accumulate(c[i:j + 1] - c[i]); u, idx = np.unique(k, return_index=True)
    gm = np.linspace(4.6, 5.4, 17); gr = np.linspace(1.0, 2.5, 16); gs = np.linspace(0.02, 0.05, 7)
    return dict(ms=np.mean(np.interp(gm, vm[om], cm[om])), rgb=np.mean(np.interp(gr, vg[og], cg[og])),
                sgb=np.mean(np.interp(gs, u, v[i:j + 1][idx])), mass=np.mean(np.interp(gm, vm[om], mm[om])),
                tom=float(np.interp(2.5, vg[og], mg[og])))


h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")
rec = []
for r in runs:
    v = mc.loc[r]
    p = f"{T9}/bc_vcs_feh{round(v.FeH, 2):+.2f}_afe{round(v.alphafe, 2):+.2f}.npz"
    if not os.path.exists(p):
        import subprocess
        subprocess.run([sys.executable, f"{H}/t9/make_vcs_bc.py", f"{round(v.FeH, 2):.2f}", f"{round(v.alphafe, 2):.2f}", p], check=True, capture_output=True)
    bc = BCTable(p)
    for age in (12.0, 16.0):
        try:
            fy = feats(*y_block(h5, r, age))
            fw = feats(*mags(w_block(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{r}/isos/isochrones_example.txt", age), bc))
        except Exception as ex:                                     # noqa: BLE001
            print(r, age, "skip", repr(ex)[:60]); continue
        rec.append(dict(run=r, age=age, **{f"d_{k}": fw[k] - fy[k] for k in fw}, **{f"y_{k}": fy[k] for k in fy}))
d = pd.DataFrame(rec).join(mc, on="run")
d.to_csv(f"{Z}/w_vs_ying_inputs.csv", index=False)
inputs = [c for c in mc.columns if c not in ("Y",) and mc[c].std() > 1e-9 and c != "simulation_id"]
out = [f"M30 W - Ying per set (150 sets), Ying's colours; OLS of the difference on the standardised inputs (per sd); "
       f"t = coefficient / its standard error; R^2 of the fit. Inputs: {', '.join(inputs)}"]
for half, hsel in (("cocoef >= 1 (the half Ying's fits use)", d.cocoef >= 1), ("cocoef < 1", d.cocoef < 1)):
    out.append(f"\n===== {half}")
    for age, x in d[hsel].groupby("age"):
        ins = [c for c in inputs if c != "cocoef"]
        X = (x[ins] - x[ins].mean()) / x[ins].std()
        X["KTTAU"] = (x.KTTAU == 5).astype(float) - (x.KTTAU == 5).mean()
        A = np.column_stack([np.ones(len(X)), X.values])
        out.append(f"{age:.0f} Gyr ({len(x)} sets)")
        for q in ("ms", "rgb", "sgb", "mass", "tom"):
            y = x[f"d_{q}"].values; ok = np.isfinite(y)
            beta, *_ = np.linalg.lstsq(A[ok], y[ok], rcond=None)
            res = y[ok] - A[ok] @ beta; s2 = res @ res / max(1, ok.sum() - A.shape[1])
            se = np.sqrt(np.diag(s2 * np.linalg.pinv(A[ok].T @ A[ok])))
            r2 = 1 - res @ res / np.sum((y[ok] - y[ok].mean()) ** 2)
            top = sorted(zip(ins, beta[1:], beta[1:] / se[1:]), key=lambda t: -abs(t[2]))[:4]
            out.append(f"  {q:4s}: mean W-Ying {np.nanmean(y):+.4f}, sd {np.nanstd(y):.4f}, R^2 {r2:.2f}, resid sd {np.sqrt(s2):.4f}; "
                       + ", ".join(f"{n.replace('SSTANDARD', 'S')} {b:+.4f} (t {t:+.1f})" for n, b, t in top))
txt = "\n".join(out); open(f"{Z}/w_vs_ying_inputs.txt", "w").write(txt + "\n"); print(txt)
