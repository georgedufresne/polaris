"""F02 verify: response of Ying's isochrone colours to alexcoef vs CMIXLA (per 1 sd of the input), cocoef step included."""
import sys, numpy as np
sys.argv = ["x", sys.argv[1], "12400", "300"]
src = open("cocoef_step.py").read().split("print(f\"{cl} {age} Myr")[0]
exec(src)
ia, im = items.index("alexcoef"), items.index("CMIXLA")
for n, i in (("MS2_c", 3), ("RGB_c", 5), ("TO_c", 0)):
    y = R[:, i]; ok = np.isfinite(y); b, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None)
    cols = [j for j, nn in enumerate(items) if nn not in ("cocoef", "KTTAU") and np.std(V[:, j]) > 0]
    ja, jm = 1 + cols.index(ia), 1 + cols.index(im)
    e = y[ok] - X[ok] @ b; s2 = e @ e / (ok.sum() - X.shape[1]); se = np.sqrt(np.diag(s2 * np.linalg.inv(X[ok].T @ X[ok])))
    print(f"{cl} {n}: alexcoef {1000*b[ja]*V[:,ia].std():+.1f} +- {1000*se[ja]*V[:,ia].std():.1f} mmag/sd, CMIXLA {1000*b[jm]*V[:,im].std():+.1f} mmag/sd")
