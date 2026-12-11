"""F27 verification: robustness of the 'Gaussian rule' ages from Ying's fiducial-line (simple_iso) and 2D-KS files, M30/M55
(plus NGC 5466/5053 controls). Prints chi2 scales, profile minima per age, dm/red edge fractions, widths."""
import h5py, numpy as np, pandas as pd
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"; Z = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo"
F = {"M30": ("M30/utile/M30_chi2_simple_iso.csv", "M30/utile/M30_chi2_2dks.csv", (14.6, 14.9, 0.0, 0.10)),
     "M55": ("M55/utile/M55_chi2_simple_iso.csv", "M55/utile/M55_2dks_chi2.csv", (13.7, 14.2, 0.05, 0.15)),
     "NGC5466": ("NGC5466/utiles/NGC5466_chi2_simple_iso.csv", None, None),
     "NGC5053": ("NGC5053/utiles/NGC5053_chi2_simple_iso.csv", None, None)}
def rule(d, s, col="chi2"):
    w = np.exp(-0.5 * ((d[col] - d[col].min()) / s) ** 2); w /= w.sum()
    m = np.sum(w * d.age); sd = np.sqrt(np.sum(w * (d.age - m) ** 2))
    return m, sd, np.sum(w * d.dm), np.sum(w * d.red), 1 / np.sum(w ** 2)
for cl, (fs, fk, box) in F.items():
    for lab, f in (("simple_iso", fs), ("2dks", fk)):
        if f is None: continue
        d = pd.read_csv(f"{C}/{f}"); d["age"] = d.age / 1000
        print(f"\n== {cl} {lab} {f}: {len(d)} cells, {d.mc_num.nunique()} runs, ages {d.age.min()}-{d.age.max()}, "
              f"dm {d.dm.min():.3f}-{d.dm.max():.3f}, red {d.red.min():.3f}-{d.red.max():.3f}")
        q = d.chi2.quantile([0, .001, .01, .1, .5]).values
        print("  stat quantiles min/0.1%/1%/10%/50%:", np.round(q, 5))
        for s in (0.001, 0.003, 0.01, 0.03):
            m, sd, dm, red, neff = rule(d, s); print(f"  sigma {s}: age {m:.2f}+-{sd:.2f} dm {dm:.3f} red {red:.3f} Neff {neff:.0f}")
        for fr in (0.05, 0.1, 0.25):
            s = fr * d.chi2.min(); m, sd, dm, red, neff = rule(d, s)
            print(f"  sigma {fr}xmin={s:.4f}: age {m:.2f}+-{sd:.2f} dm {dm:.3f} red {red:.3f} Neff {neff:.0f}")
        top = d.nsmallest(20, "chi2"); print("  20 best cells age mean %.2f (range %.1f-%.1f), dm mean %.3f, red mean %.3f" % (top.age.mean(), top.age.min(), top.age.max(), top.dm.mean(), top.red.mean()))
        prof = d.groupby(d.age.round(1)).chi2.min()
        print("  profile min stat by age (every 1 Gyr):", {a: round(v, 4) for a, v in prof.items() if abs(a - round(a)) < 1e-6})
        if box:
            best = d.nsmallest(max(1, len(d) // 1000), "chi2")
            print(f"  best 0.1% cells: frac dm within 0.01 of bottom {box[0]}: {(best.dm < box[0] + 0.01).mean():.2f}, top: {(best.dm > box[1] - 0.01).mean():.2f};"
                  f" red within 0.005 of bottom {box[2]}: {(best.red < box[2] + 0.005).mean():.2f}, top {(best.red > box[3]-0.005).mean():.2f}")
