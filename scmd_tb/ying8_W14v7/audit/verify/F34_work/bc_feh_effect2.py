"""F34 follow-up: truth = 8.3 Gyr with BCs interpolated to [Fe/H]=+0.34 (0.64 fehp025 + 0.36 fehp050);
fehm300 candidates 6.0-9.6 Gyr; two metrics: uniform arc length, and star-count weighted (IMF m^-1.02, i.e. what a KS sees)."""
import sys, numpy as np, pandas as pd
sys.argv = sys.argv[:1]
exec(open("bc_feh_effect.py").read().split("# 1) BC differences")[0])
def cmd_mix(age, w=0.64):
    _, r = select_age(iso, age, exact=True); r = r[r["EEP"] < 605]
    T, g = 10 ** r["log_Teff"].values, r["log_g"].values
    bc = w * BC["fehp025"](T, g) + (1 - w) * BC["fehp050"](T, g)
    mb = 4.75 - 2.5 * r["log_L"].values
    G, BP, RP = (mb - bc[:, k] for k in range(3)); ok = np.isfinite(G + BP + RP)
    return np.c_[BP[ok] - RP[ok], G[ok]], r["initial_mass"].values[ok]
def cmd3(age):
    _, r = select_age(iso, age, exact=True); r = r[r["EEP"] < 605]
    bc = BC["fehm300"](10 ** r["log_Teff"].values, r["log_g"].values)
    mb = 4.75 - 2.5 * r["log_L"].values
    G, BP, RP = (mb - bc[:, k] for k in range(3)); ok = np.isfinite(G + BP + RP)
    return np.c_[BP[ok] - RP[ok], G[ok]]
def dense(c, n=6000):
    seg = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; t = np.linspace(0, seg[-1], n)
    return np.c_[np.interp(t, seg, c[:, 0]), np.interp(t, seg, c[:, 1])]
tc, tm = cmd_mix(8.3)
sel = (tc[:, 1] > -0.5) & (tc[:, 1] < 6.0)
dtr = dense(tc[sel]); arc = dtr[::10]
rng = np.random.RandomState(1)
m = tm[sel]; mm = np.linspace(m.min(), m.max(), 20000); p = mm ** -1.02; p /= p.sum()
ms = rng.choice(mm, 3000, p=p)
imfpts = np.c_[np.interp(ms, m, tc[sel][:, 0]), np.interp(ms, m, tc[sel][:, 1])]
for name, truth in [("arc", arc), ("imf", imfpts)]:
    res = []
    for age in np.round(np.arange(6.0, 9.61, 0.1), 1):
        cand = dense(cmd3(age))
        f = lambda q: np.mean(cKDTree(cand + q).query(truth)[0] ** 2)
        o = min((minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-11)) for x0 in
                 ([0.06, -0.05], [0.06, -0.15], [0.06, 0.05])), key=lambda o: o.fun)
        res.append((age, np.sqrt(o.fun), *o.x))
    res = pd.DataFrame(res, columns=["age", "rms", "dC", "dG"]); i = int(res.rms.idxmin())
    sl = res.iloc[max(i - 3, 0):i + 4]; c2 = np.polyfit(sl.age, sl.rms ** 2, 2)
    print(f"[{name}] truth 8.3 Gyr BC[Fe/H]=+0.34; best fehm300 age {res.age[i]} (parabola {-c2[1]/(2*c2[0]):.2f}) "
          f"rms {res.rms[i]:.4f} (at 8.3: {res.rms[res.age==8.3].values[0]:.4f}) dC {res.dC[i]:+.4f} dG {res.dG[i]:+.4f}")
    print(res.iloc[::3].round(4).to_string(index=False))
