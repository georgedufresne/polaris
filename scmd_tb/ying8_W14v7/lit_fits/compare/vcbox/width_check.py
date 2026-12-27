"""Why are our VCBOX99 age posteriors wider than Martin Ying's? Read-only checks on the finished fits and his 2D-KS files.

2026-12-27. Per cluster (NGC 4147, M55A, NGC 5053, M30; M15 ours only, his on-disk file is not his fit):
1. Age sd three ways: ours with our rule (strict: bootstrap-null density, cut at null mean + 3 sd), ours with his rule
   (Gaussian in KS - KS_min, width = (0.003 / his best KS) x our best KS), his file with his rule (s = 0.003).
   The first step is the weighting; what is left between the last two is the KS landscape (isochrones, data, search).
2. KS profile: lowest KS at each age over all sets, minus the overall lowest, in units of each side's rule width.
   Under his rule a cell 1 width above the best gets weight 0.61, 2 widths 0.14, 3 widths 0.01.
3. Where the extra width sits under his rule: weight at >= 13.5 Gyr and <= 11.0 Gyr, distance spread, weight at the
   far-distance box edge, and the age-distance correlation.
4. Noise: our bootstrap-null sd against the rule width, and the number of stars we fit.
Output: width_check.txt here.
"""
import os, json
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FITS = os.path.join(os.path.dirname(os.path.dirname(HERE)), "fits")
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
HIS = {"NGC4147": f"{C}/NGC4147/utile/NGC4147_chi2_vorbin.csv", "M55A": f"{C}/M55/utile/M55_2dks_chi2.csv",
       "NGC5053": f"{C}/NGC5053/utiles/NGC5053_chi2_2dKS.csv", "M30": f"{C}/M30/utile/M30_chi2_2dks.csv", "M15": None}
BOX_TOP = {"NGC4147": 16.50, "M55A": 14.10, "NGC5053": 16.40, "M30": 14.90, "M15": 15.60}
REL_MEAN = 0.25
out = []
say = lambda s="": (print(s), out.append(s))


def wsd(x, w):
    w = w / w.sum(); m = (w * x).sum()
    return m, np.sqrt((w * (x - m) ** 2).sum())


def describe(tag, f, w, top):
    w = w / w.sum()
    m, s = wsd(f.age.to_numpy(), w)
    dm_m, dm_s = wsd(f.dm.to_numpy(), w)
    r = np.sum(w * (f.age - m) * (f.dm - dm_m)) / (s * dm_s)
    say(f"   {tag:22s} age {m:5.2f} +- {s:4.2f} | w(>=13.5) {w[f.age.to_numpy() >= 13.499].sum():.2f}  "
        f"w(<=11.0) {w[f.age.to_numpy() <= 11.001].sum():.2f} | mu sd {dm_s:.3f}, at far edge "
        f"{w[f.dm.to_numpy() >= top - 0.005].sum():.2f}, corr(age, mu) {r:+.2f}")


for cl in ("NGC4147", "M55A", "NGC5053", "M30", "M15"):
    V = f"{FITS}/{cl}_VCBOX99_refined"
    g = pd.read_csv(f"{V}/combined_2d_ks_results.csv")
    g = g.rename(columns={"simulation_id": "run", "age_gyr": "age", "distance_modulus": "dm", "extinction_ebv": "E",
                          "ks_statistic": "ks"})
    g["age"] = g.age.round(1)
    ours = g.loc[g.groupby(["run", "age"]).ks.idxmin()].reset_index(drop=True)
    st = pd.read_csv(f"{V}/posterior_strict/posterior_weights.csv").rename(columns={
        "age_gyr": "age", "distance_modulus": "dm", "extinction_ebv": "E", "ks_statistic": "ks"})
    null = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv").ks_statistic
    nsd = null.std()
    if HIS[cl]:
        d = pd.read_csv(HIS[cl]); d = d[d.chi2 < 1]
        his = pd.DataFrame({"age": (d.age / 1000).round(1), "dm": d.dm, "ks": d.chi2}).reset_index(drop=True)
        rel = 0.003 / his.ks.min()
    else:
        his, rel = None, REL_MEAN
    s_o = rel * ours.ks.min()
    say(f"\n== {cl}: our best KS {ours.ks.min():.5f}, his-rule width on ours {s_o:.5f}; our null sd {nsd:.5f} "
        f"(= {nsd / s_o:.2f} rule widths); stars fitted {int(g.n_observed.median())}"
        + (f"; his best KS {his.ks.min():.5f}, width 0.003" if his is not None else "; no usable file of his"))
    say("   1/3. age posterior and where the weight sits")
    describe("ours, our rule", st, st.P_KS_normalized.to_numpy(), BOX_TOP[cl])
    describe("ours, his rule", ours, np.exp(-0.5 * ((ours.ks - ours.ks.min()) / s_o) ** 2).to_numpy(), BOX_TOP[cl])
    if his is not None:
        describe("his file, his rule", his, np.exp(-0.5 * ((his.ks - his.ks.min()) / 0.003) ** 2).to_numpy(), BOX_TOP[cl])
    say("   2. lowest KS at each age above the overall lowest, in rule widths (ours | his)")
    po = (ours.groupby("age").ks.min() - ours.ks.min()) / s_o
    ph = (his.groupby("age").ks.min() - his.ks.min()) / 0.003 if his is not None else None
    ages = [a for a in np.arange(10.0, 16.01, 0.5)]
    say("      age   " + " ".join(f"{a:5.1f}" for a in ages))
    say("      ours  " + " ".join(f"{po.get(round(a, 1), np.nan):5.1f}" for a in ages))
    if ph is not None:
        say("      his   " + " ".join(f"{ph.get(round(a, 1), np.nan):5.1f}" for a in ages))
    # sets within 1 rule width of the best, per age: how many sets reach near-best fits at old ages
    no = ours[ours.ks <= ours.ks.min() + s_o].groupby("age").run.nunique()
    say("      sets within 1 width, ours  " + " ".join(f"{int(no.get(round(a, 1), 0)):4d}" for a in ages) +
        f"   (of {ours.run.nunique()})")
    if his is not None:
        nh = d[d.chi2 <= his.ks.min() + 0.003].assign(a=(d.age / 1000).round(1)).groupby("a").mc_num.nunique()
        say("      sets within 1 width, his   " + " ".join(f"{int(nh.get(round(a, 1), 0)):4d}" for a in ages) +
            f"   (of {d.mc_num.nunique()})")
open(os.path.join(HERE, "width_check.txt"), "w").write("\n".join(out) + "\n")
