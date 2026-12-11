#!/usr/bin/env python3
"""Toy model of the sCMD 2D-KS posterior with a known truth (lit_fits statistics, STATS.md sect. 3).

Units: KS in null z-scores, z = (KS - m0) / s0, so the bootstrap null is N(0, 1) at a single, known cell.
Per (run r, age t) the table's minimum KS is modelled as
    z(r, t) = Delta(r, t) + zD + zC + min_{j<=M} u_j(r, t)
  zD ~ N(0, sD)   data noise common to every cell (the data half of the null, minus its cell-specific part)
  zC ~ N(0, sC)   common-random-number (CRN) offset of the one seed shared by all cells (audit F07: 0.3-0.8 s0)
  u_j ~ N(0, su)  cell-specific noise (model noise of one CRN draw + cell-specific data noise, audit F08: 0.1-0.3 s0),
                  minimised over M candidate (mu, E) cells: the winner's curse of profiling (audit F07: 0.5-0.9 s0)
  sD^2 + sC^2 + su^2 = 1 (a single fixed cell reproduces the null); su^2 = s_model^2 - sC^2 + s_cell_data^2 with the
  measured per-cell model noise s_model = 0.65 s0 (NGC 4147: 0.0035 / 0.00535), so sC <= 0.65; defaults sC 0.5,
  cell data 0.2 -> su 0.46, sD 0.73.
  Delta(r, t) = g_r + ((t - t_r) / w)^2 (w = w_young for t < t_r, w_old above): misfit along the distance-profiled valley,
  t_r = t* + beta_r - beta*: run r's best age (beta = physics age offset, degenerate with age, ~N(0, sig_beta));
  g_r >= 0: the run's misfit floor (non-degenerate physics), ~|N(0, g_scale)|.
  The profiled distance of (r, t): mu0_opt = mu0* - (t - t_r) / S (valley slope S Gyr/mag, older <-> shorter).
  Flat boxes clip mu0_opt to the box and add ((mu0_opt - edge) / w_mu)^2 to z (w_mu = 0.03 mag at fixed (r, t)).
Estimators (all: kernel = N(0,1) density inside z <= k, (r, t) weights summed over runs, mean +- sd over the age grid
8-17 Gyr in 0.1, ceiling 17):
  prod     old flat box (centre mu0_c + off_old, half-width 0.15 mag), k = 3     [the production rule]
  box      flat literature box mu0_c +- 3 s_mu0, k = 3
  prior    Gaussian prior N(mu0_opt; mu0_c, s_mu0) x kernel, k = 3                  [the lit_fits primary]
  prior_k2, prior_k4, prior_eq (kernel 1 inside the cut), prior_shift (null shifted to the best z), prior_sharp
  (Gaussian kernel in z - z_min with sd 0.3: a likelihood-like sharp rule, for comparison only), prior_dgauss (the
  same with sd 1/sqrt2 = posterior_lit.py's prior_dgauss, audit F16's "sd/sqrt2" rule)
Truth: t*, beta* and mu0* either drawn from their priors each replication ("ensemble": Bayesian coverage) or fixed at
the prior centre with beta* = 0 ("centre"). "mock": the truth run (beta_r = beta*, g_r = 0) is one of the runs.
    toy_model.py [--reps N] [--runs N] [--scen NAME ...]   -> toy/toy_results.csv, toy/toy_log.txt"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
AGES = np.round(np.arange(8.0, 17.0001, 0.1), 1)

BASE = dict(t_true=12.0, sig_beta=0.8, g_scale=6.5, w_young=1.0, w_old=1.0, S=15.0, s_mu0=0.075, off_old=0.03,
            half_old=0.15, w_mu=0.03, sC=0.5, s_model=0.65, s_cell_data=0.2, M=5, runs=1000, truth="ensemble", mock=False)
SCEN = {
    "informative_ens": dict(),
    "informative_ctr": dict(truth="centre"),
    "flat_ens": dict(w_young=3.0, w_old=3.0),
    "flat_ctr": dict(w_young=3.0, w_old=3.0, truth="centre"),
    "flatold_ens": dict(w_young=1.0, w_old=4.0),
    "flatold_ctr": dict(w_young=1.0, w_old=4.0, truth="centre"),
    "flatold_ens_t135": dict(w_young=1.0, w_old=4.0, t_true=13.5),
    "realnull_flat_ens": dict(w_young=3.0, w_old=3.0, kernel="emp"),
    "realnull_flatold_ens": dict(w_young=1.0, w_old=4.0, kernel="emp"),
    "realnull_veryflatold_ens": dict(w_young=1.0, w_old=8.0, kernel="emp"),
    "realnull_veryflatold_g3_ens": dict(w_young=1.0, w_old=8.0, kernel="emp", g_scale=3.0),
    "realnull_veryflatold_g3_ctr": dict(w_young=1.0, w_old=8.0, kernel="emp", g_scale=3.0, truth="centre"),
    "realnull_mockA_veryflatold": dict(w_young=1.0, w_old=8.0, kernel="emp", truth="centre", mock=True, runs=150),
    "flat_ens_sC063": dict(w_young=3.0, w_old=3.0, sC=0.63),
    "flat_ens_sC03": dict(w_young=3.0, w_old=3.0, sC=0.3),
    "veryflatold_ens": dict(w_young=1.0, w_old=8.0),
    "veryflatold_ctr": dict(w_young=1.0, w_old=8.0, truth="centre"),
    "mockA_veryflatold": dict(w_young=1.0, w_old=8.0, truth="centre", mock=True, runs=150, t_true=12.0),
    "mockB_veryflatold": dict(w_young=1.0, w_old=8.0, truth="centre", mock=True, runs=150, t_true=13.5),
    "flat_ens_M10": dict(w_young=3.0, w_old=3.0, M=10),
    "flat_ens_slope10": dict(w_young=3.0, w_old=3.0, S=10.0),
    "flat_ens_slope19": dict(w_young=3.0, w_old=3.0, S=19.0),
    "mockA_flatold": dict(w_young=1.0, w_old=4.0, truth="centre", mock=True, runs=150, t_true=12.0),
    "mockB_flatold": dict(w_young=1.0, w_old=4.0, truth="centre", mock=True, runs=150, t_true=13.5),
    "mockA_flat": dict(w_young=3.0, w_old=3.0, truth="centre", mock=True, runs=150, t_true=12.0),
    "mockB_flat": dict(w_young=3.0, w_old=3.0, truth="centre", mock=True, runs=150, t_true=13.5),
}
VARIANTS = ["prod", "box", "prior", "prior_k2", "prior_k4", "prior_eq", "prior_shift", "prior_sharp", "prior_dgauss"]
# real-null option (kernel="emp"): the NGC 4147 bootstrap null in z units (skewness ~1.0); its KDE is the kernel and the
# cell-specific noise u is drawn from it (scaled to su), so the tail of the noise and of the kernel are the real ones
_NULL = None


def emp_null():
    global _NULL
    if _NULL is None:
        from scipy.stats import gaussian_kde
        b = pd.read_csv("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/NGC4147_refined/bootstrap_2d_ks_results.csv").ks_statistic.values
        z = (b - b.mean()) / b.std()
        kde = gaussian_kde(z, bw_method="scott")
        x = np.linspace(-6, 12, 18001)
        _NULL = (z, x, kde(x))
    return _NULL


def phi(z):
    return np.exp(-0.5 * z * z)


def one(p, rng, mu0_c=0.0, common_fixed=None):
    """One replication: per-variant (mean, sd, p16, p84, n_eff, mc_sd) and the truth."""
    nr = p["runs"]
    if p["truth"] == "ensemble":
        beta_s, mu0_s = rng.normal(0, p["sig_beta"]), mu0_c + rng.normal(0, p["s_mu0"])
    else:
        beta_s, mu0_s = 0.0, mu0_c
    beta = rng.normal(0, p["sig_beta"], nr)
    g = np.abs(rng.normal(0, p["g_scale"], nr))
    if p["mock"]:
        beta[0], g[0] = beta_s, 0.0
    t_r = p["t_true"] + beta - beta_s
    dt = AGES[None, :] - t_r[:, None]
    w = np.where(dt < 0, p["w_young"], p["w_old"])
    delta = g[:, None] + (dt / w) ** 2
    mu0_opt = mu0_s - dt / p["S"]
    su = np.sqrt(p["s_model"] ** 2 - p["sC"] ** 2 + p["s_cell_data"] ** 2)   # measured: model noise 0.65 s0 per cell
    sD = np.sqrt(max(1.0 - p["sC"] ** 2 - su ** 2, 0.0))
    common = rng.normal(0, sD) + rng.normal(0, p["sC"])
    if common_fixed is not None:
        common = common_fixed
    if p.get("kernel") == "emp":
        zn, kx, ky = emp_null()
        u = (su * rng.choice(zn, (p["M"],) + delta.shape)).min(axis=0)
        kern = lambda x: np.interp(x, kx, ky, left=0.0, right=0.0) / np.interp(0.0, kx, ky)   # noqa: E731
    else:
        u = rng.normal(0, su, (p["M"],) + delta.shape).min(axis=0)
        kern = phi
    z = delta + common + u
    out = {}

    def flatbox(c, h):
        lo, hi = c - h, c + h
        clip = np.clip(mu0_opt, lo, hi)
        return z + ((mu0_opt - clip) / p["w_mu"]) ** 2

    prior = phi((mu0_opt - mu0_c) / p["s_mu0"])
    zbest = z.min()
    cases = {"prod": (flatbox(mu0_c + p["off_old"], p["half_old"]), 3.0, None, 0.0),
             "box": (flatbox(mu0_c, 3 * p["s_mu0"]), 3.0, None, 0.0),
             "prior": (z, 3.0, prior, 0.0), "prior_k2": (z, 2.0, prior, 0.0), "prior_k4": (z, 4.0, prior, 0.0),
             "prior_eq": (z, 3.0, prior, None), "prior_shift": (z, 3.0, prior, zbest),
             "prior_sharp": (z, None, prior, "sharp"), "prior_dgauss": (z, None, prior, "dgauss")}
    for name, (zz, k, pri, mode) in cases.items():
        if mode is None:
            wt = (zz <= k).astype(float)
        elif mode == "sharp":
            wt = phi((zz - zz.min()) / 0.3)
        elif mode == "dgauss":                     # posterior_lit.py prior_dgauss: sd = null sd / sqrt2
            wt = phi((zz - zz.min()) / np.sqrt(0.5))
        else:
            sh = mode
            wt = np.where(zz <= sh + k, kern(zz - sh), 0.0)
        if pri is not None:
            wt = wt * pri
        tot = wt.sum()
        if tot <= 0:
            out[name] = None
            continue
        pa = wt.sum(axis=0) / tot
        m = float(np.sum(pa * AGES))
        sd = float(np.sqrt(np.sum(pa * (AGES - m) ** 2)))
        cdf = np.cumsum(pa)
        p16, p84 = float(np.interp(0.16, cdf, AGES)), float(np.interp(0.84, cdf, AGES))
        Wr = wt.sum(axis=1)
        n_eff = Wr.sum() ** 2 / np.sum(Wr ** 2)
        Ar = (wt * AGES).sum(axis=1)
        mc = np.nan
        if name in ("prior", "prod"):
            cnt = rng.multinomial(nr, np.full(nr, 1.0 / nr), size=200).astype(float)
            sw = cnt @ Wr
            ok = sw > 0
            mc = float(((cnt @ Ar)[ok] / sw[ok]).std())
        out[name] = (m, sd, p16, p84, n_eff, mc, float(pa[-10:].sum()))
    return out, p["t_true"]


def run(name, reps, seed, runs=None):
    p = dict(BASE, **SCEN[name])
    if runs:
        p["runs"] = runs
    rng = np.random.default_rng(seed)
    rec = []
    for i in range(reps):
        o, t = one(p, rng)
        for v, r in o.items():
            if r is None:
                rec.append(dict(scen=name, rep=i, variant=v, ok=False))
                continue
            m, sd, p16, p84, ne, mc, top = r
            rec.append(dict(scen=name, rep=i, variant=v, ok=True, mean=m, sd=sd, p16=p16, p84=p84, n_eff=ne, mc_sd=mc,
                            top1=top, err=m - t, in1=abs(m - t) <= sd, in2=abs(m - t) <= 2 * sd,
                            in1tot=float(abs(m - t) <= np.hypot(sd, mc)) if np.isfinite(mc) else np.nan,
                            in1684=(p16 <= t <= p84)))
    return pd.DataFrame(rec), p


def mc_check(reps, seed):
    """MC error check: same truth and common noise, new run draws each time -> scatter of the prior-variant mean vs
    the bootstrap-over-runs estimate."""
    p = dict(BASE, **SCEN["flatold_ctr"])
    rng = np.random.default_rng(seed)
    means, mcs = [], []
    for i in range(reps):
        o, _ = one(dict(p), rng, common_fixed=0.0)
        means.append(o["prior"][0])
        mcs.append(o["prior"][5])
    return float(np.std(means)), float(np.mean(mcs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=300)
    ap.add_argument("--scen", nargs="*", default=list(SCEN))
    ap.add_argument("--seed", type=int, default=777)
    a = ap.parse_args()
    t0 = time.time()
    allr = []
    lines = []
    for i, s in enumerate(a.scen):
        df, p = run(s, a.reps, a.seed + i)
        allr.append(df)
        for v in VARIANTS:
            d = df[(df.variant == v)]
            ok = d[d.ok]
            if ok.empty:
                continue
            lines.append(dict(scen=s, variant=v, reps=len(d), fail=int((~d.ok).sum()), bias=ok.err.mean(),
                              rmse=np.sqrt((ok.err ** 2).mean()), mean_sd=ok.sd.mean(),
                              ratio_rmse_sd=np.sqrt((ok.err ** 2).mean()) / ok.sd.mean(),
                              cov1=ok.in1.mean(), cov2=ok.in2.mean(), cov1684=ok.in1684.mean(),
                              cov1tot=ok.in1tot.mean() if ok.in1tot.notna().any() else np.nan,
                              n_eff=ok.n_eff.median(), mc_sd=ok.mc_sd.mean(), top1=ok.top1.mean(),
                              sd_of_mean=ok["mean"].std()))
        print(f"{s} done ({time.time() - t0:.0f} s)", flush=True)
    res = pd.DataFrame(lines)
    if "--mc" in os.environ.get("TOY_EXTRA", "--mc"):
        sdm, mcm = mc_check(200, a.seed + 99)
        mcline = f"MC check (flatold_ctr, truth and common noise fixed, 200 new run sets of 1000): sd of the prior-variant mean over run sets {sdm:.3f}; mean bootstrap-over-runs estimate {mcm:.3f}"
        print(mcline)
    else:
        mcline = ""
    pd.concat(allr).to_csv(f"{HERE}/toy_reps.csv.gz", index=False)
    res.to_csv(f"{HERE}/toy_results.csv", index=False)
    with open(f"{HERE}/toy_log.txt", "w") as fh:
        fh.write(json.dumps(dict(BASE=BASE, SCEN=SCEN, reps=a.reps, seed=a.seed)) + "\n")
        fh.write(res.to_string(index=False, float_format=lambda x: f"{x:.3f}") + "\n" + mcline + "\n")
    print(res.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
