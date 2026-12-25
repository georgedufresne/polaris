#!/usr/bin/env python3
"""Test 5 (2026-12-25; user: "try your hardest"): relative ages across Ying's clusters as a constraint, posterior-only.
Relative ages are much better measured than absolute ones (same data set, differential turnoff measurements), so a
cluster's age can borrow strength from the others: t_i = A + d_i + e_i, e_i ~ N(0, s_i), flat prior on the common age A
(8-18 Gyr). The posterior of cluster k given all the others:
    p(t_k | all) ~ p_k(t_k) Int dA N(t_k - A - d_k; s_k) Prod_{j != k} Int dt_j p_j(t_j) N(t_j - A - d_j; s_j),
where p_i is cluster i's own strict posterior (production rule, from its stored refined cells and null; flat in age on
the fit's grid). Relative ages d_i (lit_boxes/lit_ages.csv):
  VandenBerg et al. 2013 (ApJ 775, 134; improved Delta V(TO-HB), Victoria-Regina; +-0.25 Gyr internal): M30 13.00,
    M55 13.00, NGC 4147 12.25, NGC 5053 12.25, NGC 5466 12.50, NGC 6362 12.50, M15 12.75, 47 Tuc 11.75; used with
    s = 0.40 Gyr (0.25 internal + abundance-scale terms).
  Marin-Franch et al. 2009 (ApJ 694, 1498; relative MSTO, D07 ZW scale) normalised ages x 12.8 Gyr: M30 1.01, M55 1.01,
    NGC 4147 0.93, NGC 5053 0.95, NGC 5466 1.03, NGC 6362 1.06, M15 1.00, 47 Tuc 0.96; s = 0.05 x 12.8 = 0.64 Gyr.
Only differences d_i - d_j matter (A absorbs the zero point). Each model family is combined on its own (one fit per
cluster, same isochrone source); a family mixing emulator versions is labelled as such.
    coeval.py FAMILY_NAME FIT [FIT ...]   -> coeval_<FAMILY_NAME>.txt next to this script"""
import os, sys
import numpy as np, pandas as pd
LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"; sys.path.insert(0, LF)
import posterior_lit as PL  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__))
C = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
V13 = {"M30": 13.00, "M55": 13.00, "NGC4147": 12.25, "NGC5053": 12.25, "NGC5466": 12.50, "NGC6362": 12.50, "M15": 12.75, "47Tuc": 11.75}
MF09 = {"M30": 1.01, "M55": 1.01, "NGC4147": 0.93, "NGC5053": 0.95, "NGC5466": 1.03, "NGC6362": 1.06, "M15": 1.00, "47Tuc": 0.96}
REL = {"VandenBerg+13 (s 0.40)": ({k: v for k, v in V13.items()}, 0.40),
       "Marin-Franch+09 ZW (s 0.64)": ({k: 12.8 * v for k, v in MF09.items()}, 0.64)}
T = np.round(np.arange(8.0, 18.001, 0.05), 3)


def cluster(fit):
    return PL.SPEC.get(fit, {}).get("cluster", fit.split("_")[0].replace("M55A", "M55"))


def own(fit, bounded):
    V = f"{LF}/fits/{fit}_refined"
    x = pd.read_csv(f"{V}/combined_2d_ks_results.csv", usecols=C)
    null = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv").ks_statistic.values
    if bounded:
        pr = PL.prior_of(cluster(fit)); mu0 = x.distance_modulus - PL.R * x.extinction_ebv
        x = x[(x.extinction_ebv >= max(0.0, pr["E68"] - 3 * pr["E68_sd"]) - 1e-9)
              & mu0.between(pr["mu0"] - 3 * pr["mu0_sd"] - 1e-9, pr["mu0"] + 3 * pr["mu0_sd"] + 1e-9)]
    w = PL.variant(x, PL.Kernel(null), null.mean(), null.std(), None, mode="flat")
    p = np.zeros(len(T))
    if len(w):
        idx = np.clip(np.searchsorted(T, np.round(w.age_gyr.values, 3) - 1e-6), 0, len(T) - 1)
        np.add.at(p, idx, w.P_KS_normalized.values)
    return p / p.sum() if p.sum() > 0 else p


def stats(p):
    if p.sum() <= 0:
        return "no weight"
    p = p / p.sum(); a = np.sum(p * T); sd = np.sqrt(np.sum(p * (T - a) ** 2)); c = np.cumsum(p)
    q = [T[min(np.searchsorted(c, v), len(T) - 1)] for v in (0.16, 0.5, 0.84)]
    return f"{a:5.2f} +- {sd:4.2f} (median {q[1]:5.2f}, 16-84% {q[0]:5.2f}-{q[2]:5.2f}), >= 14.5 Gyr {p[T >= 14.5 - 1e-9].sum():4.0%}"


def combine(ps, d, s):
    """ps: {cluster: p on T}; returns ({cluster: conditional p on T}, p(A))."""
    A = T
    G = lambda cl: np.exp(-0.5 * ((T[:, None] - A[None, :] - (d[cl] - np.mean(list(d.values())))) / s) ** 2)   # [t, A]
    like = {cl: ps[cl] @ G(cl) for cl in ps}                     # Int dt p(t) N(t - A - d)  -> function of A
    tot = np.prod(np.vstack(list(like.values())), axis=0)
    pa = tot / tot.sum() if tot.sum() > 0 else tot
    cond = {}
    for cl in ps:
        rest = np.prod(np.vstack([like[c] for c in ps if c != cl]), axis=0) if len(ps) > 1 else np.ones(len(A))
        q = ps[cl] * (G(cl) @ rest)
        cond[cl] = q / q.sum() if q.sum() > 0 else q
    return cond, pa


def main(name, fits):
    out = [f"family {name}: " + ", ".join(f"{cluster(f)} = {f}" for f in fits)]
    for blab, bnd in (("no bounds", False), ("literature distance/reddening bounds", True)):
        ps = {cluster(f): own(f, bnd) for f in fits}
        out.append(f"== {blab}")
        for cl, p in ps.items():
            out.append(f"   own        {cl:8s} {stats(p)}")
        for rlab, (d, s) in REL.items():
            dd = {cl: d[cl] for cl in ps}
            cond, pa = combine(ps, dd, s)
            out.append(f"   -- with relative ages {rlab}: common age A {stats(pa)}")
            for cl, p in cond.items():
                out.append(f"   coeval     {cl:8s} {stats(p)}   (relative age {dd[cl] - np.mean(list(dd.values())):+.2f})")
    txt = "\n".join(out); open(f"{HERE}/coeval_{name}.txt", "w").write(txt + "\n"); print(txt + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
