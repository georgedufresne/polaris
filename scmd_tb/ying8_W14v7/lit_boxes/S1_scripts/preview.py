#!/usr/bin/env python3
"""S1 preview: posterior of every GC fit with the EXISTING grids under the new literature boxes / priors.
Adapted from audit/A3_scripts/distance_prior_test_v2.py (copy: S1_scripts/distance_prior_test_v2_copy.py); the same
frozen production code (posterior.weigh) and the same rows (below the run's age limit; KS <= null mean + 3 sd;
null-KDE weight; best cell per (run, age)).  Read-only on the fits.
Variants per fit:
  prod  : production box (must reproduce posterior_<variant>/posterior_summary.csv)
  box   : new literature box (implied mu0 = mu - 2.68 E within mu0 +- 3 sd; E68 within E68_c +- 3 sd) intersected with
          the existing grid
  prior : whole existing grid, weight = KDE density x N(mu - 2.68 E; mu0, sd) x N(E; E68_c, sd_E); best (run, age)
          cell by that product (same as the A3 v2 'gauss' variant, with both factors)
Reported: age mean +- sd (weighted (run, age) rows), runs with weight, mean mu/E/mu0, weight shares on the new box
edges (implied mu0 within 0.01 of a box edge; E68 within 0.001 of a box E edge > 0), on the existing grid edges that
cut into the new box (truncation), and at each run's age ceiling.
  F1_final additions: prior_noL / prior_all (prior centred on m_noL / m_all, the two distance ladders),
  prior_Ecol (sd(E68) (+) 0.02 colour term), prior_prodcell (production best cell per (run, age), then x prior).
    preview.py LABEL [LABEL ...]   -> stdout and S1_scripts/preview_<LABEL>.json"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import posterior as P          # noqa: E402

S = "/dartfs-hpc/scratch/f007058/scmd_tb"
Y8 = f"{S}/ying8_W14v7/fits"
OUT = f"{S}/ying8_W14v7/lit_boxes/S1_scripts"
R = 2.68
TL = f"{S}/tuc_final_mc/tuc_age_limits_d4mc.json"
FITS = {  # label: (cluster, dir, production posterior, age-limit json, production box (mu, E))  -- as in A3 v2
    "M15_DSEP4": ("M15", f"{S}/m15_final_mc_refined", "posterior_strict_yingbox", f"{S}/m15_final_mc/m15_age_limits_d4mc.json", ((15.3, 15.6), (0.08, 0.12))),
    "M15_W": ("M15", f"{S}/m15_final_W14v7_1000_refined", "posterior_strict_yingbox", f"{S}/m15_final_W14v7_1000/m15_age_limits.json", ((15.3, 15.6), (0.08, 0.12))),
    "M15_yingiso": ("M15", f"{S}/m15_final_yingiso_refined", "posterior_strict", "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json", ((15.3, 15.6), (0.0, 0.12))),
    "47Tuc_DSEP4": ("47Tuc", f"{S}/tuc_final_mc_refined", "posterior_strict_D17", TL, ((13.15, 13.45), (0.0, 0.05))),
    "47Tuc_W": ("47Tuc", f"{S}/tuc_final_W14v7_refined", "posterior_strict_D17", f"{S}/tuc_final_W14v7/tuc_age_limits_W14v7.json", ((13.15, 13.45), (0.0, 0.05))),
    "M30_W": ("M30", f"{Y8}/M30_refined", "posterior_strict", f"{Y8}/M30/age_limits.json", ((14.6, 14.9), (0.0, 0.10))),
    "M55_W": ("M55", f"{Y8}/M55_refined", "posterior_strict", f"{Y8}/M55/age_limits.json", ((13.8, 14.1), (0.08, 0.15))),
    "NGC4147_W": ("NGC4147", f"{Y8}/NGC4147_refined", "posterior_strict", f"{Y8}/NGC4147/age_limits.json", ((16.2, 16.5), (0.0, 0.03))),
    "NGC4147_yingiso": ("NGC4147", f"{Y8}/NGC4147_yingiso_refined", "posterior_strict", f"{Y8}/NGC4147_yingiso/age_limits.json", ((16.2, 16.5), (0.0, 0.03))),
    "NGC5053_W": ("NGC5053", f"{Y8}/NGC5053_refined", "posterior_strict", f"{Y8}/NGC5053/age_limits.json", ((16.1, 16.4), (0.0, 0.03))),
    "NGC5466_W": ("NGC5466", f"{Y8}/NGC5466_refined", "posterior_strict", f"{Y8}/NGC5466/age_limits.json", ((15.95, 16.25), (0.0, 0.03))),
    "NGC6362_W": ("NGC6362", f"{Y8}/NGC6362_refined", "posterior_strict", f"{Y8}/NGC6362/age_limits.json", ((14.4, 14.8), (0.05, 0.10))),
}
CORE = json.load(open(f"{OUT}/boxes_core.json"))


def stats(w, b, grid, lim_age):
    if w is None or w.empty:
        return None
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum()
    a, mu, e = w.age_gyr.values, w.distance_modulus.values, w.extinction_ebv.values
    m0 = mu - R * e
    m = float(np.sum(p * a))
    (gm0, gm1), (ge0, ge1) = grid
    (bm0, bm1), (be0, be1) = b["box_mu0"], b["box_E68"]
    # grid edges that cut into the new box (the box extends beyond them)
    mu_lo_box, mu_hi_box = bm0 + R * be0, bm1 + R * be1
    trunc = {"mu_bottom": (np.abs(mu - gm0) < 0.005) & (mu_lo_box < gm0 - 0.005),
             "mu_top": (np.abs(mu - gm1) < 0.005) & (mu_hi_box > gm1 + 0.005),
             "E_bottom": (np.abs(e - ge0) < 0.0005) & (be0 < ge0 - 0.0005),
             "E_top": (np.abs(e - ge1) < 0.0005) & (be1 > ge1 + 0.0005)}
    gridedge = {"mu_bottom": np.abs(mu - gm0) < 0.005, "mu_top": np.abs(mu - gm1) < 0.005,
                "E_bottom": np.abs(e - ge0) < 0.0005, "E_top": np.abs(e - ge1) < 0.0005}
    boxedge = {"mu0_low": m0 - bm0 < 0.01, "mu0_high": bm1 - m0 < 0.01,
               "E_low": (e - be0 < 0.001) & (be0 > 0), "E_high": be1 - e < 0.001}
    ceil = a >= w.simulation_id.map(lim_age).values - 0.1 - 1e-6
    anyt = np.zeros(len(p), bool)
    for v in trunc.values():
        anyt |= v
    return dict(age=m, sd=float(np.sqrt(np.sum(p * (a - m) ** 2))), rows=int(len(w)), runs=int(w.simulation_id.nunique()),
                mu=float(np.sum(p * mu)), E=float(np.sum(p * e)), mu0=float(np.sum(p * m0)),
                min_ks=float(w.ks_statistic.min()),
                grid_edge={k: float(p[v].sum()) for k, v in gridedge.items()},
                truncating_edge={k: float(p[v].sum()) for k, v in trunc.items()}, truncating_any=float(p[anyt].sum()),
                box_edge={k: float(p[v].sum()) for k, v in boxedge.items()}, age_ceiling=float(p[ceil].sum()))


def fmt(t, s):
    if s is None:
        return f"   {t:6s}: no cell passes"
    return (f"   {t:6s}: age {s['age']:6.2f} +- {s['sd']:4.2f} ({s['rows']:5d} rows, {s['runs']:4d} runs) mu {s['mu']:.3f} "
            f"E {s['E']:.4f} mu0 {s['mu0']:.3f}; minKS {s['min_ks']:.4f}; trunc-edges {s['truncating_any']:.3f} "
            f"{ {k: round(v, 3) for k, v in s['truncating_edge'].items() if v > 0} }; grid-edges "
            f"{ {k: round(v, 3) for k, v in s['grid_edge'].items() if v > 0} }; box-edges "
            f"{ {k: round(v, 3) for k, v in s['box_edge'].items() if v > 0} }; age-ceiling {s['age_ceiling']:.3f}")


for label in sys.argv[1:]:
    cl, d, post, limf, ((m0, m1), (e0, e1)) = FITS[label]
    b = CORE[cl]
    fit = CORE["fits"][label]
    grid = (tuple(fit["grid_mu606"]), tuple(fit["grid_E68"]))
    rows = pd.read_csv(f"{d}/combined_2d_ks_results.csv",
                       usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    lim_age = {int(k): v for k, v in json.load(open(limf)).items()}
    n0 = len(rows)
    rows = rows[rows.age_gyr < rows.simulation_id.map(lim_age) - 1e-6]
    boot = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
    lim = boot.mean() + 3 * boot.std()
    summ = pd.read_csv(f"{d}/{post}/posterior_summary.csv").set_index("parameter")
    res = dict(label=label, cluster=cl, dir=d, production_variant=post, null_mean=float(boot.mean()),
               null_sd=float(boot.std()), cut=float(lim),
               production_file=dict(age=float(summ.loc["age", "mean"]), sd=float(summ.loc["age", "std"]),
                                    runs=int(summ.loc["age", "runs"]), rows=int(summ.loc["age", "rows"])))
    print(f"== {label}: {d.split('scmd_tb/')[1]}; rows {n0} -> {len(rows)} below age limits; cut {lim:.4f}; "
          f"production file {post}: {res['production_file']}")
    inprod = ((rows.distance_modulus >= m0 - 1e-6) & (rows.distance_modulus <= m1 + 1e-6)
              & (rows.extinction_ebv >= e0 - 1e-6) & (rows.extinction_ebv <= e1 + 1e-6))
    res["prod"] = stats(P.weigh(rows[inprod], boot, lim), b, grid, lim_age)
    pf = res["production_file"]
    ok = (res["prod"] is not None and abs(res["prod"]["age"] - pf["age"]) < 0.005 and abs(res["prod"]["sd"] - pf["sd"]) < 0.005
          and res["prod"]["runs"] == pf["runs"] and res["prod"]["rows"] == pf["rows"])
    res["reproduces_production"] = bool(ok)
    print(fmt("prod", res["prod"]), "| REPRODUCES" if ok else "| DOES NOT REPRODUCE")
    mu0c = rows.distance_modulus - R * rows.extinction_ebv
    (bm0, bm1), (be0, be1) = b["box_mu0"], b["box_E68"]
    inbox = (mu0c >= bm0) & (mu0c <= bm1) & (rows.extinction_ebv >= be0 - 1e-6) & (rows.extinction_ebv <= be1 + 1e-6)
    res["box"] = stats(P.weigh(rows[inbox], boot, lim), b, grid, lim_age)
    print(fmt("box", res["box"]))
    dfall = rows[rows.ks_statistic <= lim].copy()
    dfall["dens"] = gaussian_kde(boot, bw_method="scott")(dfall.ks_statistic.values)

    def gprior(d, mu0, smu, e68, se68):
        return (np.exp(-0.5 * (((d.distance_modulus - R * d.extinction_ebv) - mu0) / smu) ** 2)
                * np.exp(-0.5 * ((d.extinction_ebv - e68) / se68) ** 2))

    def prior_variant(mu0, smu, e68, se68):
        df = dfall.copy()
        df["prod"] = df.dens * gprior(df, mu0, smu, e68, se68)
        df = df.loc[df.groupby(["simulation_id", "age_gyr"])["prod"].idxmax()]
        df["P_KS_normalized"] = df["prod"] / df["prod"].sum()
        return stats(df, b, grid, lim_age)

    res["prior"] = prior_variant(b["mu0"], b["mu0_sd"], b["E68"], b["E68_sd"])
    print(fmt("prior", res["prior"]))
    # F1_final (CRITIC fix 2): bracket the prior with the two distance ladders (centre m_noL = without Lengen+2026,
    # m_all = with it at full weight), same sd; this is a common, correlated systematic for all clusters.
    res["prior_centres"] = dict(adopted=b["mu0"], m_noL=b["m_noL"], m_all=b["m_all"], sd=b["mu0_sd"])
    res["prior_noL"] = prior_variant(b["m_noL"], b["mu0_sd"], b["E68"], b["E68_sd"])
    print(fmt("pr_noL", res["prior_noL"]))
    res["prior_all"] = prior_variant(b["m_all"], b["mu0_sd"], b["E68"], b["E68_sd"])
    print(fmt("pr_all", res["prior_all"]))
    # F1_final (CRITIC optional): extra 0.02 isochrone-colour term on the E68 prior (E68 also absorbs colour zero points)
    res["prior_Ecol"] = prior_variant(b["mu0"], b["mu0_sd"], b["E68"], float(np.hypot(b["E68_sd"], 0.02)))
    print(fmt("pr_Ecl", res["prior_Ecol"]))
    # F1_final (CRITIC optional): production cell choice (P.weigh on the whole grid), then multiply by the prior
    wp = P.weigh(rows, boot, lim)
    if wp is not None and not wp.empty:
        wp = wp.copy()
        wp["P_KS_normalized"] = wp.P_KS_normalized * gprior(wp, b["mu0"], b["mu0_sd"], b["E68"], b["E68_sd"])
        res["prior_prodcell"] = stats(wp, b, grid, lim_age)
    else:
        res["prior_prodcell"] = None
    print(fmt("pr_pcl", res["prior_prodcell"]))
    json.dump(res, open(f"{OUT}/preview_{label}.json", "w"), indent=1)
