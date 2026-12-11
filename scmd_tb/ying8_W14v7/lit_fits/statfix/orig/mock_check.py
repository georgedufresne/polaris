#!/usr/bin/env python3
"""Pass/fail verdict of a finished injection-recovery mock against its truth.json and the criteria of STATS.md sect. 4.3.
    mock_check.py MOCK_REFINED_DIR      (e.g. lit_fits/mock/A_refined)  -> prints the verdict, writes
                                        MOCK_REFINED_DIR/mock_check.json
Reads MOCK_REFINED_DIR/posterior_lit/summary.json (runs posterior_lit.py MOCK_REFINED_DIR NGC4147_W first if it is
missing), MOCK_REFINED_DIR/bootstrap_2d_ks_results.csv, combined_2d_ks_results.csv and <mock dir>/truth.json."""
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

L = os.path.dirname(os.path.abspath(__file__))
PY = "/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python"
PROD_NULL = (0.015375482129958758, 0.0053479739578536885)      # fits/NGC4147_refined/bootstrap_2d_ks_results.csv (ddof 0)
MU0_SD, E_SD = 0.075, 0.0118                                    # NGC 4147 prior sds (BOXES.json, rounded)


def main():
    V = os.path.abspath(sys.argv[1].rstrip("/"))
    D = V[:-len("_refined")] if V.endswith("_refined") else V
    truth = json.load(open(f"{D}/truth.json"))
    sj = f"{V}/posterior_lit/summary.json"
    if not os.path.exists(sj):
        subprocess.run([PY, f"{L}/posterior_lit.py", V, "NGC4147_W"], check=False)
    s = json.load(open(sj))
    v = s["variants"]
    t = truth["truth_age"]
    boot = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv").ks_statistic.values
    m0, s0 = boot.mean(), boot.std()
    tab = pd.read_csv(f"{V}/combined_2d_ks_results.csv",
                      usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    tr = tab[(tab.simulation_id == truth["truth_run"]) & ((tab.age_gyr - t).abs() < 1e-6)]
    tcell = tr[((tr.distance_modulus - truth["mu"]).abs() < 5e-4) & ((tr.extinction_ebv - truth["E"]).abs() < 5e-4)]
    p = v.get("prior")
    out = dict(mock=truth["mock"], refined_dir=V, truth=truth, null=dict(mean=float(m0), sd=float(s0), n=int(len(boot))))
    C = {}
    if p is None:
        out["verdict"] = "FAIL"
        out["reason"] = "the primary (prior) variant has no passing cell"
    else:
        err = p["age_mean"] - t
        tot = float(np.hypot(p["age_sd"], p["mc_sd_mean"]))
        C["C1_coverage"] = dict(value=abs(err), limit=tot, ok=bool(abs(err) <= tot))
        C["C2_accuracy"] = dict(value=abs(err), limit=0.5 * p["age_sd"], ok=bool(abs(err) <= 0.5 * p["age_sd"]))
        dmu, dE = p["mu0_mean"] - truth["implied_mu0"], p["E_mean"] - truth["E"]
        C["C3_distance_reddening"] = dict(dmu0=dmu, dE=dE, limits=[MU0_SD, E_SD],
                                          ok=bool(abs(dmu) <= MU0_SD and abs(dE) <= E_SD))
        kmin = float(tr.ks_statistic.min()) if len(tr) else np.inf
        C["C4_truth_accepted"] = dict(truth_run_min_ks_at_t=kmin, z=float((kmin - m0) / s0), limit=float(m0 + 3 * s0),
                                      truth_cell_ks=float(tcell.ks_statistic.min()) if len(tcell) else None,
                                      ok=bool(kmin <= m0 + 3 * s0))
        C["C5_null"] = dict(mean=float(m0), sd=float(s0), production=list(PROD_NULL),
                            rel=[float(m0 / PROD_NULL[0] - 1), float(s0 / PROD_NULL[1] - 1)],
                            ok=bool(abs(m0 / PROD_NULL[0] - 1) <= 0.10 and abs(s0 / PROD_NULL[1] - 1) <= 0.10))
        zb = (tab.ks_statistic.min() - m0) / s0
        C["C6_best_cell"] = dict(z=float(zb), ok=bool(-4 <= zb <= 1))
        C["C7_monte_carlo"] = dict(n_eff=p["n_eff"], mc_sd=p["mc_sd_mean"], sd=p["age_sd"],
                                   ok=bool(p["n_eff"] >= 10 and p["mc_sd_mean"] <= 0.3 * p["age_sd"]))
        others = all(C[k]["ok"] for k in C if k != "C2_accuracy")
        if others and C["C2_accuracy"]["ok"]:
            verdict = "PASS"
        elif others and abs(err) <= p["age_sd"]:
            verdict = "BIASED"
        else:
            verdict = "FAIL"
        out.update(verdict=verdict, criteria=C, primary=dict(age=p["age_mean"], sd=p["age_sd"], mc=p["mc_sd_mean"],
                                                               error=err, error_in_sd=err / p["age_sd"],
                                                               in_p16_p84=bool(p["age_p16"] <= t <= p["age_p84"])))
    info = {}
    for k, x in v.items():
        if x:
            info[k] = dict(age=x["age_mean"], sd=x["age_sd"], error=x["age_mean"] - t, median=x["age_median"],
                           p16=x["age_p16"], p84=x["age_p84"], n_eff=x["n_eff"], mu0=x["mu0_mean"], E=x["E_mean"])
    out["variants"] = info
    prof = pd.read_csv(f"{V}/posterior_lit/ks_profile.csv")
    out["ks_profile_at_truth"] = prof[(prof.age_gyr - t).abs() < 1e-6].to_dict("records")
    json.dump(out, open(f"{V}/mock_check.json", "w"), indent=1, default=float)
    print(f"mock {truth['mock']} (truth run {truth['truth_run']}, {t} Gyr, mu {truth['mu']}, E {truth['E']}): "
          f"VERDICT {out['verdict']}")
    for k, c in C.items():
        print(f"  {k:22s} {'ok' if c['ok'] else 'FAILED'}  " + ", ".join(f"{a}={b:.4g}" if isinstance(b, float) else f"{a}={b}"
                                                                    for a, b in c.items() if a != "ok"))
    for k, x in info.items():
        print(f"  {k:15s} {x['age']:6.2f} +- {x['sd']:4.2f}  error {x['error']:+.2f}  mu0 {x['mu0']:.3f}  E {x['E']:.4f}")
    print(f"  -> {V}/mock_check.json")


if __name__ == "__main__":
    main()
