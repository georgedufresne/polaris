#!/usr/bin/env python3
"""Result of a second-set injection-recovery mock (lit_fits/mock2/<NAME>; STATS.md sect. 4.6) against its truth.json.
    mock2_check.py MOCK_REFINED_DIR      (e.g. lit_fits/mock2/WC_refined) -> prints, writes MOCK_REFINED_DIR/mock2_check.json
                                         and lit_fits/mock2/variant_decision2.json (known-answer mocks checked so far)
Reads <mock dir>/truth.json and MOCK_REFINED_DIR/posterior_lit/summary.json (runs posterior_lit.py MOCK_REFINED_DIR
<prior_fit> --var <fit_var> first if it is missing or older than posterior_lit.py).
For every variant: age error vs the truth (variant mean - truth age) with the MC sd of the mean and the paired MC sd of
(variant - primary) (posterior_lit.py's shared run resamples); the posterior's weighted implied mu0 and E vs the truth.
known-answer (W truth, W fit): the STATS.md sect. 4.3 criteria by mock_check.py itself (its main(), with its NGC 4147
constants, which apply: all known-answer mocks are NGC 4147 W; its mock/variant_decision.json update is switched off so
mock/ is never written) -> MOCK_REFINED_DIR/mock_check.json, whose verdict and criteria are copied here.
cross-model (truth model != fit model): no pass/fail. The offset (fit-model age - truth age) of the primary and of every
variant is reported as a MODEL-FAMILY offset: what the fit model reads for a cluster that looks like the truth model at the
truth age; plus the fit model's best KS in the mock fit vs its own null, the truth set number's best KS per age, and the
weight on the age grid edges (WM: the truth age 16.4 is above Ying's grid top 16.0, so the offset is bounded below by
-0.4 Gyr from the grid alone)."""
import glob
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

L = os.path.dirname(os.path.abspath(__file__))
PY = "/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python"


def fresh(f):
    return os.path.exists(f) and os.path.getmtime(f) >= os.path.getmtime(f"{L}/posterior_lit.py")


def summary(V, truth):
    sj = f"{V}/posterior_lit/summary.json"
    if not fresh(sj):
        r = subprocess.run([PY, f"{L}/posterior_lit.py", V, truth["prior_fit"], "--var", truth["fit_var"]],
                           capture_output=True, text=True)
        if r.returncode:
            print(f"posterior_lit FAILED:\n{r.stderr[-1500:]}")
    s = json.load(open(sj))
    assert s["fit"] == truth["prior_fit"], (s["fit"], truth["prior_fit"])
    return s


def known_answer(V):
    """mock_check.py's verdict (STATS 4.3), without its write to mock/variant_decision.json."""
    sys.path.insert(0, L)
    import mock_check as MC
    MC.combine = lambda: None
    argv = sys.argv
    sys.argv = [f"{L}/mock_check.py", V]
    try:
        MC.main()
    finally:
        sys.argv = argv
    return json.load(open(f"{V}/mock_check.json"))


def main():
    V = os.path.abspath(sys.argv[1].rstrip("/"))
    D = V[:-len("_refined")] if V.endswith("_refined") else V
    truth = json.load(open(f"{D}/truth.json"))
    t, mu0t, Et = truth["truth_age"], truth["implied_mu0"], truth["E"]
    s = summary(V, truth)
    v = s["variants"]
    p = v.get("prior")
    out = dict(name=truth["name"], kind=truth["kind"], cluster=truth["cluster"], truth_model=truth["truth_model"],
               fit_model=truth["fit_model"], truth=truth, refined_dir=V, summary=f"{V}/posterior_lit/summary.json",
               null=s["null"], best_ks=s["best_ks"], best_z=s["best_z"], best_cell=s.get("best_cell"),
               grid_top_age=s["grid_top_age"], prior=s["prior"])
    var = {}
    for k, x in v.items():
        if not x:
            continue
        var[k] = dict(age=x["age_mean"], sd=x["age_sd"], error=x["age_mean"] - t, mc_sd_mean=x["mc_sd_mean"],
                      diff_vs_prior=x.get("diff_vs_prior"), mc_sd_diff_vs_prior=x.get("mc_sd_diff_vs_prior"),
                      median=x["age_median"], p16=x["age_p16"], p84=x["age_p84"], n_eff=x["n_eff"],
                      truth_in_p16_p84=bool(x["age_p16"] <= t <= x["age_p84"]),
                      mu0=x["mu0_mean"], dmu0=x["mu0_mean"] - mu0t, dmu0_in_prior_sd=(x["mu0_mean"] - mu0t) / s["prior"]["mu0_sd"],
                      E=x["E_mean"], dE=x["E_mean"] - Et, top1gyr=x.get("top1gyr"), age_ceiling=x.get("age_ceiling"),
                      edges=x.get("edges"))
        if p is not None and k != "prior" and x.get("mc_sd_diff_vs_prior"):
            var[k]["better_than_prior"] = bool(abs(p["age_mean"] - t) - abs(x["age_mean"] - t)
                                               > 2 * x["mc_sd_diff_vs_prior"])
    out["variants"] = var
    out["primary"] = var.get("prior")
    if truth["kind"] == "known-answer":
        mc = known_answer(V)
        out.update(verdict=mc.get("verdict"), criteria=mc.get("criteria"), mock_check=f"{V}/mock_check.json",
                   prior_pull_and_missing_run=mc.get("prior_pull_and_missing_run"), landscape=mc.get("landscape"))
    else:
        tab = pd.read_csv(f"{V}/combined_2d_ks_results.csv",
                          usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
        m0, s0 = s["null"]["mean"], s["null"]["sd"]
        tr = tab[tab.simulation_id == truth["truth_run"]].groupby("age_gyr").ks_statistic.min()
        out.update(verdict="MODEL-FAMILY OFFSET (no pass/fail)",
                   model_family_offset=dict(primary=None if p is None else p["age_mean"] - t,
                                            primary_mc_sd=None if p is None else p["mc_sd_mean"],
                                            primary_sd=None if p is None else p["age_sd"],
                                            dgauss=var.get("prior_dgauss", {}).get("error"),
                                            prod=var.get("prod", {}).get("error"),
                                            meaning=f"{truth['fit_model']} age - {truth['truth_model']} truth age"),
                   fit_quality=dict(best_ks=s["best_ks"], best_z=s["best_z"],
                                    passing_pairs_k3=int((tab.groupby(["simulation_id", "age_gyr"]).ks_statistic.min()
                                                          <= m0 + 3 * s0).sum())),
                   truth_set_best_ks_by_age={f"{a:g}": dict(ks=float(k), z=float((k - m0) / s0)) for a, k in tr.items()})
        if t > s["grid_top_age"] + 1e-9:
            out["note"] = (f"truth age {t} above the fit model's age grid top {s['grid_top_age']}: the offset is <= "
                           f"{s['grid_top_age'] - t:+.1f} Gyr by construction for any estimator")
    json.dump(out, open(f"{V}/mock2_check.json", "w"), indent=1, default=float)

    print(f"mock2 {truth['name']} ({truth['kind']}, {truth['cluster']}; truth {truth['truth_model']} run "
          f"{truth['truth_run']} {t} Gyr, mu {truth['mu']} E {Et} mu0 {mu0t}; fit {truth['fit_model']}, prior "
          f"{truth['prior_fit']}): {out['verdict']}")
    print(f"  null {s['null']['mean']:.5f} +- {s['null']['sd']:.5f}; best KS {s['best_ks']:.5f} (z {s['best_z']:+.2f})")
    if truth["kind"] == "known-answer" and out.get("criteria"):
        for k, c in out["criteria"].items():
            flag = "info" if c.get("informational") else ("ok" if c["ok"] else "FAILED")
            print(f"  {k:28s} {flag}")
    for k, x in var.items():
        dd = (f"  d vs prior {x['diff_vs_prior']:+.3f} (paired MC {x['mc_sd_diff_vs_prior']:.3f})"
              if x.get("mc_sd_diff_vs_prior") else "")
        bt = "  BETTER than prior" if x.get("better_than_prior") else ""
        lab = "offset" if truth["kind"] == "cross-model" else "error"
        print(f"  {k:15s} {x['age']:6.2f} +- {x['sd']:4.2f}  {lab} {x['error']:+.2f} (MC {x['mc_sd_mean']:.3f}){dd}  "
              f"mu0 {x['mu0']:.3f} ({x['dmu0']:+.3f})  E {x['E']:.4f} ({x['dE']:+.4f}){bt}")
    if out.get("note"):
        print("  " + out["note"])
    print(f"  -> {V}/mock2_check.json")
    combine()


def combine():
    fs = sorted(glob.glob(f"{L}/mock2/*_refined/mock2_check.json"))
    ms = [json.load(open(f)) for f in fs]
    ka = [m for m in ms if m["kind"] == "known-answer"]
    res = dict(known_answer=[m["name"] for m in ka], verdicts=[m.get("verdict") for m in ka],
               primary_errors=[(m.get("primary") or {}).get("error") for m in ka],
               cross_model={m["name"]: (m.get("model_family_offset") or {}) for m in ms if m["kind"] == "cross-model"})
    if ka:
        names = sorted(set.intersection(*[set(m["variants"]) for m in ka]))
        res["variants"] = {k: dict(errors=[m["variants"][k]["error"] for m in ka],
                                   better_in=[m["variants"][k].get("better_than_prior") for m in ka],
                                   better_in_all=bool(all(m["variants"][k].get("better_than_prior") is True for m in ka)))
                           for k in names}
    res["note"] = ("known-answer mocks WC/WD/WE/WF share most runs (one 150-run NGC 4147 sample) and the CRN seed: "
                   "correlated. Cross-model offsets are model-family offsets, not estimator errors.")
    json.dump(res, open(f"{L}/mock2/variant_decision2.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
