#!/usr/bin/env python3
"""Verdict of a finished injection-recovery mock against its truth.json (criteria of STATS.md sect. 4.3, revised by
STATFIX after STATCHECK R3-R5).
    mock_check.py MOCK_REFINED_DIR      (e.g. lit_fits/mock/A_refined)  -> prints the verdict, writes
                                        MOCK_REFINED_DIR/mock_check.json and (when >= 2 mocks are checked)
                                        lit_fits/mock/variant_decision.json
Reads MOCK_REFINED_DIR/posterior_lit/summary.json (runs posterior_lit.py MOCK_REFINED_DIR NGC4147_W first if it is
missing or older than posterior_lit.py), MOCK_REFINED_DIR/bootstrap_2d_ks_results.csv, combined_2d_ks_results.csv and
<mock dir>/truth.json.

Verdict criteria (C2-C7 decide; C1 is informational):
  C2 accuracy   |err| <= 2 tol, tol = sqrt(MC^2 + 0.15^2) (0.15 Gyr = the toy's conditional error sd for a truth at the
                prior centre, STATS 3.4); BIASED if 2 tol < |err| <= 4 tol (and C3-C7 pass); FAIL beyond.
  C3 distance   the DATA alone (no-prior variants prod = strict rule on the whole grid, and oldbox) recover implied mu0
                within 0.075 and E within 0.0118 (the prior-variant C3 is vacuous: the prior is centred on the truth)
  C4-C7         truth accepted at k = 3, null within 10 % of production, best z in [-4, 1], n_eff >= 10 and MC <= 0.3 sd
Variant decision (per mock; combined over mocks in mock/variant_decision.json): a variant is BETTER than the primary
only if |err_prior| - |err_v| > 2 x the paired MC sd of (v - prior) (posterior_lit.py's mc_sd_diff_vs_prior); it should be
considered for the primary only if better in EVERY mock. Mocks A and B share 148 of 150 runs and the CRN seed: they are
correlated, not two independent confirmations.
Extensions (STATCHECK R4; posterior_lit.py runs into MOCK_REFINED_DIR/posterior_lit_tests/<tag>, no new sCMDs):
prior centre shifted by +-1 sd in implied mu0 and in E68 (the prior's pull when prior and truth disagree), and the truth
run removed (no exact run in the sample, as for real data).
Landscape (STATCHECK R5, informational): best z, passing (run, age) counts at k = 2/3/4, z-band weight shares and band
ages, the k2-k4 spread, next to the real NGC 4147 W fit (the lit_fits refit when it has finished, else the production
grid). A mock with W as the truth has no model misfit, so it cannot reproduce the real marginal-cell plateau: the mocks
test the estimator under a correct model; they do NOT decide the cut k."""
import glob
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

L = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, L)
import posterior_lit as PL                                       # noqa: E402

PY = "/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python"
PROD_NULL = (0.015375482129958758, 0.0053479739578536885)      # fits/NGC4147_refined/bootstrap_2d_ks_results.csv (ddof 0)
MU0_SD, E_SD = 0.075, 0.0118                                    # NGC 4147 prior sds (BOXES.json, rounded)
TOY_SD = 0.15                                                   # toy conditional error sd, truth at the prior centre
E8 = os.path.dirname(L)
REAL = [(f"{L}/fits/NGC4147_W_refined", "lit_fits refit (new grid)", f"{L}/fits/NGC4147_W_refined/age_limits.json"),
        (f"{E8}/fits/NGC4147_refined", "production grid", f"{E8}/fits/NGC4147/age_limits.json")]
# estimator-rule alternatives that could replace the primary (not the ladder ends, not the no-prior variants)
RULE_ALTS = ("prior_k2", "prior_k4", "prior_eq", "prior_shift", "prior_dgauss", "prior_sum", "prior_prodcell")
TESTS = {"mu0_plus1sd": "1,0", "mu0_minus1sd": "-1,0", "E_plus1sd": "0,1", "E_minus1sd": "0,-1"}


def fresh(f):
    return os.path.exists(f) and os.path.getmtime(f) >= os.path.getmtime(f"{L}/posterior_lit.py")


def post(V, out, extra=()):
    sj = f"{out}/summary.json"
    if not fresh(sj):
        r = subprocess.run([PY, f"{L}/posterior_lit.py", V, "NGC4147_W", "--out", out, *extra]
                           + (["--no-plots"] if extra else []), capture_output=True, text=True)
        if r.returncode:
            print(f"posterior_lit FAILED ({out}):\n{r.stderr[-1500:]}")
    return json.load(open(sj)) if os.path.exists(sj) else None


def landscape(G, lim_file):
    """Best z, passing (run, age) counts and z-band weights of the prior variant (as tests_stat/cut_sensitivity.py)."""
    lim = {int(k): v for k, v in json.load(open(lim_file)).items()}
    rows = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=PL.COLS)
    rows = rows[rows.age_gyr < rows.simulation_id.map(lim) - 1e-6]
    if os.path.exists(f"{G}/runs.txt"):
        rows = rows[rows.simulation_id.isin(set(int(x) for x in open(f"{G}/runs.txt").read().split()))]
    boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values
    m0, s0 = boot.mean(), boot.std()
    kern, pr = PL.Kernel(boot), PL.prior_of("NGC4147")
    best = rows.groupby(["simulation_id", "age_gyr"]).ks_statistic.min()
    out = dict(dir=G, runs=int(rows.simulation_id.nunique()), pairs=int(len(best)),
               best_z=float((best.min() - m0) / s0))
    for k in (2.0, 3.0, 4.0):
        out[f"passing_pairs_k{k:g}"] = int((best <= m0 + k * s0).sum())
        out[f"passing_share_k{k:g}"] = float((best <= m0 + k * s0).mean())
        w = PL.variant(rows, kern, m0, s0, pr, k=k, mode="prior")
        if w.empty:
            out[f"k{k:g}"] = None
            continue
        z = ((w.ks_statistic - m0) / s0).values
        p, a = w.P_KS_normalized.values, w.age_gyr.values
        bands = {}
        for lo, hi in ((-9, 1), (1, 2), (2, 3), (3, 4)):
            m = (z > lo) & (z <= hi)
            if m.any():
                bands[f"{lo}..{hi}"] = dict(weight=float(p[m].sum()), pairs=int(m.sum()),
                                            age=float(np.sum(p[m] * a[m]) / p[m].sum()))
        out[f"k{k:g}"] = dict(age=float(np.sum(p * a)), pairs=int(len(w)), bands=bands)
    ages = [out[f"k{k:g}"]["age"] for k in (2.0, 3.0, 4.0) if out.get(f"k{k:g}")]
    out["k2_k4_spread"] = float(max(ages) - min(ages)) if ages else None
    return out


def main():
    V = os.path.abspath(sys.argv[1].rstrip("/"))
    D = V[:-len("_refined")] if V.endswith("_refined") else V
    truth = json.load(open(f"{D}/truth.json"))
    s = post(V, f"{V}/posterior_lit")
    v = s["variants"]
    t = truth["truth_age"]
    boot = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv").ks_statistic.values
    m0, s0 = boot.mean(), boot.std()
    tab = pd.read_csv(f"{V}/combined_2d_ks_results.csv",
                      usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    tr = tab[(tab.simulation_id == truth["truth_run"]) & ((tab.age_gyr - t).abs() < 1e-6)]
    tcell = tr[((tr.distance_modulus - truth["mu"]).abs() < 5e-4) & ((tr.extinction_ebv - truth["E"]).abs() < 5e-4)]
    p = v.get("prior")
    out = dict(mock=truth["mock"], refined_dir=V, truth=truth, null=dict(mean=float(m0), sd=float(s0), n=int(len(boot))),
               criteria_version="STATFIX 2026-12-11 (STATCHECK R3)")
    C = {}
    if p is None:
        out["verdict"] = "FAIL"
        out["reason"] = "the primary (prior) variant has no passing cell"
    else:
        err = p["age_mean"] - t
        tot = float(np.hypot(p["age_sd"], p["mc_sd_mean"]))
        tol = float(np.hypot(p["mc_sd_mean"], TOY_SD))
        C["C1_coverage_info"] = dict(value=abs(err), limit=tot, ok=bool(abs(err) <= tot), informational=True)
        C["C2_accuracy"] = dict(value=abs(err), limit=2 * tol, biased_limit=4 * tol, tol=tol,
                                ok=bool(abs(err) <= 2 * tol))
        c3 = {}
        for k in ("prod", "oldbox"):
            x = v.get(k)
            if x:
                dmu, dE = x["mu0_mean"] - truth["implied_mu0"], x["E_mean"] - truth["E"]
                c3[k] = dict(dmu0=dmu, dE=dE, ok=bool(abs(dmu) <= MU0_SD and abs(dE) <= E_SD))
        C["C3_distance_reddening_data"] = dict(limits=[MU0_SD, E_SD], **c3,
                                               ok=bool(c3 and all(x["ok"] for x in c3.values())))
        C["C3_prior_variant_info"] = dict(dmu0=p["mu0_mean"] - truth["implied_mu0"], dE=p["E_mean"] - truth["E"],
                                          informational=True, ok=True)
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
        others = all(c["ok"] for k, c in C.items() if k != "C2_accuracy" and not c.get("informational"))
        if others and C["C2_accuracy"]["ok"]:
            verdict = "PASS"
        elif others and abs(err) <= 4 * tol:
            verdict = "BIASED"
        else:
            verdict = "FAIL"
        out.update(verdict=verdict, criteria=C, primary=dict(age=p["age_mean"], sd=p["age_sd"], mc=p["mc_sd_mean"],
                                                               error=err, error_in_sd=err / p["age_sd"], tol=tol,
                                                               in_p16_p84=bool(p["age_p16"] <= t <= p["age_p84"])))
    info = {}
    for k, x in v.items():
        if x:
            e = x["age_mean"] - t
            sd_d = x.get("mc_sd_diff_vs_prior")
            better = None
            if p is not None and sd_d is not None and k != "prior":
                better = bool(abs(p["age_mean"] - t) - abs(e) > 2 * sd_d)
            info[k] = dict(age=x["age_mean"], sd=x["age_sd"], error=e, median=x["age_median"],
                           p16=x["age_p16"], p84=x["age_p84"], n_eff=x["n_eff"], mu0=x["mu0_mean"], E=x["E_mean"],
                           diff_vs_prior=x.get("diff_vs_prior"), mc_sd_diff_vs_prior=sd_d, better_than_prior=better)
    out["variants"] = info
    out["frontier"] = (s.get("frontier") or {}).get("prior")
    out["tolerance_curve"] = s.get("tolerance_curve")
    # ---- R4: prior's pull and the missing truth run (no new sCMDs)
    ext = {}
    for tag, ab in TESTS.items():
        x = post(V, f"{V}/posterior_lit_tests/{tag}", [f"--centre-shift={ab}"])
        xp = (x or {}).get("variants", {}).get("prior")
        ext[tag] = dict(age=xp["age_mean"], error=xp["age_mean"] - t, mu0=xp["mu0_mean"], E=xp["E_mean"],
                        n_eff=xp["n_eff"]) if xp else None
    x = post(V, f"{V}/posterior_lit_tests/drop_truth_run", ["--drop-runs", str(truth["truth_run"])])
    xp = (x or {}).get("variants", {}).get("prior")
    ext["drop_truth_run"] = dict(age=xp["age_mean"], error=xp["age_mean"] - t, sd=xp["age_sd"], n_eff=xp["n_eff"],
                                 mc=xp["mc_sd_mean"]) if xp else None
    for a, b, lab in (("mu0_plus1sd", "mu0_minus1sd", "dage_per_sd_mu0"), ("E_plus1sd", "E_minus1sd", "dage_per_sd_E")):
        if ext.get(a) and ext.get(b):
            ext[lab] = (ext[a]["age"] - ext[b]["age"]) / 2
    out["prior_pull_and_missing_run"] = ext
    # ---- R5: landscape like-for-like (informational)
    lands = {"mock": landscape(V, f"{V}/age_limits.json" if os.path.exists(f"{V}/age_limits.json") else f"{D}/age_limits.json")}
    for G, lab, lf in REAL:
        if os.path.exists(f"{G}/posterior_strict/posterior_summary.csv") and os.path.exists(lf):
            lands["real_NGC4147_W"] = dict(landscape(G, lf), source=lab)
            break
    out["landscape"] = lands
    json.dump(out, open(f"{V}/mock_check.json", "w"), indent=1, default=float)

    # ---- print
    print(f"mock {truth['mock']} (truth run {truth['truth_run']}, {t} Gyr, mu {truth['mu']}, E {truth['E']}): "
          f"VERDICT {out['verdict']}")
    for k, c in C.items():
        flag = "info" if c.get("informational") else ("ok" if c["ok"] else "FAILED")
        print(f"  {k:28s} {flag:6s} " + ", ".join(f"{a}={b:.4g}" if isinstance(b, float) else f"{a}={b}"
                                                for a, b in c.items() if a not in ("ok", "informational")))
    for k, x in info.items():
        bt = "" if x["better_than_prior"] is None else ("  BETTER than prior" if x["better_than_prior"] else "")
        dd = (f"  d {x['diff_vs_prior']:+.3f} (paired MC {x['mc_sd_diff_vs_prior']:.3f})"
              if x.get("mc_sd_diff_vs_prior") is not None else "")
        print(f"  {k:15s} {x['age']:6.2f} +- {x['sd']:4.2f}  error {x['error']:+.2f}{dd}  mu0 {x['mu0']:.3f}  E {x['E']:.4f}{bt}")
    print("  prior's pull / missing run: " + "; ".join(
        f"{k} {x['age']:.2f} (err {x['error']:+.2f})" if isinstance(x, dict) and x else
        (f"{k} {x:+.2f}" if isinstance(x, float) else f"{k} none") for k, x in ext.items()))
    for k, x in lands.items():
        print(f"  landscape {k}: best z {x['best_z']:+.2f}; passing pairs k2/3/4 {x['passing_pairs_k2']}/"
              f"{x['passing_pairs_k3']}/{x['passing_pairs_k4']} of {x['pairs']}; k2-k4 spread "
              f"{x['k2_k4_spread'] if x['k2_k4_spread'] is None else round(x['k2_k4_spread'], 2)}; k3 bands "
              + ("; ".join(f"z {b}: w {y['weight']:.2f} age {y['age']:.2f}" for b, y in x['k3']['bands'].items())
                 if x.get("k3") else "none"))
    print(f"  -> {V}/mock_check.json")
    combine()


def combine():
    """Variant decision over all checked mocks: BETTER only if better in every mock (A and B are correlated)."""
    fs = sorted(glob.glob(f"{L}/mock/*_refined/mock_check.json"))
    if len(fs) < 2:
        return
    ms = [json.load(open(f)) for f in fs]
    names = sorted(set.intersection(*[set(m.get("variants", {})) for m in ms]))
    dec = {}
    for k in names:
        b = [m["variants"][k].get("better_than_prior") for m in ms]
        dec[k] = dict(errors=[m["variants"][k]["error"] for m in ms], better_in=b,
                      better_in_all=bool(all(x is True for x in b)), rule_alternative=k in RULE_ALTS)
    res = dict(mocks=[m["mock"] for m in ms], verdicts=[m.get("verdict") for m in ms],
               primary_errors=[(m.get("primary") or {}).get("error") for m in ms], variants=dec,
               note="A and B share 148 of 150 runs and the CRN seed: correlated, not independent confirmations. "
                    "'candidates' = rule alternatives better than the primary by > 2 paired MC sd in every mock: a "
                    "candidate for the primary (a decision for the user), not automatic. "
                    "The mocks have no model misfit: they do not decide the cut k (STATS.md 3.5, 4.3).")
    json.dump(res, open(f"{L}/mock/variant_decision.json", "w"), indent=1, default=float)
    res["candidates"] = [k for k, x in dec.items() if x["better_in_all"] and x["rule_alternative"]]
    json.dump(res, open(f"{L}/mock/variant_decision.json", "w"), indent=1, default=float)
    print(f"  variant decision over mocks {res['mocks']}: rule alternatives better than the primary in every mock = "
          f"{res['candidates'] or 'none'} (better in all, any variant: "
          f"{[k for k, x in dec.items() if x['better_in_all']] or 'none'}) -> {L}/mock/variant_decision.json")


if __name__ == "__main__":
    main()
