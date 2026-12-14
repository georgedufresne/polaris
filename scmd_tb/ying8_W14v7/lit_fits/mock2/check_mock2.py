#!/usr/bin/env python3
"""Login-node checks of a second-set mock before READY (generalises ../mock/check_mock.py to truth model != fit model).
Outputs in lit_fits/mock2/tests/<NAME>/ (never in the mock dir).
    check_mock2.py NAME truth        FIT-setup context of the mock dir: obs == mock_obs.csv, ridge / zp map / radial stars /
                                     n_trace / n_target equal the REAL fit's context (fit setup without the mock); the
                                     TRUTH-setup context with the mock likewise; truth-cell KS under the TRUTH model
                                     (CRN draw = regenerate under the truth model, and 20 other seeds) -> truth_check.json
    check_mock2.py NAME null I0 I1   production-style null (bootstrap.realisations, fresh_reference, resample_ast) at the
                                     truth cell under the TRUTH model                         -> null_I0_I1.csv
    check_mock2.py NAME summary      truth-cell KS against that null                          -> null_check.json
    check_mock2.py NAME preview RUNS AGES DMHALF DMSTEP EHALF ESTEP
                                     cross-model preview: the FIT model's lowest KS (CRN draw, as the grid scores) over a
                                     (mu, E) box around the truth cell, for RUNS (comma list) at AGES (comma list)
                                     -> preview_<tag>.json
    check_mock2.py NAME unit AGES DM0 DM1
                                     one reduced worker unit (truth set number, AGES, dm DM0..DM1, the mock setup
                                     otherwise) + KS refinement + merge in tests/<NAME>/unit, rows re-scored directly"""
import glob
import json
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd

L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
M2 = f"{L}/mock2"
CODE = f"{L}/mock/code_mock"
PY = "/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python"
sys.path.insert(0, CODE)
from isochronetoolbox.scmd import Setup, context                      # noqa: E402
from isochronetoolbox.scmd import bootstrap as B                      # noqa: E402
from isochronetoolbox.scmd.pipeline import regenerate                 # noqa: E402

name, cmd = sys.argv[1], sys.argv[2]
D = f"{M2}/{name}"
T = f"{M2}/tests/{name}"
os.makedirs(T, exist_ok=True)
truth = json.load(open(f"{D}/truth.json"))
# real fits whose null is the reference for each (cluster, model) setup
REAL_NULL = {"NGC4147_W": f"{L}/fits/NGC4147_W_refined", "NGC4147_yingiso": f"{L}/fits/NGC4147_yingiso_refined",
             "M30_W": "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/M30_refined",
             "M30_yingiso": f"{L}/fits/M30_yingiso_refined"}


def setup_from(base, override_path):
    base = dict(base)
    if override_path and os.path.exists(override_path):
        base.update(json.load(open(override_path)))
    return Setup(**{k: v for k, v in base.items() if k in Setup.__dataclass_fields__})


def fit_setup():           # the mock dir as the driver runs it
    return setup_from(json.load(open(f"{D}/setup.json")), f"{D}/refine/setup_override.json")


def real_fit_setup():      # the same fit setup on the real data
    p = truth["fit_setup"]
    return setup_from(json.load(open(p)), f"{os.path.dirname(p)}/refine/setup_override.json")


def truth_setup(mock=True):
    p = truth["truth_setup"]
    base = json.load(open(p))
    if mock:
        base.update(obs=f"{D}/mock_obs.csv", mock_obs=True)
    return setup_from(base, f"{os.path.dirname(p)}/refine/setup_override.json")


def same(a, b):
    try:
        return bool(np.array_equal(np.asarray(a, float), np.asarray(b, float)))
    except Exception:
        try:
            return bool(np.array_equal(a.color, b.color) and np.array_equal(a.mag, b.mag)
                        and tuple(a.scales) == tuple(b.scales))
        except Exception:
            return repr(a) == repr(b)


def inputs_equal(a, b):
    return dict(ridge_equal=same(a.rcut.ridge, b.rcut.ridge) if hasattr(a.rcut, "ridge") else None,
                zp_map_equal=same(a.zp_map, b.zp_map), radial_stars_equal=bool(a.radial_stars.equals(b.radial_stars)),
                n_trace_equal=bool(getattr(a.rcut, "n_trace", 0) == getattr(b.rcut, "n_trace", 0)),
                n_target_equal=bool(a.n_target == b.n_target), v_window_equal=bool(tuple(a.v_window) == tuple(b.v_window)),
                ks_window_equal=bool(a.s.ks_window == b.s.ks_window), kde_window_equal=bool(a.s.kde_window == b.s.kde_window))


def cell(s):
    dm = float(s.dm[int(np.argmin(np.abs(s.dm - truth["mu"])))])
    eb = float(s.ebv[int(np.argmin(np.abs(s.ebv - truth["E"])))])
    assert abs(dm - truth["mu"]) < 1e-9 and abs(eb - truth["E"]) < 1e-9
    return dm, eb


if cmd == "truth":
    t0 = time.time()
    fs = fit_setup()
    ctx = context(fs)
    real = context(real_fit_setup())
    tctx = context(truth_setup())
    mock = pd.read_csv(f"{D}/mock_obs.csv")
    dm, eb = cell(fs)
    run, age = truth["truth_run"], truth["truth_age"]
    _, make = tctx.model(run, age)
    ks_crn = tctx.stage3(make(np.random.RandomState(fs.crn_seed), dm, eb))["ks_statistic"]
    ks_regen = tctx.stage3(regenerate(tctx, run, age, dm, eb))["ks_statistic"]
    others = [float(tctx.stage3(make(np.random.RandomState(9_000_000 + i), dm, eb))["ks_statistic"]) for i in range(20)]
    ks_real = real.stage3(make(np.random.RandomState(fs.crn_seed), dm, eb))["ks_statistic"]
    out = dict(mock=name, kind=truth["kind"], truth_cell=dict(run=run, age=age, mu=dm, E=eb),
               fit_setup_file=f"{D}/setup.json", fit_obs=fs.obs, fit_mock_obs=fs.mock_obs, fit_iso=fs.iso,
               fit_iso_format=fs.iso_format, truth_iso=tctx.s.iso, truth_iso_format=tctx.s.iso_format,
               obs_equals_mock=bool(np.array_equal(ctx.obs, mock[["vi", "v"]].to_numpy())),
               truth_ctx_obs_equals_mock=bool(np.array_equal(tctx.obs, mock[["vi", "v"]].to_numpy())),
               n_obs=int(len(ctx.obs)), n_obs3=int(len(ctx.obs3)), n_target=int(ctx.n_target),
               n_target_real=int(real.n_target), fit_vs_real=inputs_equal(ctx, real),
               truth_ctx_vs_real=inputs_equal(tctx, real),
               p_obs_differs=bool(not np.array_equal(ctx.p_obs, real.p_obs)),
               obs3_equal_fit_vs_truth_ctx=bool(np.array_equal(ctx.obs3, tctx.obs3)),
               v_window=list(ctx.v_window),
               ks_truth_cell_crn=float(ks_crn), ks_truth_cell_regenerate_truth_model=float(ks_regen),
               ks_truth_cell_other_seeds=others, ks_other_seeds_mean=float(np.mean(others)),
               ks_other_seeds_sd=float(np.std(others, ddof=1)), ks_truth_cell_vs_real_data=float(ks_real),
               seconds=time.time() - t0)
    out["all_inputs_equal"] = bool(all(v for v in out["fit_vs_real"].values() if v is not None)
                                   and all(v for v in out["truth_ctx_vs_real"].values() if v is not None))
    json.dump(out, open(f"{T}/truth_check.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "ks_truth_cell_other_seeds"}, indent=1))

elif cmd == "null":
    i0, i1 = int(sys.argv[3]), int(sys.argv[4])
    tctx = context(truth_setup())
    dm, eb = cell(tctx.s)
    rows = B.realisations(tctx, truth["truth_run"], truth["truth_age"], dm, eb, range(i0, i1), resample_ast=True,
                          fresh_reference=True)
    pd.DataFrame(rows)[B.COLUMNS].to_csv(f"{T}/null_{i0}_{i1}.csv", index=False)
    print(f"{len(rows)} realisations -> {T}/null_{i0}_{i1}.csv")

elif cmd == "summary":
    tc = json.load(open(f"{T}/truth_check.json"))
    nul = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{T}/null_*.csv"))])
    k = nul.ks_statistic.values
    tkey = os.path.basename(os.path.dirname(truth["truth_setup"])).replace("_setup", "")
    fkey = os.path.basename(os.path.dirname(truth["fit_setup"])).replace("_setup", "")
    refs = {}
    for lab, key in (("truth_model_real_fit", tkey), ("fit_model_real_fit", fkey)):
        f = f"{REAL_NULL[key]}/bootstrap_2d_ks_results.csv"
        if os.path.exists(f):
            p = pd.read_csv(f).ks_statistic.values
            refs[lab] = dict(file=f, mean=float(p.mean()), sd=float(p.std()))
    x = tc["ks_truth_cell_crn"]
    out = dict(mock=name, n_null=int(len(k)), null_mean=float(k.mean()), null_sd=float(k.std()),
               real_fit_nulls=refs, ks_truth_cell=x, z=float((x - k.mean()) / k.std()),
               percentile=float((k < x).mean() * 100),
               other_seeds_z=[float((v - k.mean()) / k.std()) for v in tc["ks_truth_cell_other_seeds"]])
    out["consistent"] = bool(0.5 <= out["percentile"] <= 99.5)
    json.dump(out, open(f"{T}/null_check.json", "w"), indent=1)
    print(json.dumps({kk: v for kk, v in out.items() if kk != "other_seeds_z"}, indent=1))
    print("other seeds z:", " ".join(f"{v:+.2f}" for v in out["other_seeds_z"]))

elif cmd == "preview":
    runs = [int(x) for x in sys.argv[3].split(",")]
    ages = [float(x) for x in sys.argv[4].split(",")]
    dmh, dms, eh, es = (float(x) for x in sys.argv[5:9])
    t0 = time.time()
    fs = fit_setup()
    ctx = context(fs)
    mu, E = truth["mu"], truth["E"]
    dms_ = np.round(np.arange(mu - dmh, mu + dmh + 1e-9, dms), 4)
    es_ = np.round(np.arange(max(E - eh, 0.0), E + eh + 1e-9, es), 4)
    res = []
    for run in runs:
        for age in ages:
            _, make = ctx.model(run, age)
            best = (np.inf, None, None)
            for d in dms_:
                for e in es_:
                    ks = ctx.stage3(make(np.random.RandomState(fs.crn_seed), d, e))["ks_statistic"]
                    if ks < best[0]:
                        best = (float(ks), float(d), float(e))
            res.append(dict(run=run, age=age, best_ks=best[0], mu=best[1], E=best[2],
                            mu0=best[1] - 2.68 * best[2]))
            print(f"run {run} age {age}: best KS {best[0]:.5f} at mu {best[1]:.3f} E {best[2]:.4f} "
                  f"(mu0 {best[1] - 2.68 * best[2]:.3f})  [{time.time() - t0:.0f} s]", flush=True)
    tag = f"{'-'.join(map(str, runs))}_{'-'.join(f'{a:g}' for a in ages)}"
    out = dict(mock=name, fit_iso=fs.iso, grid=dict(mu=dms_.tolist(), E=es_.tolist()), crn_seed=fs.crn_seed,
               results=res, seconds=time.time() - t0)
    json.dump(out, open(f"{T}/preview_{tag}.json", "w"), indent=1)
    print(f"-> {T}/preview_{tag}.json")

elif cmd == "unit":
    U = f"{T}/unit"
    os.makedirs(f"{U}/refine", exist_ok=True)
    ages = [float(x) for x in sys.argv[3].split(",")]
    dm0, dm1 = float(sys.argv[4]), float(sys.argv[5])
    base = json.load(open(f"{D}/setup.json"))
    base.update(ages=ages, dm_grid=[dm0, dm1 + 0.005, 0.01])
    if not os.path.exists(f"{U}/setup.json"):
        json.dump(base, open(f"{U}/setup.json", "w"), indent=1)
    json.dump(json.load(open(f"{D}/refine/setup_override.json")), open(f"{U}/refine/setup_override.json", "w"))
    open(f"{U}/runs.txt", "w").write(f"{truth['truth_run']}\n")
    json.dump({str(truth["truth_run"]): 17.1}, open(f"{U}/age_limits.json", "w"))
    if not os.path.lexists(f"{U}/code"):
        os.symlink(CODE, f"{U}/code")
    env = dict(os.environ, OMP_NUM_THREADS="1", PYTHONNOUSERSITE="1", TUC_AGE_LIMITS=f"{U}/age_limits.json")
    t0 = time.time()
    r1 = subprocess.run([PY, "-m", "isochronetoolbox.scmd", "worker", "--out", U, "--runs", f"{U}/runs.txt",
                         "--max-hours", "0.1"], cwd=CODE, env=env, capture_output=True, text=True)
    t1 = time.time()
    r2 = subprocess.run([PY, "/dartfs-hpc/scratch/f007058/scmd_tb/ks_refine/refine.py", U, "worker", "--age-limits",
                         f"{U}/age_limits.json", "--max-hours", "0.1"], env=env, capture_output=True, text=True)
    r3 = subprocess.run([PY, "-m", "isochronetoolbox.scmd", "collect", "--out", U], cwd=CODE, env=env,
                        capture_output=True, text=True)
    r4 = subprocess.run([PY, "/dartfs-hpc/scratch/f007058/scmd_tb/ks_refine/refine.py", U, "merge"], env=env,
                        capture_output=True, text=True)
    t2 = time.time()
    f = f"{U}/combined_2d_ks_results_refined.csv"
    m = pd.read_csv(f) if os.path.exists(f) else None
    ctx = context(setup_from(json.load(open(f"{U}/setup.json")), f"{U}/refine/setup_override.json"))
    chk = []
    if m is not None:
        rng = np.random.default_rng(1)
        for i in rng.choice(len(m), min(4, len(m)), replace=False):
            r = m.iloc[i]
            v = ctx.stage3(regenerate(ctx, int(r.simulation_id), float(r.age_gyr), float(r.distance_modulus),
                                      float(r.extinction_ebv)))["ks_statistic"]
            chk.append(dict(age=float(r.age_gyr), mu=float(r.distance_modulus), E=float(r.extinction_ebv),
                            ks_table=float(r.ks_statistic), ks_direct=float(v)))
    best = m.sort_values("ks_statistic").iloc[0] if m is not None and len(m) else None
    out = dict(mock=name, ages=ages, dm=[dm0, dm1], worker_rc=r1.returncode, refine_rc=r2.returncode,
               collect_rc=r3.returncode, merge_rc=r4.returncode,
               ks_csv=sorted(glob.glob(f"{U}/units/*/*.ks.csv")), js_csv=sorted(glob.glob(f"{U}/units/*/*.js.csv")),
               refine_csv=sorted(glob.glob(f"{U}/refine/units/*/*.csv")), rows_merged=None if m is None else len(m),
               obs_is_mock=bool(np.array_equal(ctx.obs, pd.read_csv(f"{D}/mock_obs.csv")[["vi", "v"]].to_numpy())),
               recomputed=chk, recompute_ok=bool(chk) and all(abs(c["ks_table"] - c["ks_direct"]) < 1e-12 for c in chk),
               best=None if best is None else dict(age=float(best.age_gyr), mu=float(best.distance_modulus),
                                                   E=float(best.extinction_ebv), ks=float(best.ks_statistic)),
               seconds_worker=t1 - t0, seconds_total=t2 - t0,
               worker_log=r1.stdout[-1200:] + r1.stderr[-800:], refine_log=r2.stdout[-1200:] + r2.stderr[-800:],
               merge_log=r4.stdout[-600:] + r4.stderr[-400:])
    json.dump(out, open(f"{T}/unit_check.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if not k.endswith("_log")}, indent=1))
