#!/usr/bin/env python3
"""Login-node checks of a mock before READY (STATS.md sect. 4.2). Outputs in lit_fits/mock_tests/<NAME>/ (never in the
mock dir).
    check_mock.py NAME truth          context of the mock setup: obs == mock_obs.csv, n_target / ridge / AST windows equal
                                      the real NGC4147_W context; KS of the truth cell (the CRN draw the grid scores) and
                                      of 20 other seeds                                    -> truth_check.json
    check_mock.py NAME null I0 I1     bootstrap-null realisations I0..I1-1 at the truth cell (bootstrap.realisations,
                                      fresh_reference, resample_ast: the production null) -> null_I0_I1.csv
    check_mock.py NAME summary        truth-cell KS against the small null                  -> null_check.json
    check_mock.py NAME unit           one worker unit + its KS refinement in a scratch fit dir (reduced grid around the
                                      truth), rows recomputed directly                       -> unit/, unit_check.json"""
import glob
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
CODE = f"{L}/mock/code_mock"
PY = "/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python"
sys.path.insert(0, CODE)
from isochronetoolbox.scmd import Setup, context                      # noqa: E402
from isochronetoolbox.scmd import bootstrap as B                      # noqa: E402
from isochronetoolbox.scmd.pipeline import regenerate                 # noqa: E402

name, cmd = sys.argv[1], sys.argv[2]
D = f"{L}/mock/{name}"
T = f"{L}/mock_tests/{name}"
os.makedirs(T, exist_ok=True)
truth = json.load(open(f"{D}/truth.json"))


def setup(path, override=True):
    base = json.load(open(path))
    ov = f"{os.path.dirname(path)}/refine/setup_override.json"
    if override and os.path.exists(ov):
        base.update(json.load(open(ov)))
    return Setup(**{k: v for k, v in base.items() if k in Setup.__dataclass_fields__})


def same(a, b):
    try:
        return bool(np.array_equal(np.asarray(a, float), np.asarray(b, float)))
    except Exception:
        try:
            return bool(np.array_equal(a.color, b.color) and np.array_equal(a.mag, b.mag)
                        and tuple(a.scales) == tuple(b.scales))
        except Exception:
            return repr(a) == repr(b)


def cell(s):
    dm = float(s.dm[int(np.argmin(np.abs(s.dm - truth["mu"])))])
    eb = float(s.ebv[int(np.argmin(np.abs(s.ebv - truth["E"])))])
    return dm, eb


if cmd == "truth":
    s = setup(f"{D}/setup.json")
    ctx = context(s)
    real = context(setup(f"{L}/fits/NGC4147_W/setup.json"))
    mock = pd.read_csv(f"{D}/mock_obs.csv")
    dm, eb = cell(s)
    run, age = truth["truth_run"], truth["truth_age"]
    _, make = ctx.model(run, age)
    ks_crn = ctx.stage3(make(np.random.RandomState(s.crn_seed), dm, eb))["ks_statistic"]
    ks_regen = ctx.stage3(regenerate(ctx, run, age, dm, eb))["ks_statistic"]
    others = [float(ctx.stage3(make(np.random.RandomState(9_000_000 + i), dm, eb))["ks_statistic"]) for i in range(20)]
    # the same truth cell against the REAL data, for reference
    ks_real = real.stage3(make(np.random.RandomState(s.crn_seed), dm, eb))["ks_statistic"]
    out = dict(mock=name, truth_cell=dict(run=run, age=age, mu=dm, E=eb),
               obs_equals_mock=bool(np.array_equal(ctx.obs, mock[["vi", "v"]].to_numpy())),
               n_obs=int(len(ctx.obs)), n_obs3=int(len(ctx.obs3)), n_target=int(ctx.n_target),
               n_target_real=int(real.n_target),
               ridge_equal=same(ctx.rcut.ridge, real.rcut.ridge) if hasattr(ctx.rcut, "ridge") else None,
               zp_map_equal=same(ctx.zp_map, real.zp_map),
               radial_stars_equal=bool(ctx.radial_stars.equals(real.radial_stars)),
               n_trace_equal=bool(getattr(ctx.rcut, "n_trace", 0) == getattr(real.rcut, "n_trace", 0)),
               p_obs_differs=bool(not np.array_equal(ctx.p_obs, real.p_obs)),
               v_window=list(ctx.v_window), real_obs_differs=bool(not np.array_equal(real.obs3[:50], ctx.obs3[:50])),
               ks_truth_cell_crn=float(ks_crn), ks_truth_cell_regenerate=float(ks_regen),
               ks_truth_cell_other_seeds=others, ks_other_seeds_mean=float(np.mean(others)),
               ks_other_seeds_sd=float(np.std(others, ddof=1)), ks_truth_cell_vs_real_data=float(ks_real))
    json.dump(out, open(f"{T}/truth_check.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "ks_truth_cell_other_seeds"}, indent=1))

elif cmd == "null":
    i0, i1 = int(sys.argv[3]), int(sys.argv[4])
    s = setup(f"{D}/setup.json")
    ctx = context(s)
    dm, eb = cell(s)
    rows = B.realisations(ctx, truth["truth_run"], truth["truth_age"], dm, eb, range(i0, i1), resample_ast=True,
                          fresh_reference=True)
    pd.DataFrame(rows)[B.COLUMNS].to_csv(f"{T}/null_{i0}_{i1}.csv", index=False)
    print(f"{len(rows)} realisations -> {T}/null_{i0}_{i1}.csv")

elif cmd == "summary":
    tc = json.load(open(f"{T}/truth_check.json"))
    nul = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{T}/null_*.csv"))])
    k = nul.ks_statistic.values
    prod = pd.read_csv(f"{L}/../fits/NGC4147_refined/bootstrap_2d_ks_results.csv").ks_statistic.values
    x = tc["ks_truth_cell_crn"]
    out = dict(mock=name, n_null=int(len(k)), null_mean=float(k.mean()), null_sd=float(k.std()),
               production_null_mean=float(prod.mean()), production_null_sd=float(prod.std()),
               ks_truth_cell=x, z=float((x - k.mean()) / k.std()), percentile=float((k < x).mean() * 100),
               z_vs_production_null=float((x - prod.mean()) / prod.std()),
               other_seeds_z=[float((v - k.mean()) / k.std()) for v in tc["ks_truth_cell_other_seeds"]])
    out["consistent"] = bool(0.5 <= out["percentile"] <= 99.5)
    json.dump(out, open(f"{T}/null_check.json", "w"), indent=1)
    print(json.dumps({kk: v for kk, v in out.items() if kk != "other_seeds_z"}, indent=1))
    print("other seeds z:", " ".join(f"{v:+.2f}" for v in out["other_seeds_z"]))

elif cmd == "unit":
    U = f"{T}/unit"
    os.makedirs(f"{U}/refine", exist_ok=True)
    base = json.load(open(f"{D}/setup.json"))
    age = truth["truth_age"]
    base.update(ages=[round(age - 0.1, 1), age, round(age + 0.1, 1)], dm_grid=[16.30, 16.405, 0.01])
    if not os.path.exists(f"{U}/setup.json"):
        json.dump(base, open(f"{U}/setup.json", "w"), indent=1)
    json.dump(json.load(open(f"{D}/refine/setup_override.json")), open(f"{U}/refine/setup_override.json", "w"))
    open(f"{U}/runs.txt", "w").write(f"{truth['truth_run']}\n")
    json.dump({str(truth["truth_run"]): 17.1}, open(f"{U}/age_limits.json", "w"))
    if not os.path.lexists(f"{U}/code"):
        os.symlink(CODE, f"{U}/code")
    env = dict(os.environ, OMP_NUM_THREADS="1", PYTHONNOUSERSITE="1")
    r1 = subprocess.run([PY, "-m", "isochronetoolbox.scmd", "worker", "--out", U, "--runs", f"{U}/runs.txt",
                         "--max-hours", "0.2"], cwd=CODE, env=env, capture_output=True, text=True)
    r2 = subprocess.run([PY, "/dartfs-hpc/scratch/f007058/scmd_tb/ks_refine/refine.py", U, "worker", "--age-limits",
                         f"{U}/age_limits.json", "--max-hours", "0.2"], env=env, capture_output=True, text=True)
    r3 = subprocess.run([PY, "-m", "isochronetoolbox.scmd", "collect", "--out", U], cwd=CODE, env=env,
                        capture_output=True, text=True)
    r4 = subprocess.run([PY, "/dartfs-hpc/scratch/f007058/scmd_tb/ks_refine/refine.py", U, "merge"], env=env,
                        capture_output=True, text=True)
    ks = sorted(glob.glob(f"{U}/units/*/*.ks.csv"))
    js = sorted(glob.glob(f"{U}/units/*/*.js.csv"))
    ref = sorted(glob.glob(f"{U}/refine/units/*/*.csv"))
    m = pd.read_csv(f"{U}/combined_2d_ks_results_refined.csv") if os.path.exists(f"{U}/combined_2d_ks_results_refined.csv") else None
    s = setup(f"{U}/setup.json")
    ctx = context(s)
    chk = []
    if m is not None:
        rng = np.random.default_rng(1)
        for i in rng.choice(len(m), min(4, len(m)), replace=False):
            r = m.iloc[i]
            v = ctx.stage3(regenerate(ctx, int(r.simulation_id), float(r.age_gyr), float(r.distance_modulus),
                                      float(r.extinction_ebv)))["ks_statistic"]
            chk.append(dict(age=float(r.age_gyr), mu=float(r.distance_modulus), E=float(r.extinction_ebv),
                            ks_table=float(r.ks_statistic), ks_direct=float(v), source=r.get("source", "")))
    tc = json.load(open(f"{T}/truth_check.json")) if os.path.exists(f"{T}/truth_check.json") else {}
    tcell = None
    if m is not None:
        t = m[(m.age_gyr - age).abs() < 1e-6]
        t = t[((t.distance_modulus - truth["mu"]).abs() < 5e-4) & ((t.extinction_ebv - truth["E"]).abs() < 5e-4)]
        tcell = float(t.ks_statistic.iloc[0]) if len(t) else None
        best = m[(m.age_gyr - age).abs() < 1e-6].sort_values("ks_statistic").iloc[0]
    out = dict(mock=name, worker_rc=r1.returncode, refine_rc=r2.returncode, collect_rc=r3.returncode,
               merge_rc=r4.returncode, ks_csv=ks, js_csv=js, refine_csv=ref, rows_merged=None if m is None else len(m),
               recomputed=chk, recompute_ok=bool(chk) and all(abs(c["ks_table"] - c["ks_direct"]) < 1e-12 for c in chk),
               truth_cell_in_table=tcell, truth_cell_check=tc.get("ks_truth_cell_crn"),
               best_at_truth_age=None if m is None else dict(mu=float(best.distance_modulus), E=float(best.extinction_ebv),
                                                             ks=float(best.ks_statistic)),
               worker_log=r1.stdout[-1500:] + r1.stderr[-800:], refine_log=r2.stdout[-1500:] + r2.stderr[-800:],
               merge_log=r4.stdout[-600:] + r4.stderr[-400:])
    json.dump(out, open(f"{T}/unit_check.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if not k.endswith("_log")}, indent=1))
