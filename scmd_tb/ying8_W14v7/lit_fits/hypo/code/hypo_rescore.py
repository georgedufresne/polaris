#!/usr/bin/env python3
"""Rescoring hypothesis tests T1, T5, T6, T8 (lit_fits/hypo/HYPO.md sect. 0): production fits replayed with ONE change.

    hypo_rescore.py prep TEST              login node: runs/<TEST>/<FIT>/ (setup.json, runs.txt, age_limits.json,
                                           start_cells.csv) and runs/PROD|PRODLOCAL/<FIT>/ (production rows, same runs/ages)
    hypo_rescore.py desc TEST TASK NTASKS  local descent of the units (fit, run) of block TASK of NTASKS -> units/<run>.csv
    hypo_rescore.py boot TEST TASK NTASKS  bootstrap null at each fit's new best cell (BOOT_N realisations, BOOT_PARTS parts)
    hypo_rescore.py post TEST TASK         fit number TASK: merge units, collect null, posterior_lit.py (test, PROD, PRODLOCAL)
    hypo_rescore.py check TEST STAGE       exit 0 when STAGE (desc|boot|post) is complete
    hypo_rescore.py ntasks TEST STAGE      the number of tasks of STAGE (job.json)
    hypo_rescore.py slice TEST FIT RUN AGE one (run, age) unit to runs/_slice/ (login-node test), with timings

TEST: T1 (2D-KS window restricted to F606W >= sgb_v - 0.4: MS + turnoff + subgiant), T5 (MIST BCs at the run's alpha-
enhanced [M/H] instead of the cluster's [Fe/H] node), T6 (M55: HUGS proper-motion non-members removed from the observed
fit stars), T8 (independent per-filter artificial-star errors, the frozen code's ast_errors="independent" = MakeTestCMD),
T9 (W isochrones through Ying's published colour transformation, VandenBerg & Clem + Sirianni, instead of MIST BCs).
Frozen code (m15_final_W14v7_1000/code) is imported read-only; every change lives in this file.
"""
import glob
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd

CODE = "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code"
sys.path.insert(0, CODE)
from isochronetoolbox.scmd import Setup, context                                      # noqa: E402
from isochronetoolbox.scmd import bootstrap as B                                       # noqa: E402
from isochronetoolbox.scmd.model import BCTable                                        # noqa: E402
from isochronetoolbox.scmd.pipeline import ASTContext, KS_COLUMNS, label               # noqa: E402

PY = "/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python"
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
L = f"{E8}/lit_fits"
H = f"{L}/hypo"
GC = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
N_RUNS = 300
RUN_SEED = 20261214
AGE_STEP = 0.2
BOOT_N = int(os.environ.get("HYPO_BOOT_N", 5000))
BOOT_PARTS = int(os.environ.get("HYPO_BOOT_PARTS", 15))   # bootstrap tasks per fit
RUNS = os.environ.get("HYPO_RUNS", f"{H}/runs")          # login-node pipeline tests use a sandbox root (runs/_sandbox)
SLICE_AGES = int(os.environ.get("HYPO_SLICE_AGES", 0))   # >0: only the first SLICE_AGES ages of each unit (tests)
NBR = [(di, dj) for di in (-1, 0, 1) for dj in (-1, 0, 1) if (di, dj) != (0, 0)]

# fit -> refined production dir, age limits, posterior_lit FIT name, var template, kind
FITS = {
    "M30_W": dict(dir=f"{E8}/fits/M30_refined", lim=f"{E8}/fits/M30/age_limits.json", plit="M30_W",
                  var=f"{GC}/m30_1000/var/varfeh-231.{{run}}", kind="W"),
    "M55_W": dict(dir=f"{E8}/fits/M55_refined", lim=f"{E8}/fits/M55/age_limits.json", plit="M55_W",
                  var=f"{GC}/m55_1000/var/varfeh-190.{{run}}", kind="W"),
    "NGC4147_W": dict(dir=f"{L}/fits/NGC4147_W_refined", lim=f"{L}/fits/NGC4147_W_refined/age_limits.json",
                      plit="NGC4147_W", var=f"{GC}/ngc4147_1000/var/varfeh-182.{{run}}", kind="W"),
    "NGC5466_W": dict(dir=f"{E8}/fits/NGC5466_refined", lim=f"{E8}/fits/NGC5466/age_limits.json", plit="NGC5466_W",
                      var=f"{GC}/ngc5466_1000/var/varfeh-200.{{run}}", kind="W"),
    "M30_Y": dict(dir=f"{L}/fits/M30_yingiso_refined", lim=f"{L}/fits/M30_yingiso_refined/age_limits.json",
                  plit="M30_yingiso", var=f"{GC}/m30_1000/var/varfeh-231.{{run}}", kind="Y"),
    "M55_Y": dict(dir=f"{L}/fits/M55_yingiso_refined", lim=f"{L}/fits/M55_yingiso_refined/age_limits.json",
                  plit="M55_yingiso", var=f"{GC}/m55_1000/var/varfeh-190.{{run}}", kind="Y"),
    "NGC4147_Y": dict(dir=f"{L}/fits/NGC4147_yingiso_refined", lim=f"{L}/fits/NGC4147_yingiso_refined/age_limits.json",
                      plit="NGC4147_yingiso", var=f"{GC}/ngc4147_1000/var/varfeh-182.{{run}}", kind="Y"),
}
TESTS = {
    "T1": ["M30_W", "M55_W", "NGC4147_W", "NGC5466_W", "M30_Y", "M55_Y", "NGC4147_Y"],
    "T5": ["M30_W", "M55_W", "NGC4147_W", "NGC5466_W"],
    "T6": ["M55_W", "M55_Y"],
    "T8": ["M30_W", "M55_W", "NGC4147_W", "NGC5466_W", "M30_Y", "M55_Y", "NGC4147_Y"],
    "T9": ["M30_W", "M55_W", "NGC4147_W", "NGC5466_W"],
}
ALL_FITS = sorted({f for v in TESTS.values() for f in v})
T1_DV = 0.4                                         # T1: KS window bright edge = sgb_v - T1_DV (HYPO.md T1)
T5_DIR = f"{H}/t5/bc"                               # T5: per-[M/H] MIST tables (t5/make_bc_mh.py)
T6_MATCH = f"{H}/t6/m55_hugs_match.csv"             # T6: t6/match_hugs.py
T6_CUT = 50.0                                       # T6: non-member = HUGS membership probability < 50 % (measured)
T9_DIR = f"{H}/t9/bc"                               # T9: V&C + Sirianni tables (Ying's published colours; t9/make_vcs_bc.py)


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


# ------------------------------------------------------------------------------------------------ the one change
def modified_setup(test, fit, base):
    """The production setup dict with the test's one change (setup-level changes only)."""
    s = dict(base)
    if test == "T1":
        (c0, c1), (m0, m1) = s["ks_window"]
        s["ks_window"] = [[c0, c1], [round(s["sgb_v"] - T1_DV, 4), m1]]
    elif test == "T8":
        s["ast_errors"] = "independent"
    elif test == "T9" and fit == "M55_W":
        s["ebv_grid"] = [0.06, s["ebv_grid"][1], s["ebv_grid"][2]]   # stated extra change (HYPO.md T9): floor 0.08 -> 0.06
    return s


def mh_of(feh, afe):
    """Alpha-enhanced total metallicity proxy (Salaris et al. 1993 form; HYPO.md T5)."""
    return feh + np.log10(0.638 * 10 ** afe + 0.362)


def read_var(path):
    v = {}
    for line in open(path):
        p = line.split(None, 1)
        if len(p) == 2:
            v[p[1].strip()] = float(p[0])
    return v


def t9_table(fit, run):
    v = read_var(FITS[fit]["var"].format(run=run))
    p = f"{T9_DIR}/bc_vcs_feh{round(v['FeH'], 2):+.2f}_afe{round(v['alphafe'], 2):+.2f}.npz"
    if not os.path.exists(p):
        raise FileNotFoundError(f"T9 table {p} missing (t9/make_vcs_bc.py runs ...)")
    return p


def t5_table(fit, run):
    v = read_var(FITS[fit]["var"].format(run=run))
    mh = round(mh_of(v["FeH"], v["alphafe"]), 2)
    p = f"{T5_DIR}/bc_mist_acs_wfc_mh{mh:+.2f}.npz"
    if not os.path.exists(p):
        raise FileNotFoundError(f"T5 table {p} missing (t5/make_bc_mh.py)")
    return p


class MembersContext(ASTContext):
    """T6: the production context; after the production ridge cut and zero-point correction the observed fit stars that
    HUGS measures as non-members (membership < T6_CUT %) are removed, and n_target follows the observed count (the
    production rule n_target = observed stars in the window). Stars without a HUGS proper motion are kept."""

    def _model_inputs(self, s, obs):
        obs = super()._model_inputs(s, obs)
        m = pd.read_csv(T6_MATCH)
        bad = m[(m.matched == 1) & (m.memb >= 0) & (m.memb < T6_CUT)]
        badk = set(zip(np.round(bad.x.values, 3), np.round(bad.y.values, 3)))
        drop = np.array([(round(a, 3), round(b, 3)) in badk for a, b in zip(obs.x.values, obs.y.values)])
        self.t6_dropped = obs[drop].copy()
        self.t6_n_before = len(obs)
        obs = obs[~drop].reset_index(drop=True)
        lo, hi = self.v_window
        o = obs[(obs[s.obs_mag] > lo) & (obs[s.obs_mag] < hi)]
        self.t6_n_target_before = self.n_target
        self.n_target = len(o)
        return obs


class TestContext:
    """Context of (test, fit) with the per-run hook (T5 tables)."""

    def __init__(self, test, fit, sdict):
        self.test, self.fit = test, fit
        s = Setup(**{k: v for k, v in sdict.items() if k in Setup.__dataclass_fields__})
        self.ctx = MembersContext(s) if test == "T6" else context(s)
        self._bc_run = None

    def model(self, run, age):
        if self.test in ("T5", "T9") and self._bc_run != run:
            self.ctx.bc = BCTable((t5_table if self.test == "T5" else t9_table)(self.fit, run))
            self._bc_run = run
        return self.ctx.model(run, age)


# ------------------------------------------------------------------------------------------------ layout
def tdir(test, fit):
    return f"{RUNS}/{test}/{fit}"


def load_setup_dict(path):
    return json.load(open(path))


def ages_for(fit, setup):
    if FITS[fit]["kind"] == "W":
        return [round(8.0 + AGE_STEP * k, 1) for k in range(46)]          # 8.0 .. 17.0
    return [float(a) for a in setup["ages"]]                              # Ying-iso: 8.0 .. 16.0 by 0.2


def best_table(fit):
    """Production best cell per (run, age) and the 3x3 neighbourhood rows, for the sampled runs/ages (cached)."""
    cache = f"{H}/runs/_prod_rows/{fit}.csv.gz"
    if os.path.exists(cache):
        return pd.read_csv(cache)
    raise FileNotFoundError(cache)


def prep_fit_rows(fit):
    """Sample runs, read the production table once, write the cached rows of the sampled runs and ages."""
    os.makedirs(f"{H}/runs/_prod_rows", exist_ok=True)
    cache = f"{H}/runs/_prod_rows/{fit}.csv.gz"
    if os.path.exists(cache):
        return
    F = FITS[fit]
    setup = load_setup_dict(f"{F['dir']}/setup.json")
    runs = [int(x) for x in open(f"{F['dir']}/runs.txt").read().split()]
    lim = {int(k): v for k, v in json.load(open(F["lim"])).items()}
    runs = sorted(r for r in runs if r in lim)
    rng = np.random.default_rng(RUN_SEED)
    pick = sorted(int(x) for x in rng.choice(runs, size=min(N_RUNS, len(runs)), replace=False))
    ages = ages_for(fit, setup)
    t0 = time.time()
    parts = []
    for ch in pd.read_csv(f"{F['dir']}/combined_2d_ks_results.csv", chunksize=2_000_000,
                          usecols=["ks_statistic", "js_divergence", "mean_diff", "p95_diff", "n_observed",
                                   "n_simulated", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]):
        ch = ch[ch.simulation_id.isin(pick)]
        ch = ch[np.isin(np.round(ch.age_gyr.values, 1), ages)]
        parts.append(ch)
    rows = pd.concat(parts, ignore_index=True)
    rows = rows[rows.age_gyr < rows.simulation_id.map(lim) - 1e-6]
    rows.to_csv(cache, index=False)
    json.dump({"runs": pick, "ages": ages, "n_rows": len(rows), "seconds": round(time.time() - t0, 1)},
              open(f"{H}/runs/_prod_rows/{fit}.json", "w"))
    log(f"{fit}: {len(pick)} runs, {len(ages)} ages, {len(rows)} production rows ({time.time() - t0:.0f} s)")


def grid_index(s_dm, s_e, d, e):
    return int(np.argmin(np.abs(s_dm - d))), int(np.argmin(np.abs(s_e - e)))


def prep(test):
    for fit in TESTS[test] if test != "PROD" else ALL_FITS:
        prep_fit_rows(fit)
    if test == "PROD":
        prep_prod()
        return
    for fit in TESTS[test]:
        F = FITS[fit]
        D = tdir(test, fit)
        os.makedirs(f"{D}/units", exist_ok=True)
        base = load_setup_dict(f"{F['dir']}/setup.json")
        json.dump(modified_setup(test, fit, base), open(f"{D}/setup.json", "w"), indent=1)
        meta = json.load(open(f"{H}/runs/_prod_rows/{fit}.json"))
        open(f"{D}/runs.txt", "w").write("\n".join(map(str, meta["runs"])) + "\n")
        shutil.copy(F["lim"], f"{D}/age_limits.json")
        rows = best_table(fit)
        st = rows.loc[rows.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()]
        st = st[["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "ks_statistic"]].rename(
            columns={"ks_statistic": "ks_prod"}).sort_values(["simulation_id", "age_gyr"])
        st.to_csv(f"{D}/start_cells.csv", index=False)
        json.dump({"test": test, "fit": fit, "production_dir": F["dir"], "posterior_fit": F["plit"],
                   "runs": len(meta["runs"]), "ages": meta["ages"], "units": int(len(st)),
                   "change": describe_change(test, base)}, open(f"{D}/test.json", "w"), indent=1)
        log(f"{test} {fit}: {len(st)} (run, age) start cells")


def describe_change(test, base):
    if test == "T1":
        (c0, c1), (m0, m1) = base["ks_window"]
        return f"ks_window F606W [{m0}, {m1}] -> [{round(base['sgb_v'] - T1_DV, 4)}, {m1}] (sgb_v {base['sgb_v']} - {T1_DV})"
    if test == "T5":
        return f"BC table {os.path.basename(base['bc'])} -> per-run MIST table at [M/H] = [Fe/H] + log10(0.638 f + 0.362)"
    if test == "T6":
        return f"observed fit stars: HUGS membership < {T6_CUT} % removed ({T6_MATCH}); n_target = remaining count"
    if test == "T9":
        return (f"BC table {os.path.basename(base['bc'])} -> per-run VandenBerg & Clem (2003) + Sirianni (2005) ACS table "
                f"at the run's [Fe/H], [a/Fe] (Ying's published colour transformation, iso2.f LVCSCOL; t9/)")
    if test == "T8":
        return f"ast_errors {base['ast_errors']} -> independent (per-filter MakeTestCMD bins, frozen option)"
    return ""


def prep_prod():
    """runs/PROD/<FIT> (all production rows of the sampled runs/ages) and runs/PRODLOCAL/<FIT> (3x3 of the start cell)."""
    for fit in ALL_FITS:
        F = FITS[fit]
        rows = best_table(fit)
        meta = json.load(open(f"{H}/runs/_prod_rows/{fit}.json"))
        setup = load_setup_dict(f"{F['dir']}/setup.json")
        s = Setup(**{k: v for k, v in setup.items() if k in Setup.__dataclass_fields__})
        st = rows.loc[rows.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()]
        loc = []
        idx = {}
        for r in st.itertuples():
            idx[(r.simulation_id, round(r.age_gyr, 1))] = grid_index(s.dm, s.ebv, r.distance_modulus, r.extinction_ebv)
        ii = np.abs(s.dm[None, :] - rows.distance_modulus.values[:, None]).argmin(axis=1)
        jj = np.abs(s.ebv[None, :] - rows.extinction_ebv.values[:, None]).argmin(axis=1)
        c = [idx[(a, round(b, 1))] for a, b in zip(rows.simulation_id.values, rows.age_gyr.values)]
        ci, cj = np.array([x[0] for x in c]), np.array([x[1] for x in c])
        near = (np.abs(ii - ci) <= 1) & (np.abs(jj - cj) <= 1)
        for kind, df in (("PROD", rows), ("PRODLOCAL", rows[near])):
            D = f"{H}/runs/{kind}/{fit}"
            os.makedirs(f"{D}/bootstrap", exist_ok=True)
            df.to_csv(f"{D}/combined_2d_ks_results.csv", index=False)
            shutil.copy(f"{F['dir']}/setup.json", f"{D}/setup.json")
            shutil.copy(F["lim"], f"{D}/age_limits.json")
            shutil.copy(f"{F['dir']}/bootstrap_2d_ks_results.csv", f"{D}/bootstrap_2d_ks_results.csv")
            if os.path.exists(f"{F['dir']}/bootstrap/cell.json"):
                shutil.copy(f"{F['dir']}/bootstrap/cell.json", f"{D}/bootstrap/cell.json")
            open(f"{D}/runs.txt", "w").write("\n".join(map(str, meta["runs"])) + "\n")
            log(f"{kind} {fit}: {len(df)} rows")


# ------------------------------------------------------------------------------------------------ descent
def units_of(test):
    out = []
    for fit in TESTS[test]:
        runs = [int(x) for x in open(f"{tdir(test, fit)}/runs.txt").read().split()]
        out += [(fit, r) for r in runs]
    return out


def descend(tc, run, age, d0, e0, s):
    """refine.py's local descent from (d0, e0) under the modified setup; all scored rows."""
    age_yr, make = tc.model(run, age)
    score, rows = {}, []

    def ev(c):
        if c in score:
            return score[c]
        i, j = c
        cat = make(np.random.RandomState(s.crn_seed), s.dm[i], s.ebv[j])
        if cat is None:
            score[c] = np.inf
            return np.inf
        row = tc.ctx.stage3(cat)
        name, a, d, e = label(age_yr, s.dm[i], s.ebv[j], s.name)
        row.update(simulation_id=run, filename=name, age_gyr=a, distance_modulus=d, extinction_ebv=e,
                   file_path="", plot_path="", kde_js=np.nan, kde_rank=-1)
        rows.append(row)
        score[c] = row["ks_statistic"]
        return score[c]

    cur = grid_index(s.dm, s.ebv, d0, e0)
    ev(cur)
    steps = 0
    while True:
        nb = [(cur[0] + di, cur[1] + dj) for di, dj in NBR
              if 0 <= cur[0] + di < len(s.dm) and 0 <= cur[1] + dj < len(s.ebv)]
        best = min(nb, key=ev)
        if score[best] < score[cur]:
            cur, steps = best, steps + 1
        else:
            break
    return rows, steps


def do_unit(tc, test, fit, run, starts, out):
    s = tc.ctx.s
    st = starts[starts.simulation_id == run]
    if SLICE_AGES:                                   # tests: the SLICE_AGES ages with the lowest production KS
        st = st.sort_values("ks_prod").iloc[:SLICE_AGES].sort_values("age_gyr")
    allrows = []
    t0 = time.time()
    for r in st.itertuples():
        rows, steps = descend(tc, run, float(r.age_gyr), r.distance_modulus, r.extinction_ebv, s)
        for x in rows:
            x["start"] = int(abs(x["distance_modulus"] - round(r.distance_modulus, 3)) < 5e-4 and
                             abs(x["extinction_ebv"] - round(r.extinction_ebv, 3)) < 5e-4)
            x["steps"] = steps
        allrows += rows
    df = pd.DataFrame(allrows, columns=KS_COLUMNS + ["start", "steps"])
    tmp = f"{out}.tmp{os.getpid()}"
    df.to_csv(tmp, index=False)
    os.replace(tmp, out)
    log(f"{test} {fit} {run}: {len(st)} ages, {len(df)} cells, {time.time() - t0:.0f} s")


def desc(test, task, ntasks):
    us = units_of(test)
    lo, hi = task * len(us) // ntasks, (task + 1) * len(us) // ntasks
    mine = us[lo:hi]
    log(f"{test} desc task {task}/{ntasks}: units {lo}..{hi - 1} ({len(mine)})")
    tcs, starts = {}, {}
    for fit, run in mine:
        out = f"{tdir(test, fit)}/units/{run}.csv"
        if os.path.exists(out):
            continue
        if fit not in tcs:
            tcs.clear()
            tcs[fit] = TestContext(test, fit, load_setup_dict(f"{tdir(test, fit)}/setup.json"))
            starts[fit] = pd.read_csv(f"{tdir(test, fit)}/start_cells.csv")
        do_unit(tcs[fit], test, fit, run, starts[fit], out)


def merged(test, fit):
    D = tdir(test, fit)
    p = f"{D}/combined_2d_ks_results.csv"
    if os.path.exists(p):
        return pd.read_csv(p)
    runs = [int(x) for x in open(f"{D}/runs.txt").read().split()]
    miss = [r for r in runs if not os.path.exists(f"{D}/units/{r}.csv")]
    if miss:
        raise SystemExit(f"{test} {fit}: {len(miss)} units missing, e.g. {miss[:5]}")
    df = pd.concat([pd.read_csv(f"{D}/units/{r}.csv") for r in runs], ignore_index=True)
    df = df.drop_duplicates(subset=["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    tmp = f"{p}.tmp{os.getpid()}"
    df.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return df


# ------------------------------------------------------------------------------------------------ bootstrap
def boot(test, task, ntasks):
    jobs = [(fit, k) for fit in TESTS[test] for k in range(BOOT_PARTS)]
    for fit, k in jobs[task::ntasks]:
        D = tdir(test, fit)
        if os.path.exists(f"{D}/bootstrap/part_{k:05d}.csv"):
            continue
        df = merged(test, fit)
        lim = {int(a): b for a, b in json.load(open(f"{D}/age_limits.json")).items()}
        df = df[df.age_gyr < df.simulation_id.map(lim) - 1e-6]
        b = df.loc[df.ks_statistic.idxmin()]
        cell = {"simulation_id": int(b.simulation_id), "age_gyr": float(b.age_gyr),
                "distance_modulus": float(b.distance_modulus), "extinction_ebv": float(b.extinction_ebv)}
        tc = TestContext(test, fit, load_setup_dict(f"{D}/setup.json"))
        tc.model(cell["simulation_id"], cell["age_gyr"])          # T5: sets the run's BC table
        t0 = time.time()
        B.run_slice(tc.ctx, D, cell, BOOT_N, k, BOOT_PARTS, resample_ast=True, fresh_reference=True)
        log(f"{test} {fit} bootstrap part {k} at {cell} (KS {b.ks_statistic:.5f}): {time.time() - t0:.0f} s")


# ------------------------------------------------------------------------------------------------ posteriors
def run_plit(D, plit, out, extra=()):
    if os.path.exists(f"{out}/summary.json"):
        return
    cmd = [PY, f"{L}/posterior_lit.py", D, plit, "--out", out, "--no-plots"] + list(extra)
    r = subprocess.run(cmd, capture_output=True, text=True)
    open(f"{out}.log", "w").write(r.stdout + r.stderr)
    if r.returncode:
        raise SystemExit(f"posterior_lit failed for {D}: see {out}.log")


def post(test, task):
    fits = TESTS[test] if test != "PROD" else ALL_FITS
    if task >= len(fits):
        return
    fit = fits[task]
    if test == "PROD":
        for kind in ("PROD", "PRODLOCAL"):
            D = f"{RUNS}/{kind}/{fit}"
            run_plit(D, FITS[fit]["plit"], f"{D}/posterior_lit")
        return
    D = tdir(test, fit)
    merged(test, fit)
    if not os.path.exists(f"{D}/bootstrap_summary.json"):
        rep = B.collect(D)
        if rep["missing"]:
            raise SystemExit(f"{D}: {rep['missing']} bootstrap realisations missing")
    run_plit(D, FITS[fit]["plit"], f"{D}/posterior_lit")


# ------------------------------------------------------------------------------------------------ bookkeeping
def ntasks(test, stage):
    if stage == "desc":
        return {"T1": 300, "T5": 160, "T6": 60, "T8": 300, "T9": 160}[test]
    if stage == "boot":
        return len(TESTS[test]) * BOOT_PARTS
    if stage == "post":
        return len(ALL_FITS) if test == "PROD" else len(TESTS[test])
    raise ValueError(stage)


def check(test, stage):
    bad = []
    fits = TESTS[test] if test != "PROD" else ALL_FITS
    for fit in fits:
        if test == "PROD":
            for kind in ("PROD", "PRODLOCAL"):
                if not os.path.exists(f"{RUNS}/{kind}/{fit}/posterior_lit/summary.json"):
                    bad.append(f"{kind}/{fit}")
            continue
        D = tdir(test, fit)
        runs = [int(x) for x in open(f"{D}/runs.txt").read().split()]
        if stage == "desc":
            bad += [f"{fit}/{r}" for r in runs if not os.path.exists(f"{D}/units/{r}.csv")]
        elif stage == "boot":
            bad += [f"{fit}/part{k}" for k in range(BOOT_PARTS) if not os.path.exists(f"{D}/bootstrap/part_{k:05d}.csv")]
        elif stage == "post":
            if not os.path.exists(f"{D}/posterior_lit/summary.json"):
                bad.append(fit)
    print(f"{test} {stage}: {len(bad)} missing {bad[:10]}")
    sys.exit(1 if bad else 0)


def sandbox(test, fit):
    """Copy runs/<TEST>/<FIT> (setup, age limits, start cells) with its first run only to HYPO_RUNS/<TEST>/<FIT>."""
    src = f"{H}/runs/{test}/{fit}"
    D = tdir(test, fit)
    assert os.path.realpath(D) != os.path.realpath(src), "set HYPO_RUNS to a sandbox root"
    os.makedirs(f"{D}/units", exist_ok=True)
    for f in ("setup.json", "age_limits.json", "test.json"):
        shutil.copy(f"{src}/{f}", f"{D}/{f}")
    st = pd.read_csv(f"{src}/start_cells.csv")
    run = int(st.loc[st.ks_prod.idxmin(), "simulation_id"])            # the run with the best production cell
    open(f"{D}/runs.txt", "w").write(f"{run}\n")
    st[st.simulation_id == run].to_csv(f"{D}/start_cells.csv", index=False)
    print(D, run)


def slice_test(test, fit, run, age):
    """Login-node test: one (run, age) of the real setup, written under runs/_slice/ (never the stage outputs)."""
    D = tdir(test, fit)
    st = pd.read_csv(f"{D}/start_cells.csv")
    st = st[(st.simulation_id == run) & ((st.age_gyr - age).abs() < 1e-6)]
    assert len(st) == 1, st
    t0 = time.time()
    tc = TestContext(test, fit, load_setup_dict(f"{D}/setup.json"))
    t1 = time.time()
    r = st.iloc[0]
    rows, steps = descend(tc, run, age, r.distance_modulus, r.extinction_ebv, tc.ctx.s)
    t2 = time.time()
    df = pd.DataFrame(rows)
    os.makedirs(f"{H}/runs/_slice", exist_ok=True)
    out = f"{H}/runs/_slice/{test}_{fit}_{run}_{age}.csv"
    df.to_csv(out, index=False)
    srt = df.sort_values("ks_statistic")
    info = dict(test=test, fit=fit, run=run, age=age, start=(float(r.distance_modulus), float(r.extinction_ebv)),
                ks_prod_start=float(r.ks_prod), n_cells=len(df), steps=steps, context_s=round(t1 - t0, 1),
                descent_s=round(t2 - t1, 1), per_cell_s=round((t2 - t1) / max(len(df), 1), 2),
                start_ks_test=float(df[(df.distance_modulus - round(r.distance_modulus, 3)).abs() < 5e-4]
                                    [(df.extinction_ebv - round(r.extinction_ebv, 3)).abs() < 5e-4].ks_statistic.iloc[0]),
                best=srt.iloc[0][["distance_modulus", "extinction_ebv", "ks_statistic"]].to_dict(),
                n_observed=int(df.n_observed.iloc[0]), n_simulated=int(df.n_simulated.iloc[0]))
    if test == "T6":
        info.update(t6_dropped=len(tc.ctx.t6_dropped), n_target_before=tc.ctx.t6_n_target_before,
                    n_target=tc.ctx.n_target)
    if os.environ.get("HYPO_SLICE_BOOT"):
        t3 = time.time()
        rows_b = B.realisations(tc.ctx, run, age, float(srt.iloc[0].distance_modulus),
                                float(srt.iloc[0].extinction_ebv), range(2), None, True, True)
        info["boot_s_per_realisation"] = round((time.time() - t3) / 2, 1)
        info["boot_ks"] = [round(x["ks_statistic"], 5) for x in rows_b]
    print(json.dumps(info))
    return info


if __name__ == "__main__":
    cmd, test = sys.argv[1], sys.argv[2]
    if cmd == "rows":                               # login node, one fit per call (< 5 min): hypo_rescore.py rows FIT
        prep_fit_rows(test)
    elif cmd == "prep":
        prep(test)
    elif cmd == "desc":
        desc(test, int(sys.argv[3]), int(sys.argv[4]))
    elif cmd == "boot":
        boot(test, int(sys.argv[3]), int(sys.argv[4]))
    elif cmd == "post":
        post(test, int(sys.argv[3]))
    elif cmd == "check":
        check(test, sys.argv[3])
    elif cmd == "ntasks":
        print(ntasks(test, sys.argv[3]))
    elif cmd == "sandbox":                          # hypo_rescore.py sandbox TEST FIT: one-run copy under HYPO_RUNS
        sandbox(test, sys.argv[3])
    elif cmd == "slice":
        slice_test(test, sys.argv[3], int(sys.argv[4]), float(sys.argv[5]))
    else:
        sys.exit(__doc__)
