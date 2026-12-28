#!/usr/bin/env python3
"""4M-star KS refit of every (set, age) of one finished fit (scmd4m.py).

    fit4m.py FITDIR OUT centres            -> OUT/centres.csv from FITDIR_refined/combined_2d_ks_results.csv
    fit4m.py FITDIR OUT worker [--max-hours H]
    fit4m.py FITDIR OUT status [--release]  (release: delete claims of workers no longer in the queue)

centres.csv: per (set, age) the n_obs fit's best cell (lowest KS; the strict posterior's cell). A worker claims sets
(OUT/claims/<run>, mkdir), writes OUT/units/<run>.csv (atomic), and stops claiming after --max-hours.

Per (set, age):
  1. a widened ~4M sCMD at the centre, the fit's crn seed (every cell of the grid used that seed);
  2. lattice: the fit's own (mu, E) lattice (mu 0.01, E 0.001; inside his box) within +-0.03 in mu and +-0.012 in E of
     the centre, scored by shifting the observed stars; if the lattice minimum is >= 0.02 in mu or on the E window's
     edge (and not on the box edge), and its KS is below 0.045, the sCMD is redrawn there and the lattice rescanned (at most 5 draws), so the
     reported minimum is never scored with a shift beyond 0.02 mag in mu (pilot2: shift error <= ~1e-4 there);
  3. fine: mu +-0.01 step 0.0025 and E +-0.001 step 0.0001 around the lattice minimum (a continuous search in effect,
     as Martin's gp_minimize), on the same sCMD.
Columns: run, age, mu0, e0, ks_nobs (the centre), ks4_centre (4M KS at the centre, first draw), draws, mu_c, e_c,
ks4_lat, mu_lat, e_lat, ks4_fine, mu_fine, e_fine, n_box, sec.
"""
import argparse
import os
import socket
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scmd4m as B  # noqa: E402

W_MU, W_E, RECENTRE_MU = 0.03, 0.012, 0.02
HOPELESS = 0.045      # no redraw above this KS: far beyond any cut (M30 n_obs cut 0.025); KS moves ~0.01 per 0.03 in mu
COLS = ["run", "age", "mu0", "e0", "ks_nobs", "ks4_centre", "draws", "mu_c", "e_c", "ks4_lat", "mu_lat", "e_lat",
        "ks4_fine", "mu_fine", "e_fine", "n_box", "sec"]


def centres(fitdir, out):
    src = fitdir.rstrip("/") + "_refined/combined_2d_ks_results.csv"
    g = pd.read_csv(src, usecols=["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "ks_statistic"])
    g = g[np.isfinite(g.ks_statistic)]
    b = g.loc[g.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()]
    b = b.rename(columns={"simulation_id": "run", "age_gyr": "age", "distance_modulus": "mu0", "extinction_ebv": "e0",
                          "ks_statistic": "ks_nobs"}).sort_values(["run", "age"])
    os.makedirs(out, exist_ok=True)
    b[["run", "age", "mu0", "e0", "ks_nobs"]].to_csv(os.path.join(out, "centres.csv"), index=False)
    print(f"{len(b)} (set, age) centres from {src}; {b.run.nunique()} sets")


def scan(big, cum, mu_c, e_c, mus, es):
    K = np.full((len(mus), len(es)), np.inf)
    for i, m in enumerate(mus):
        for j, e in enumerate(es):
            K[i, j] = B.ks_shifted(big, cum, m - mu_c, e - e_c)
    i, j = np.unravel_index(np.argmin(K), K.shape)
    return K, i, j


def unit(big, s, run, age, mu0, e0):
    t = time.time()
    lat_mu, lat_e = s.dm, s.ebv
    mu_lo, mu_hi, e_lo, e_hi = lat_mu.min(), lat_mu.max(), lat_e.min(), lat_e.max()
    mu_c, e_c = mu0, e0
    ks_centre, draws = np.nan, 0
    while True:
        pts = big.draw(run, age, mu_c, e_c)
        draws += 1
        if pts is None or len(pts) < 1000:
            return dict(run=run, age=age, mu0=mu0, e0=e0, ks4_centre=np.inf, draws=draws, mu_c=mu_c, e_c=e_c,
                        ks4_lat=np.inf, ks4_fine=np.inf, n_box=0, sec=time.time() - t)
        cum = B.Cum(pts)
        if draws == 1:
            ks_centre = B.ks_shifted(big, cum, 0.0, 0.0)
        mus = lat_mu[np.abs(lat_mu - mu_c) <= W_MU + 1e-9]
        es = lat_e[np.abs(lat_e - e_c) <= W_E + 1e-9]
        K, i, j = scan(big, cum, mu_c, e_c, mus, es)
        m_b, e_b = mus[i], es[j]
        far_mu = abs(m_b - mu_c) >= RECENTRE_MU - 1e-9 and mu_lo + 1e-9 < m_b < mu_hi - 1e-9
        far_e = abs(e_b - e_c) >= W_E - 1e-9 and e_lo + 1e-9 < e_b < e_hi - 1e-9
        if (far_mu or far_e) and draws < 5 and K[i, j] < HOPELESS:
            mu_c, e_c = m_b, e_b
            continue
        break
    ks_lat = K[i, j]
    fm = np.arange(m_b - 0.01, m_b + 0.01 + 1e-9, 0.0025)
    fe = np.arange(e_b - 0.001, e_b + 0.001 + 1e-9, 0.0001)
    fm = fm[(fm >= mu_lo - 1e-9) & (fm <= mu_hi + 1e-9)]
    fe = fe[(fe >= e_lo - 1e-9) & (fe <= e_hi + 1e-9)]
    F, a, b = scan(big, cum, mu_c, e_c, fm, fe)
    ks_f, n_box = B.ks_shifted(big, cum, fm[a] - mu_c, fe[b] - e_c, return_n=True)
    if ks_lat < F[a, b]:                       # the fine grid contains the lattice point; keep the lower in any case
        ks_f, mf, ef = ks_lat, m_b, e_b
    else:
        mf, ef = fm[a], fe[b]
    return dict(run=run, age=age, mu0=mu0, e0=e0, ks4_centre=ks_centre, draws=draws, mu_c=mu_c, e_c=e_c,
                ks4_lat=ks_lat, mu_lat=m_b, e_lat=e_b, ks4_fine=ks_f, mu_fine=mf, e_fine=ef, n_box=n_box,
                sec=time.time() - t)


def worker(fitdir, out, max_hours):
    t0 = time.time()
    me = f"{os.environ.get('SLURM_ARRAY_JOB_ID', 'local')}_{os.environ.get('SLURM_ARRAY_TASK_ID', os.getpid())}"
    log = lambda m: print(f"{time.strftime('%F %T')} [{me}] {m}", flush=True)
    s, ctx = B.load(fitdir)
    big = B.Big(ctx)
    c = pd.read_csv(os.path.join(out, "centres.csv"))
    runs = np.array(sorted(c.run.unique()))
    rng = np.random.default_rng(abs(hash(me)) % 2**32)
    os.makedirs(os.path.join(out, "units"), exist_ok=True)
    os.makedirs(os.path.join(out, "claims"), exist_ok=True)
    log(f"start on {socket.gethostname()}: {len(runs)} sets, n_obs {len(big.obs)}, q {big.q}")
    for run in rng.permutation(runs):
        if time.time() - t0 > max_hours * 3600:
            log("max hours reached")
            break
        dst = os.path.join(out, "units", f"{run}.csv")
        cl = os.path.join(out, "claims", str(run))
        if os.path.exists(dst):
            continue
        try:
            os.mkdir(cl)
        except FileExistsError:
            continue
        open(os.path.join(cl, "owner"), "w").write(f"{me} {socket.gethostname()} {time.time():.0f}\n")
        rows = []
        tr = time.time()
        for r in c[c.run == run].itertuples():
            try:
                rows.append(dict(unit(big, s, int(r.run), float(r.age), float(r.mu0), float(r.e0)), ks_nobs=r.ks_nobs))
            except Exception as e:                         # recorded, never silent
                log(f"{run} {r.age}: {type(e).__name__}: {e}")
                rows.append(dict(run=int(r.run), age=float(r.age), mu0=r.mu0, e0=r.e0, ks_nobs=r.ks_nobs, sec=-1))
        pd.DataFrame(rows).reindex(columns=COLS).to_csv(dst + ".tmp", index=False)
        os.replace(dst + ".tmp", dst)
        d = pd.DataFrame(rows)
        log(f"{run}: {len(rows)} ages in {time.time() - tr:.0f} s; draws {d.draws.sum():.0f}; best 4M {d.ks4_lat.min():.5f} "
            f"(n_obs {d.ks_nobs.min():.5f})")
    log(f"done in {time.time() - t0:.0f} s")


def status(out, release):
    import subprocess
    c = pd.read_csv(os.path.join(out, "centres.csv"))
    runs = set(c.run.unique())
    done = {int(f[:-4]) for f in os.listdir(os.path.join(out, "units")) if f.endswith(".csv")} if os.path.isdir(
        os.path.join(out, "units")) else set()
    cl = os.listdir(os.path.join(out, "claims")) if os.path.isdir(os.path.join(out, "claims")) else []
    q = subprocess.run(["squeue", "-u", "f007058", "-h", "-o", "%i"], capture_output=True, text=True).stdout.split()
    open_cl = [k for k in cl if int(k) not in done]
    stale = []
    for k in open_cl:
        own = open(os.path.join(out, "claims", k, "owner")).read().split()[0] if os.path.exists(
            os.path.join(out, "claims", k, "owner")) else ""
        if own not in q:
            stale.append(k)
    print(f"sets {len(runs)}, done {len(done & runs)}, open claims {len(open_cl)}, stale {len(stale)}")
    if release:
        import shutil
        for k in stale:
            shutil.rmtree(os.path.join(out, "claims", k), ignore_errors=True)
        print(f"released {len(stale)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("fitdir"); ap.add_argument("out"); ap.add_argument("cmd")
    ap.add_argument("--max-hours", type=float, default=3.0); ap.add_argument("--release", action="store_true")
    a = ap.parse_args()
    if a.cmd == "centres":
        centres(a.fitdir, a.out)
    elif a.cmd == "worker":
        worker(a.fitdir, a.out, a.max_hours)
    elif a.cmd == "status":
        status(a.out, a.release)
