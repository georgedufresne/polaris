#!/usr/bin/env python3
"""The real fine-mass DSEP4 isochrones (pyeep) miss their own tracks on the main sequence above 14 Gyr (pyeep isochrone -
track M606 at the track masses: 0.000 at 12-14 Gyr, -0.029 at 15, -0.082 at 16; see_it.py / the session check). This
rebuilds each isochrone's main sequence directly from the 52 tracks and rescores it against the M30 data.
  pyeep    the pyeep isochrone as built (masses, log L, log Teff, log g), through the M30 cluster V&C table (as M30_D4F)
  tracks   the same isochrone, every point with mass below (turnoff mass - 0.005) replaced by the tracks evaluated at the age
           (log L, log Teff, log g interpolated in age along each track, then smoothly in mass (PCHIP) across the
           fine tracks: 0.01 Msun apart from 0.66 to 0.82); points above that kept from pyeep, which matches the tracks
           there (0.71-0.73 Msun at 16 Gyr: 0.000-0.007 mag)
Scoring: the frozen production code, M30_D4F setup (Ying's box, ridge cut, Ying's colours), isochrones read through the
dsep path (mass, F606W, F606W-F814W written by this script); best cell over mu 14.56-14.96 (0.04) x E 0-0.06 (0.01), then
mu 0.01 x E 0.001 around the 3 best. Ages 12-17 Gyr.
  noseam   as tracks, but the 0.69/0.70 Msun physics-switch brightness step (FreeEOS below, the other EOS above;
           +0.023 mag at 12 Gyr, +0.077 at 16) removed by relabelling the low-mass tracks' masses (same locus)
  medm     as tracks, with 0.60-0.69 Msun rerun without the low-mass physics switch (run_d4medm.batch); the decisive
           seam-free real-track version
    trackfix.py RUN -> trackfix_<RUN>.csv"""
import gzip, json, os, sys, time
import numpy as np, pandas as pd
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"; F = f"{E8}/lit_fits/fits"
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code"); sys.path.insert(0, f"{E8}/lit_fits/hypo/code")
from feat import BCTable, mags                                       # noqa: E402
from isochronetoolbox.scmd import Setup, context                      # noqa: E402
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); D = "/dartfs-hpc/scratch/f007058/ying8_d4mc/M30_fine"
AGES = (12.0, 13.0, 14.0, 15.0, 16.0, 17.0)
run = int(sys.argv[1])
js = json.load(open(f"{F}/M30_D4F/setup.json"))
bc = BCTable(js["bc"])                                     # the fit's own colour table (cluster V&C), so only the masses/L/T change


def tracks():
    out = {}
    for f in sorted(os.listdir(f"{D}/tracks/{run}")):
        if not f.startswith("iso_m") or not f.endswith(".gz"):
            continue
        m = int(f[5:9]) / 1000
        a = np.array([[float(x) for x in l.split()[:5]] for l in gzip.open(f"{D}/tracks/{run}/{f}", "rt")
                      if l.strip() and not l.lstrip().startswith("#") and len(l.split()) == 12 and l.split()[0][0].isdigit()])
        out[m] = a                                          # age, logT, logg, logL, logR
    return dict(sorted(out.items()))


TR = tracks()
# medm: the same tracks with 0.60-0.69 Msun replaced by reruns without the low-mass physics switch (run_d4_one_medm.sh), so the
# whole fit window uses one physics namelist; FreeEOS tracks below 0.60 kept (their switch falls far below the fit window)
MD = f"/dartfs-hpc/scratch/f007058/ying8_d4mc/M30_fine_medm/tracks/{run}"
TRM = None
if os.path.isdir(MD):
    TRM = {m: a for m, a in TR.items() if not (0.595 < m < 0.695)}
    for f in sorted(os.listdir(MD)):
        if f.startswith("iso_m") and f.endswith(".gz"):
            a = np.array([[float(x) for x in l.split()[:5]] for l in gzip.open(f"{MD}/{f}", "rt")
                          if l.strip() and not l.lstrip().startswith("#") and len(l.split()) == 12 and l.split()[0][0].isdigit()])
            if len(a) > 10:
                TRM[int(f[5:9]) / 1000] = a
    TRM = dict(sorted(TRM.items()))


def at_age(age, T=None):
    ms, vals = [], []
    for m, a in (T or TR).items():
        if age * 1e9 > a[:, 0].max():
            continue
        k = np.searchsorted(a[:, 0], age * 1e9); f = (age * 1e9 - a[k - 1, 0]) / (a[k, 0] - a[k - 1, 0])
        ms.append(m); vals.append(a[k - 1, 1:4] + f * (a[k, 1:4] - a[k - 1, 1:4]))
    return np.array(ms), np.array(vals)                    # columns logT, logg, logL


def write(path, blocks):
    with open(path, "w") as fh:
        for age, m, v, c in blocks:
            fh.write(f"#NPTS {len(m)}\n#{len(m)} 1.0 0.0 {age * 1000:.0f}.\n# EEP Mass F606W F606W-F814W\n")
            for k, (a, b, d) in enumerate(zip(m, v, c), 1):
                fh.write(f"{k} {a:.8f} {b:.5f} {d:.5f}\n")


iso = read_isochrones(f"{D}/iso/{run}/isos/isochrones_example.txt")
B = {"pyeep": [], "tracks": []}
from scipy.interpolate import PchipInterpolator
for age in AGES:
    t, rows = select_age(iso, age, True)
    if abs(t - age * 1e9) > 1e6:
        continue
    q = rows[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy()
    q = q[np.argsort(q[:, 0])]
    m0, v0, c0 = (np.asarray(x) for x in mags(q, bc))
    i = int(np.argmin(np.where(m0 < 1.2, c0, 9))); mto = m0[i]
    B["pyeep"].append((age, m0, v0, c0))
    tm, tv = at_age(age)
    fix = q.copy(); sel = q[:, 0] < mto - 0.005
    inside = sel & (q[:, 0] >= tm.min()) & (q[:, 0] <= tm.max())
    from scipy.interpolate import PchipInterpolator      # smooth in mass: linear joins put a kink in M606(mass), and so a
    fix[inside, 1] = PchipInterpolator(tm, tv[:, 2])(q[inside, 0])   # step in the star counts, at every track mass
    fix[inside, 2] = PchipInterpolator(tm, tv[:, 0])(q[inside, 0])
    fix[inside, 3] = PchipInterpolator(tm, tv[:, 1])(q[inside, 0])
    m1, v1, c1 = (np.asarray(x) for x in mags(fix, bc))
    B["tracks"].append((age, m1, v1, c1))
    # noseam: measure the step at 0.695 Msun (quadratic in mass on each side: 0.66-0.69 and 0.70 .. turnoff - 0.006), convert
    # it to a mass shift dm = step / |dM606/dm| and relabel every track below 0.695 by dm; then rebuild as for "tracks"
    _, tv6, _ = (np.asarray(x) for x in mags(np.column_stack([tm, tv[:, 2], tv[:, 0], tv[:, 1]]), bc))
    lo = (tm > 0.655) & (tm < 0.695); hi = (tm > 0.695) & (tm < mto - 0.006)
    if lo.sum() >= 3 and hi.sum() >= 2:
        fl = np.polyfit(tm[lo], tv6[lo], 2); fh = np.polyfit(tm[hi], tv6[hi], min(2, int(hi.sum()) - 1))
        step = np.polyval(fh, 0.695) - np.polyval(fl, 0.695)
        slope = np.polyval(np.polyder(fl), 0.695)                 # mag per Msun (negative)
        dm = step / slope                                         # shift the low-mass masses so the two sides meet
        tm2 = np.where(tm < 0.695, tm + dm, tm)
        o = np.argsort(tm2); tm2, tv2 = tm2[o], tv[o]
        keep = np.r_[True, np.diff(tm2) > 1e-6]; tm2, tv2 = tm2[keep], tv2[keep]
        ns = q.copy(); ins = sel & (q[:, 0] >= tm2.min()) & (q[:, 0] <= tm2.max())
        ns[ins, 1] = PchipInterpolator(tm2, tv2[:, 2])(q[ins, 0]); ns[ins, 2] = PchipInterpolator(tm2, tv2[:, 0])(q[ins, 0])
        ns[ins, 3] = PchipInterpolator(tm2, tv2[:, 1])(q[ins, 0])
        m2, v2, c2 = (np.asarray(x) for x in mags(ns, bc))
        B.setdefault("noseam", []).append((age, m2, v2, c2))
    if TRM is not None:
        tm3, tv3 = at_age(age, TRM)
        md = q.copy(); ins3 = sel & (q[:, 0] >= tm3.min()) & (q[:, 0] <= tm3.max())
        md[ins3, 1] = PchipInterpolator(tm3, tv3[:, 2])(q[ins3, 0]); md[ins3, 2] = PchipInterpolator(tm3, tv3[:, 0])(q[ins3, 0])
        md[ins3, 3] = PchipInterpolator(tm3, tv3[:, 1])(q[ins3, 0])
        m3, v3, c3 = (np.asarray(x) for x in mags(md, bc))
        B.setdefault("medm", []).append((age, m3, v3, c3))
        print(f"{age:4.1f} Gyr: switch step {step:+.3f} mag -> mass shift {dm:+.4f} Msun for the tracks below 0.695", flush=True)
os.makedirs(f"{HERE}/trackfix", exist_ok=True)
for k, b in B.items():
    write(f"{HERE}/trackfix/{k}.{run}", b)
rec = []
for k in [k for k in ("pyeep", "tracks", "noseam", "medm") if k in B]:
    S = Setup(**{a: b for a, b in dict(js, iso=f"{HERE}/trackfix/{k}.{{run}}", iso_format="dsep").items() if a in Setup.__dataclass_fields__})
    ctx = context(S)
    for age in AGES:
        t0 = time.time()
        try:
            _, make = ctx.model(run, age)
        except Exception as ex:                                    # noqa: BLE001
            print(k, age, "no isochrone", repr(ex)[:60]); continue
        sc = lambda mu, e: ctx.stage3(c)["ks_statistic"] if (c := make(np.random.RandomState(S.crn_seed), float(mu), float(e))) is not None else 9.0
        seen = {(float(mu), float(e)): sc(mu, e) for mu in np.round(np.arange(14.56, 14.961, 0.04), 3) for e in np.round(np.arange(0, 0.0601, 0.01), 4)}
        for (mu0, e0), _ in sorted(seen.items(), key=lambda kv: kv[1])[:3]:
            for mu in np.round(np.arange(mu0 - 0.02, mu0 + 0.0201, 0.01), 3):
                for e in np.round(np.arange(max(0, e0 - 0.005), e0 + 0.00501, 0.001), 4):
                    seen.setdefault((float(mu), float(e)), sc(mu, e))
        (bm, be), bk = min(seen.items(), key=lambda kv: kv[1])
        rec.append(dict(run=run, variant=k, age=age, ks=bk, mu=bm, E=be))
        print(f"{k:6s} {age:4.1f}: best KS {bk:.5f} at mu {bm}, E {be} ({time.time() - t0:.0f}s)", flush=True)
        pd.DataFrame(rec).to_csv(f"{HERE}/trackfix_{run}.csv", index=False)
