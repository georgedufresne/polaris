"""A6 audit: is an isochrone block safe for the sCMD sampler (sort by initial mass, linear interpolation of F606W and
F814W in mass, masses drawn between the lowest and highest mass whose F606W lies within the KS window +- pad)?
For each (run, age): points in the sampled mass range, unique masses, the longest run of identical masses (a plateau
cannot be populated by the sampler) and the CMD length it spans, the largest CMD jump between mass-adjacent points,
mass reversals in file order, NaN photometry.  Read-only on all inputs.
usage: iso_sanity.py FORMAT ISO_PATTERN BC_NPZ MU WLO WHI RUNSFILE AGES [NRUNS]
  FORMAT: mist (pyeep / any MIST file read whole), w (fixed-width W file, binary-searched), dsep (Ying ying_cmd)
  MU: apparent F606W modulus used to make the window absolute; WLO, WHI: apparent KS window; pad 1 mag as the fits."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import BCTable, ISO_COLUMNS, read_dsep   # noqa: E402

fmt, pat, bcf, mu, wlo, whi, runsf, ages = sys.argv[1:9]
nruns = int(sys.argv[9]) if len(sys.argv) > 9 else 10 ** 9
mu, wlo, whi = float(mu), float(wlo), float(whi)
ages = [float(a) for a in ages.split(",")]
BC = BCTable(bcf) if fmt != "dsep" else None
PAD = 1.0


def w_block(path, age):
    with open(path, "rb") as fh:
        hdr = 0
        for line in fh:
            if not line.startswith(b"#"):
                break
            hdr += len(line)
        rl = len(line)
        n = (os.path.getsize(path) - hdr) // rl
        t = age * 1e9

        def age_at(i):
            fh.seek(hdr + i * rl)
            return float(fh.read(rl)[29:57])

        def first(pred):
            lo, hi = 0, n
            while lo < hi:
                mid = (lo + hi) // 2
                if pred(age_at(mid)):
                    hi = mid
                else:
                    lo = mid + 1
            return lo
        a, b = first(lambda x: x >= t * (1 - 1e-6)), first(lambda x: x > t * (1 + 1e-6))
        fh.seek(hdr + a * rl)
        d = np.loadtxt(fh.read((b - a) * rl).decode().splitlines(), usecols=(0, 2, 7, 10, 12))
    return pd.DataFrame({"EEP": d[:, 0], "initial_mass": d[:, 1], "log_L": d[:, 2], "log_Teff": d[:, 3], "log_g": d[:, 4]})


_cache = {}


def mist_block(path, age):
    if path not in _cache:
        _cache.clear()
        df = pd.read_csv(path, sep=r"\s+", comment="#", header=None, names=ISO_COLUMNS)
        _cache[path] = df
    df = _cache[path]
    a = np.unique(df.isochrone_age_yr)
    a0 = a[np.argmin(abs(a - age * 1e9))]
    if abs(a0 - age * 1e9) > 1e6:
        return None
    return df[df.isochrone_age_yr == a0]


def phot(path, age):
    if fmt == "dsep":
        d = read_dsep(path)
        a = np.unique(d.isochrone_age_yr)
        if not len(a):
            return None
        a0 = a[np.argmin(abs(a - age * 1e9))]
        if abs(a0 - age * 1e9) > 1e6:
            return None
        b = d[d.isochrone_age_yr == a0]
        return b.initial_mass.values, b.F606W.values, b.F814W.values
    b = w_block(path, age) if fmt == "w" else mist_block(path, age)
    if b is None or not len(b):
        return None
    m = BC.absolute(b)
    return b.initial_mass.values, m["F606W"], m["F814W"]


runs = [int(x) for x in open(runsf).read().split()][:nruns]
lo, hi = wlo - mu - PAD, whi - mu + PAD
print(f"# {fmt} {pat} mu {mu} window abs F606W {lo:.2f}..{hi:.2f} (incl. pad); {len(runs)} runs; ages {ages}")
print("run age npts nuniq maxplateau plateau_dV plateau_dC maxjump_dV maxjump_dC rev_fileorder nnan")
rows = []
for r in runs:
    p = pat.format(run=r)
    for age in ages:
        res = phot(p, age)
        if res is None:
            print(f"{r} {age} MISSING")
            continue
        m, v, i = res
        c = v - i
        nnan = int(np.sum(~np.isfinite(v) | ~np.isfinite(i)))
        rev = int(np.sum(np.diff(m) < 0))
        o = np.argsort(m, kind="mergesort")
        ms, vs, cs = m[o], v[o], c[o]
        win = np.where((vs >= lo) & (vs <= hi))[0]
        if not len(win):
            print(f"{r} {age} NOWINDOW")
            continue
        a, b = win[0], win[-1]
        ms, vs, cs = ms[a:b + 1], vs[a:b + 1], cs[a:b + 1]
        # plateaus of identical masses
        best, bdv, bdc, k = 1, 0.0, 0.0, 0
        while k < len(ms):
            j = k
            while j + 1 < len(ms) and ms[j + 1] == ms[k]:
                j += 1
            if j - k + 1 > best:
                best = j - k + 1
                bdv = float(np.nanmax(vs[k:j + 1]) - np.nanmin(vs[k:j + 1]))
                bdc = float(np.nanmax(cs[k:j + 1]) - np.nanmin(cs[k:j + 1]))
            k = j + 1
        dv, dc = np.abs(np.diff(vs)), np.abs(np.diff(cs))
        rows.append((r, age, len(ms), len(np.unique(ms)), best, bdv, bdc, np.nanmax(dv) if len(dv) else 0,
                     np.nanmax(dc) if len(dc) else 0, rev, nnan))
        print("%d %.1f %d %d %d %.4f %.4f %.4f %.4f %d %d" % rows[-1], flush=True)
R = pd.DataFrame(rows, columns="run age npts nuniq maxplateau plateau_dV plateau_dC maxjump_dV maxjump_dC rev nnan".split())
if len(R):
    print("# summary: blocks %d; npts median %d (min %d); blocks with plateau>1: %d (max %d pts, max dV %.4f, max dC %.4f); "
          "max jump dV %.4f dC %.4f (median %.4f, %.4f); blocks with mass reversals in file order: %d; NaN blocks: %d" % (
              len(R), R.npts.median(), R.npts.min(), int((R.maxplateau > 1).sum()), R.maxplateau.max(), R.plateau_dV.max(),
              R.plateau_dC.max(), R.maxjump_dV.max(), R.maxjump_dC.max(), R.maxjump_dV.median(), R.maxjump_dC.median(),
              int((R.rev > 0).sum()), int((R.nnan > 0).sum())))
