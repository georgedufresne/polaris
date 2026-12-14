#!/usr/bin/env python3
"""T9: VandenBerg & Clem + Sirianni ACS BC tables (Ying's published colour transformation, iso2.f LVCSCOL) in the npz
layout of isochronetoolbox.scmd.model.BCTable (points = (Teff, log g), bc[:, 0] F606W, bc[:, 1] F814W, mag = Mbol - bc).
  make_vcs_bc.py FEH AFE [OUT]   one table (FEH, AFE as passed to his COLOR_INIT/GET_MAGS: he passes the isochrone's
                                 [Fe/H] (from Z) and [a/Fe]; the V&C [Fe/H] used is FEH + 0.5 AFE)
  make_vcs_bc.py runs FIT...     tables for the sampled runs of hypo/runs/T9/<FIT> (FeH, alphafe of each var file, rounded
                                 to 0.01) -> t9/bc/bc_vcs_feh<..>_afe<..>.npz, t9/vcs_runs.csv
Grid: log Teff 3.45-3.92 (0.0025), log g -0.5..5.5 (0.05); where the V&C tables return no value (|BC| > 5, colour
jumps) or above log g 5.0, the BCs of the nearest valid log g of the same Teff are used. Coverage of the isochrones is checked by t9/check_vcs.py."""
import os, subprocess, sys
import numpy as np, pandas as pd
T9 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo/t9"


def table(feh, afe):
    r = subprocess.run([f"{T9}/vcsbc"], input=f"{feh} {afe}\n", capture_output=True, text=True, cwd=f"{T9}/run")
    rows = [l.split() for l in r.stdout.splitlines() if l.strip() and not l.strip().startswith("reading")]
    a = np.array([[float(x) for x in l] for l in rows if len(l) == 4 and "*" not in "".join(l)])
    tl, g, b6, b8 = a.T
    ok = (np.abs(b6) < 5) & (np.abs(b8) < 5) & (g <= 5.0 + 1e-9)     # V&C extrapolates wildly above log g 5
    # V&C tables are defined on a Teff-dependent log g range; outside it the routine extrapolates or returns junk:
    # a point is valid if its colour is within 0.15 of the median colour of its Teff column's valid points; invalid
    # points (incl. log g > 5.0) take the BCs of the nearest valid log g of the same Teff column, so the table is a full
    # rectangle (BCTable's Delaunay hull covers every isochrone point; the clamped regions are M606 > 9 or off-isochrone)
    col = b6 - b8
    keep = np.ones(len(tl), bool)
    for t in np.unique(tl):
        c = np.flatnonzero(tl == t)
        s = c[ok[c]]
        if len(s) < 3:
            keep[c] = False
            continue
        med = np.median(col[s])
        v = s[np.abs(col[s] - med) < 0.15]
        if len(v) < 3:
            keep[c] = False
            continue
        bad = np.setdiff1d(c, v)
        if len(bad):
            near = v[np.abs(g[v][None, :] - g[bad][:, None]).argmin(axis=1)]
            b6[bad], b8[bad] = b6[near], b8[near]
    return dict(points=np.column_stack([10 ** tl[keep], g[keep]]), bc=np.column_stack([b6[keep], b8[keep]]),
                bands=np.array(["F606W", "F814W"]), feh=np.float64(feh + 0.5 * afe), av=np.float64(0.0), rv=np.float64(3.1),
                vcs_feh=np.float64(feh), vcs_afe=np.float64(afe))


if __name__ == "__main__":
    os.makedirs(f"{T9}/bc", exist_ok=True)
    if sys.argv[1] != "runs":
        feh, afe = float(sys.argv[1]), float(sys.argv[2])
        out = sys.argv[3] if len(sys.argv) > 3 else f"{T9}/bc/bc_vcs_feh{feh:+.2f}_afe{afe:+.2f}.npz"
        t = table(feh, afe)
        np.savez(out, **t)
        print(out, len(t["points"]))
    else:
        sys.path.insert(0, f"{T9}/../code")
        from hypo_rescore import FITS, read_var
        rec = []
        for fit in sys.argv[2:]:
            for r in open(f"{T9}/../runs/T9/{fit}/runs.txt").read().split():
                v = read_var(FITS[fit]["var"].format(run=int(r)))
                rec.append(dict(fit=fit, run=int(r), feh=round(v["FeH"], 2), afe=round(v["alphafe"], 2)))
        df = pd.DataFrame(rec)
        df.to_csv(f"{T9}/vcs_runs.csv", index=False)
        n = 0
        for (feh, afe), _ in df.groupby(["feh", "afe"]):
            p = f"{T9}/bc/bc_vcs_feh{feh:+.2f}_afe{afe:+.2f}.npz"
            if not os.path.exists(p):
                np.savez(p, **table(feh, afe)); n += 1
        print(f"{len(df)} runs, {df.groupby(['feh', 'afe']).ngroups} tables ({n} new)")
