#!/usr/bin/env python3
"""Package the good DSEP4 test-set isochrones at 1, 5, 9, 12 and 14 Gyr with their var files (2026-12-03).

Selection (package_selection.csv, from iso/<set>/isochrones.txt): an isochrone is included if
- it is smooth (largest step between neighbouring points < 3 in units of 0.01 dex log Teff / 0.05 dex log L),
  monotonic in initial mass and runs from the lower main sequence to the RGB tip (EEP 1055, pyeep 1.4 = W's EEP
  definition) (status "good"), and
- every track of its set within its mass range (lowest isochrone mass to its highest + 0.05 Msun) is complete
  (complete_tracks): no start-up crash, hung run, numerical early stop or dropped hole (bad_masses.json). Without this,
  isochrones interpolated across failed tracks near the turn-off were smooth but up to 0.11 dex off in log L from the
  tracks (e.g. set 30050 at 9 Gyr, with 0.78-0.82 Msun stopped early).
- its main-sequence points agree with the tracks (below) within 0.005 dex in log Teff and 0.02 dex in log L at worst
  (track_check_ok; set from a first pass of this script: it removed set 30091 at 9 and 12 Gyr, 0.006-0.010 dex in
  log Teff at a few points near 0.5 Msun).

Checks written to the package:
- Monte Carlo: every track of an included set has its 22 var-file values in its DSEP iso header (DSEP writes them only
  with LMonteCarlo on); ALPHAC < 0.005 is set to 0 by DSEP4's mread ("turn off overshoot for stability") and noted.
- Isochrone vs tracks: for main-sequence points (mass < 0.95 x the turn-off mass) of each included isochrone, log Teff
  and log L from the two tracks bracketing the point's initial mass, each interpolated linearly in age to the
  isochrone's age, then linearly in mass; median and maximum differences per isochrone.

Output: package/testset_d4_isochrones/ (README.md, manifest.csv, params.csv, mc_check.csv, isochrone_vs_tracks.csv,
var/var.<set>, isochrones/iso_<set>.txt in MIST format with only the included ages, all_isochrones.csv.gz with the main
columns, provenance/ with the namelists and the DSEP4 source diffs) and package/testset_d4_isochrones.zip.
    package_testset.py"""
import glob
import gzip
import io
import os
import shutil
import subprocess
import sys
import zipfile

import numpy as np
import pandas as pd

E = "/dartfs-hpc/scratch/f007058/emul_W14/testset_d4"
sys.path.insert(0, E)
import build_iso as b                                                   # noqa: E402

AGES = [1.0, 5.0, 9.0, 12.0, 14.0]
OUT = f"{E}/package/testset_d4_isochrones"
COLS = ["EEP", "isochrone_age_yr", "initial_mass", "star_mass", "log_Teff", "log_L", "log_g", "log_R",
        "he_core_mass", "c_core_mass", "center_h1", "center_he4", "surface_h1", "surface_he4", "log_LH", "log_LHe"]


def track(path):
    t = gzip.open(path).read().decode().split("\n")
    n = t[5].split()
    a = np.loadtxt(io.StringIO("\n".join(t[6:])), ndmin=2)
    return {c: a[:, n.index(c)] for c in ("star_age", "log_Teff", "log_L")}


def at_age(tr, age):
    """(log Teff, log L) of a track at age (yr), linear in age; None if outside the track or not monotonic there."""
    ag = tr["star_age"]
    if age < ag[0] or age > ag[-1]:
        return None
    i = np.searchsorted(ag, age)
    i = min(max(i, 1), len(ag) - 1)
    w = (age - ag[i - 1]) / (ag[i] - ag[i - 1])
    return (tr["log_Teff"][i - 1] + w * (tr["log_Teff"][i] - tr["log_Teff"][i - 1]),
            tr["log_L"][i - 1] + w * (tr["log_L"][i] - tr["log_L"][i - 1]))


def main():
    sel = pd.read_csv(f"{E}/package_selection.csv")
    good = sel[(sel.status == "good") & sel.complete_tracks & sel.track_check_ok].copy()
    sets = sorted(good.set.unique())
    P = pd.read_csv(f"{E}/params.csv").set_index("set")
    shutil.rmtree(OUT, ignore_errors=True)
    for d in ("var", "isochrones", "provenance"):
        os.makedirs(f"{OUT}/{d}")

    # Monte Carlo check per set (all tracks of the set)
    mc = []
    for s in sets:
        vv = np.array([float(l.split()[0]) for l in open(f"{E}/var/var.{s}") if l.strip()])
        n_ok = n_alphac = n_bad = 0
        for f in glob.glob(f"{E}/tracks/{s}/iso_m*.fehT.{s}.gz"):
            with gzip.open(f, "rt") as fh:
                names = fh.readline().split()
                hv = np.array(fh.readline().split(), float)
            d = np.abs(hv - vv)
            off = [names[i] for i in np.where(d >= 1e-5)[0]]
            if not off:
                n_ok += 1
            elif off == ["ALPHAC"] and vv[names.index("ALPHAC")] < 0.005 and hv[names.index("ALPHAC")] == 0:
                n_alphac += 1
            else:
                n_bad += 1
        mc.append(dict(set=s, tracks_checked=n_ok + n_alphac + n_bad, match=n_ok, alphac_floor=n_alphac, mismatch=n_bad,
                       nml_LMonteCarlo_all_alpha=True))
    mc = pd.DataFrame(mc)
    assert (mc.mismatch == 0).all(), mc[mc.mismatch > 0]
    mc.to_csv(f"{OUT}/mc_check.csv", index=False)

    # isochrones: per-set MIST files with only the included ages, the combined table, and the track check
    rows, chk = [], []
    for s in sets:
        iso = b.read_iso(f"{E}/iso/{s}/isochrones.txt")
        keep = sorted(good[good.set == s].age.tolist())
        lines = open(f"{E}/iso/{s}/isochrones.txt").read().split("\n")
        head = [l for l in lines[:12] if l.startswith("#")]
        colhdr = [l for l in lines if l.startswith("#") and l[1:].split()[:1] == ["EEP"]][0]
        nums = [l for l in lines if l.startswith("#") and l[1:].split()[:2] == ["1", "2"]][0]
        blocks = []
        trs = {int(os.path.basename(f)[1:5]): track(f) for f in glob.glob(f"{E}/tracks/{s}/m[0-9]*.fehT.{s}.gz")
               if os.path.getsize(f) > 100}
        tm = np.array(sorted(trs))
        for a in keep:
            k = [x for x in iso if abs(x / 1e9 - a) < 1e-6][0]
            d = iso[k]
            ncol = len(d)
            cols = [c for c in colhdr[1:].split()]
            M = np.column_stack([d[c] for c in cols])
            blocks.append((a, M, cols))
            for i in range(len(d["EEP"])):
                rows.append([s] + [d[c][i] for c in COLS])
            # isochrone vs tracks on the main sequence
            ito = int(np.argmax(d["log_Teff"][:np.argmax(d["log_L"])])) if len(d["log_L"]) > 2 else 0
            mto = d["initial_mass"][ito]
            pts = np.where(d["initial_mass"] < 0.95 * mto)[0]
            pts = pts[np.linspace(0, len(pts) - 1, min(40, len(pts))).astype(int)] if len(pts) else pts
            dT, dL = [], []
            for i in pts:
                m = d["initial_mass"][i] * 1000
                j = np.searchsorted(tm, m)
                if j == 0 or j == len(tm):
                    continue
                lo, hi = trs[tm[j - 1]], trs[tm[j]]
                pl, ph = at_age(lo, k), at_age(hi, k)
                if pl is None or ph is None:
                    continue
                w = (m - tm[j - 1]) / (tm[j] - tm[j - 1])
                dT.append(d["log_Teff"][i] - (pl[0] + w * (ph[0] - pl[0])))
                dL.append(d["log_L"][i] - (pl[1] + w * (ph[1] - pl[1])))
            dT, dL = np.abs(dT), np.abs(dL)
            chk.append(dict(set=s, age_gyr=a, ms_points=len(dT), turnoff_mass=round(mto, 4),
                            median_dlogTeff=np.median(dT) if len(dT) else np.nan, max_dlogTeff=dT.max() if len(dT) else np.nan,
                            median_dlogL=np.median(dL) if len(dL) else np.nan, max_dlogL=dL.max() if len(dL) else np.nan))
        # the included age blocks copied verbatim from pyeep's file, under its header with the isochrone count fixed
        txt = open(f"{E}/iso/{s}/isochrones.txt").read().split("\n")
        starts = [i for i, l in enumerate(txt) if l.startswith("# number of EEPs")]
        hdr = txt[:starts[0]]
        out_blocks = []
        for j, i0 in enumerate(starts):
            i1 = starts[j + 1] if j + 1 < len(starts) else len(txt)
            blk = txt[i0:i1]
            first = next(l for l in blk[3:] if l.strip())
            if any(abs(float(first.split()[1]) / 1e9 - a) < 1e-6 for a in keep):
                out_blocks.append(blk)
        assert len(out_blocks) == len(keep), (s, len(out_blocks), keep)
        hdr = [("# number of isochrones = %5d" % len(keep)) if l.startswith("# number of isochrones") else l for l in hdr]
        with open(f"{OUT}/isochrones/iso_{s}.txt", "w") as fh:
            fh.write("\n".join(hdr + [l for blk in out_blocks for l in blk]).rstrip("\n") + "\n")
        shutil.copy(f"{E}/var/var.{s}", f"{OUT}/var/var.{s}")
    pd.DataFrame(rows, columns=["set"] + COLS).to_csv(f"{OUT}/all_isochrones.csv.gz", index=False, float_format="%.8g")
    ck = pd.DataFrame(chk)
    ck.to_csv(f"{OUT}/isochrone_vs_tracks.csv", index=False, float_format="%.6g")

    # manifest and parameters
    man = sel.merge(P.reset_index(), on="set", how="left")
    man["included"] = (man.status == "good") & man.complete_tracks & man.track_check_ok
    man.to_csv(f"{OUT}/manifest.csv", index=False, float_format="%.8g")
    P.loc[sets].to_csv(f"{OUT}/params.csv", float_format="%.8g")

    # provenance: the namelists and the DSEP4 source changes
    os.makedirs(f"{OUT}/provenance/nml")
    for f in ("phys1.low.nml", "phys1medm.nml", "physhighm.nml") + tuple(os.path.basename(x) for x in glob.glob(f"{E}/nml/*_3_DATA.nml")):
        shutil.copy(f"{E}/nml/{f}", f"{OUT}/provenance/nml/")
    D = f"{E}/dsep4_blouin"
    with open(f"{OUT}/provenance/dsep4_changes.diff", "w") as fh:
        for orig, new in (("mread.f90.orig", "src/mread.f90"), ("main.f90.orig", "src/main.f90"), ("starin.f90.orig", "src/starin.f90")):
            fh.write(subprocess.run(["diff", "-u", f"{D}/{orig}", f"{D}/{new}"], capture_output=True, text=True).stdout)
    for f in ("sobol_params.py", "build_iso.py", "run_one.sh"):
        shutil.copy(f"{E}/{f}", f"{OUT}/provenance/")
    shutil.copy(f"{E}/package_README.md", f"{OUT}/README.md")          # the package README (edited by hand)

    # summary numbers for the README
    n_by_age = good.groupby("age").size().to_dict()
    allfive = int((good.groupby("set").size() == 5).sum())
    print(f"{len(good)} isochrones from {len(sets)} sets; by age {n_by_age}; sets with all five ages {allfive}")
    print(f"Monte Carlo: {int(mc.match.sum())} track headers match their var file, {int(mc.alphac_floor.sum())} differ "
          f"only by the ALPHAC < 0.005 floor (sets {mc[mc.alphac_floor > 0].set.tolist()}), 0 mismatches")
    print(f"isochrone vs tracks (main sequence): median |dlogTeff| {ck.median_dlogTeff.median():.2e}, worst max "
          f"{ck.max_dlogTeff.max():.2e}; median |dlogL| {ck.median_dlogL.median():.2e}, worst max {ck.max_dlogL.max():.2e}")
    return good, sets, mc, ck, n_by_age, allfive


if __name__ == "__main__":
    good, sets, mc, ck, n_by_age, allfive = main()
    np.save(f"{E}/package/_summary.npy", dict(n=len(good), nsets=len(sets), by_age=n_by_age, allfive=allfive,
                                              mc_match=int(mc.match.sum()), mc_alphac=int(mc.alphac_floor.sum()),
                                              alphac_sets=mc[mc.alphac_floor > 0].set.tolist(),
                                              ck=dict(mT=float(ck.median_dlogTeff.median()), xT=float(ck.max_dlogTeff.max()),
                                                      mL=float(ck.median_dlogL.median()), xL=float(ck.max_dlogL.max()))),
            allow_pickle=True)
