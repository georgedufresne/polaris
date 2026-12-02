#!/usr/bin/env python3
"""Isochrones from one set of DSEP4 tracks with pyeep 1.4 (2026-12-02): the refreshed isochrone builder of testset_d4.

Replaces the bash/heredoc builders (tuc_dsep4_batch/build_tuc_d4_iso.sh, scmd_tb/tuc_d4v2_build/build_tuc_d4_iso_v2.sh):
- pyeep 1.4 (isochrone-toolbox origin/main 8dfe850, exported read-only to ./isochrone-toolbox_8dfe850): the EEP
  definition W v1.4 was trained on (run/input_dsee_v14.nml + input_dsee_v14.eep: ZAMS 202, X_c ladder, TAMS 454, RGBBase
  626 for red giants, log(L_He/L) = -4 and -2 rungs, RGB tip 1055; curvature-weighted secondary EEPs), so the test
  isochrones carry W's EEP numbers;
- one control directory per build (pyeep reads input.nml, input.format and the EEP file from the working directory);
- isochrone interpolation chosen with --interp: "cubic" (default) = Dotter (2016) section 3.2 as in MIST, Steffen
  monotonic cubic in age->mass and mass->columns, smoothing of each EEP's age-mass relation and pool-adjacent-violators
  monotonic initial mass; "linear" = pyeep 1.4's shipped &iso_controls (linear, no smoothing, no PAV);
- DSEP4's MESA-format histories write the linear hydrogen- and helium-burning luminosities (hlum, helum in Lsun;
  dsep4 src/wrtout.f90) under the column names log_LH and log_LHe. pyeep 1.4 places its helium rungs at
  log(L_He/L) = -4 and -2 from those columns, so the builder converts both to log10 (values <= 0 -> -99, MESA's floor)
  before tagging (fix_dsep4_lum); without it every EEP track stopped at the TAMS;
- tracks that end early leave holes in mass (e.g. 0.56 Msun stopping at EEP 246 between 0.52 and 0.60 that reach 262
  and 286), and Dotter's method needs the tracks defining an EEP to be contiguous in mass, so isochrones broke off at
  such holes (the reason for the old builders' patch_lower_ms.py). A track whose last EEP is below both neighbours'
  (repeated until none is left) is dropped from the isochrones and listed in checks.json;
- pyeep (as MIST's make_iso) drops from every EEP any track above very_low_mass_limit (0.5 Msun) that does not reach
  the last EEP. Tracks that end on the main sequence only because the run stopped at its age limit (DSEP4 endage) are
  complete for their age, so very_low_mass_limit (&iso_controls only) is set per set to the heaviest track whose last
  model is within 1 % of the age limit (--age-limit, default 21 Gyr; 18 Gyr for the old 47 Tuc runs). Without it the
  0.6-0.8 Msun tracks were dropped and the isochrones lost their upper main sequence above about 7 Gyr;
- the RGB tip: pyeep 1.4 puts EEP 1055 at log(L_He/L) = -2, and DSEP's Monte Carlo branch stops a giant at exactly that
  point ("triple-alpha luminosity reached 1% of total"). The last saved model lands a hair above or below -2 by chance
  (47 Tuc prototype: -1.995 to -2.020), so pyeep found the tip in only 4 of 17 giants. For a track that ended this way
  (final log(L_He/L) within TIP_WINDOW = 0.05 dex below -2, He core >= 0.40 Msun) the final model's log_LHe is set to
  log_L - 2 (+1e-9), which places EEP 1055 on it; nothing else changes (the final model is the brightest point of every
  such track). Isochrones then run to the tip (MAX_EEP = 1055). Earlier versions stopped at EEP 1017, 0.026 dex in
  log L below the tip;
- checks written next to the output (checks.json) instead of a patch step: per age, the number of points, the EEP range,
  the lowest and highest initial mass, monotonic mass, the largest jump between neighbouring points in (log Teff,
  log L), and whether the isochrone reaches the RGB (max log L > 2).

    build_iso.py SET [--tracks DIR] [--pattern GLOB] [--var FILE] [--out DIR] [--interp cubic|linear]
                     [--ages MIN MAX N] [-j N]
Defaults: tracks/<SET>/m*.gz, var/var.<SET>, iso/<SET>/, cubic, 1.0-14.0 Gyr in 131 steps (0.1 Gyr).
Output: <out>/isochrones.txt (MIST format, pyeep's writer), <out>/checks.json, <out>/build.log; the work directory
(work/iso_<SET>_<interp>/) is removed on success unless --keep."""
import argparse
import glob
import gzip
import json
import os
import re
import shutil
import subprocess
import sys

import numpy as np

E = "/dartfs-hpc/scratch/f007058/emul_W14/testset_d4"
PYEEP = f"{E}/isochrone-toolbox_8dfe850/pyeep"
GETZ = "/dartfs-hpc/scratch/f007058/M15/dsep4/env/run/gs98getz"
ISO_COLS = ("initial_mass", "log_Teff", "log_L")


MAX_EEP = 1055
TIP_WINDOW = 0.05


def nml_with(interp, vlm):
    """input.nml for this build: pyeep 1.4's input_dsee_v14.nml, &iso_controls set for the chosen interpolation and
    the isochrones stopped at MAX_EEP."""
    s = open(f"{PYEEP}/run/input_dsee_v14.nml").read()
    vals = {"cubic": {"do_smooth": ".true.", "do_PAV": ".true.", "do_linear_interpolation": ".false."},
            "linear": {"do_smooth": ".false.", "do_PAV": ".false.", "do_linear_interpolation": ".true."}}[interp]
    vals = dict(vals, set_max_eep_number=".true.", new_max_eep_number=str(MAX_EEP))
    for k, v in vals.items():
        s, n = re.subn(rf"(?m)^(\s*{k}\s*=\s*)\S+", rf"\g<1>{v}", s)
        assert n == 1, (k, n)
    i = s.index("&iso_controls")                            # very_low_mass_limit in &iso_controls only
    j = s.index("/", i)
    block = s[i:j]
    if re.search(r"(?m)^\s*very_low_mass_limit\s*=", block):
        block = re.sub(r"(?m)^(\s*very_low_mass_limit\s*=\s*)\S+", rf"\g<1>{vlm:.4f}", block)
    else:
        block = block.rstrip() + f"\n\n   very_low_mass_limit = {vlm:.4f}\n\n"
    return s[:i] + block + s[j:]


def read_iso(path):
    """{age_yr: dict(col -> array)} from pyeep's MIST-format isochrone file."""
    out, cols, block = {}, None, []
    for line in open(path):
        if line.startswith("#"):
            t = line[1:].split()
            if t and t[0] == "EEP":
                cols = t
            continue
        if not line.strip():
            continue
        block.append(line.split())
    a = np.array(block, dtype=float)
    ia = cols.index("isochrone_age_yr")
    for age in np.unique(a[:, ia]):
        b = a[a[:, ia] == age]
        out[age] = {c: b[:, cols.index(c)] for c in cols}
    return out


def fix_dsep4_lum(path):
    """Rewrite a DSEP4 MESA-format history with log_LH and log_LHe as log10 of the linear values DSEP4 writes there.
    Returns (rows, max linear L_H, max linear L_He, final age in years, tip set on the last model)."""
    lines = open(path).read().split("\n")
    names = lines[5].split()
    iH, iHe = names.index("log_LH"), names.index("log_LHe")
    a = np.loadtxt(path, skiprows=6, ndmin=2)
    mh, mhe = a[:, iH].max(), a[:, iHe].max()
    age_end = a[-1, names.index("star_age")]
    for i in (iH, iHe):
        x = a[:, i]
        a[:, i] = np.where(x > 0, np.log10(np.where(x > 0, x, 1.0)), -99.0)
    iL, ihc = names.index("log_L"), names.index("he_core_mass")
    r = a[-1, iHe] - a[-1, iL]
    tip = bool(a[-1, ihc] >= 0.40 and -2.0 - TIP_WINDOW <= r < -2.0)
    if tip:                                                 # stopped by DSEP's 1% rule just short of -2: EEP 1055 here
        a[-1, iHe] = a[-1, iL] - 2.0 + 1e-9
    with open(path, "w") as fh:
        fh.write("\n".join(lines[:6]) + "\n")
        np.savetxt(fh, a, fmt="%32.16E", delimiter="")
    return len(a), mh, mhe, age_end, tip


def eep_ends(eepdir):
    """[(mass, last EEP, file stem)] of the .eep tracks, by mass."""
    out = []
    for f in glob.glob(f"{eepdir}/*.eep"):
        n = sum(1 for l in open(f) if l.strip() and not l.startswith("#"))
        stem = os.path.basename(f)[:-4]
        out.append((float(re.search(r"m(\d{4})", stem).group(1)) / 1000, min(n, MAX_EEP), stem))
    return sorted(out)


def drop_holes(ends):
    """Drop tracks whose last EEP is below both neighbours' (repeatedly). Returns (kept, dropped)."""
    kept, dropped = list(ends), []
    while True:
        bad = [i for i in range(1, len(kept) - 1) if kept[i][1] < kept[i - 1][1] and kept[i][1] < kept[i + 1][1]]
        if not bad:
            return kept, dropped
        i = bad[0]
        dropped.append(kept.pop(i))


def checks(isos):
    rep = []
    for age, d in sorted(isos.items()):
        m, t, l, e = d["initial_mass"], d["log_Teff"], d["log_L"], d["EEP"]
        jump = np.hypot(np.diff(t) / 0.01, np.diff(l) / 0.05) if len(t) > 1 else np.array([0.0])
        rep.append(dict(age_gyr=round(age / 1e9, 4), npts=int(len(m)), eep_min=float(e.min()), eep_max=float(e.max()),
                        mass_min=float(m.min()), mass_max=float(m.max()),
                        mass_monotonic=bool(np.all(np.diff(m) >= 0)), n_mass_decreases=int(np.sum(np.diff(m) < 0)),
                        max_jump=float(jump.max()), reaches_rgb=bool(l.max() > 2.0)))
    return rep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("set")
    ap.add_argument("--tracks", default=None)
    ap.add_argument("--pattern", default="m[0-9]*.gz")
    ap.add_argument("--var", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--interp", choices=["cubic", "linear"], default="cubic")
    ap.add_argument("--ages", nargs=3, type=float, default=[1.0, 14.0, 131])
    ap.add_argument("-j", type=int, default=1)
    ap.add_argument("--age-limit", type=float, default=21.0, help="DSEP endage in Gyr (run_one.sh: 21)")
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    S = a.set
    tracks = a.tracks or f"{E}/tracks/{S}"
    var = a.var or f"{E}/var/var.{S}"
    out = a.out or f"{E}/iso/{S}"
    W = f"{E}/work/iso_{S}_{a.interp}"
    shutil.rmtree(W, ignore_errors=True)
    for d in ("raw", "mesa", "eeps", "isos", "run"):
        os.makedirs(f"{W}/{d}")
    os.makedirs(out, exist_ok=True)
    log = open(f"{out}/build.log", "w")

    def say(*x):
        print(*x, file=log, flush=True)

    files = sorted(glob.glob(f"{tracks}/{a.pattern}"))
    n_empty = 0
    for f in files:
        b = os.path.basename(f)[:-3]
        data = gzip.open(f).read()
        if not data.strip():
            n_empty += 1
            continue
        open(f"{W}/raw/{b}", "wb").write(data)
    say(f"set {S}: {len(files)} track files in {tracks}, {n_empty} empty")
    py = sys.executable
    r = subprocess.run([py, f"{PYEEP}/reformat_mesa.py", f"{W}/raw", "-o", f"{W}/mesa", "-j", str(a.j)],
                       capture_output=True, text=True)
    say(r.stdout[-2000:], r.stderr[-2000:])
    for f in glob.glob(f"{W}/raw/*"):                      # dsep4 already writes MESA histories: copy what was skipped
        if not os.path.exists(f"{W}/mesa/{os.path.basename(f)}"):
            shutil.copy(f, f"{W}/mesa/")
    mfiles = sorted(glob.glob(f"{W}/mesa/*"))
    fixed = [fix_dsep4_lum(f) for f in mfiles]
    masses = [float(re.search(r"m(\d{4})", os.path.basename(f)).group(1)) / 1000 for f in mfiles]
    aged = [m for m, x in zip(masses, fixed) if x[3] >= 0.99 * a.age_limit * 1e9]
    vlm = max(aged) + 1e-4 if aged else 0.5
    say(f"tracks that reached the age limit ({a.age_limit} Gyr): {len(aged)}, heaviest {max(aged) if aged else None}; "
        f"very_low_mass_limit (iso) = {vlm:.4f}")
    say(f"log_LH/log_LHe converted from DSEP4's linear values in {len(fixed)} histories (max linear L_H "
        f"{max(x[1] for x in fixed):.3g}, L_He {max(x[2] for x in fixed):.3g} Lsun); RGB tip set on the last model of "
        f"{sum(x[4] for x in fixed)} tracks that stopped within {TIP_WINDOW} dex below log(L_He/L) = -2")
    vals = [l.split()[0] for l in open(var) if l.strip()]
    feh, y, afe = float(vals[0]), float(vals[1]), float(vals[2])
    z = float(subprocess.run([GETZ, f"{feh:.6f}", f"{afe:.6f}"], capture_output=True, text=True).stdout)
    run = f"{W}/run"
    open(f"{run}/input.nml", "w").write(nml_with(a.interp, vlm))
    for f in ("input.format", "input_dsee_v14.eep", "my_history_columns_basic.list"):
        shutil.copy(f"{PYEEP}/run/{f}", run)
    tr = sorted(os.listdir(f"{W}/mesa"))
    lo, hi, n = a.ages
    lines = ["#version string, max 8 characters", "pyeep14", "#initial Y, initial Z, [Fe/H], [alpha/Fe], v/vcrit (space separated)",
             f"   {y:.4f} {z:.5e}   {feh:.2f}        {afe:.2f}     0.0", "#data directories: 1) history files, 2) eeps, 3) isochrones",
             f"{W}/mesa", f"{W}/eeps", f"{W}/isos", "#read history_columns", "my_history_columns_basic.list",
             "#specify tracks", str(len(tr)), *tr, "#specify isochrones", "isochrones.txt", "min_max", "linear", str(int(n)),
             f"{lo * 1e9:.4e}", f"{hi * 1e9:.4e}"]
    open(f"{run}/in_{S}", "w").write("\n".join(lines) + "\n")
    say(f"Y {y:.4f}, Z {z:.5e}, [Fe/H] {feh:.3f}, [a/Fe] {afe:.2f}; {len(tr)} tracks; ages {lo}-{hi} Gyr ({int(n)}); interp {a.interp}")
    for step in ("make_eep.py", "make_iso.py"):
        if step == "make_iso.py":                           # drop the holes, rewrite the track list for make_iso
            ends = eep_ends(f"{W}/eeps")
            kept, dropped = drop_holes(ends)
            say(f"EEP tracks: {len(ends)}; dropped as holes (mass, last EEP): {[(m, e) for m, e, _ in dropped]}")
            names = [st for _, _, st in kept]
            i0 = lines.index("#specify tracks")
            iso_part = lines[i0 + 2 + len(tr):]
            open(f"{run}/in_{S}", "w").write("\n".join(lines[:i0 + 1] + [str(len(names))] + names + iso_part) + "\n")
        cmd = [py, f"{PYEEP}/{step}", f"in_{S}"] + (["-j", str(a.j)] if step == "make_eep.py" else [])
        r = subprocess.run(cmd, cwd=run, capture_output=True, text=True)
        say(f"--- {step} (exit {r.returncode})", r.stdout[-4000:], r.stderr[-4000:])
        if r.returncode != 0:
            raise SystemExit(f"set {S}: {step} failed, see {out}/build.log")
    src = f"{W}/isos/isochrones.txt"
    if not os.path.exists(src):
        raise SystemExit(f"set {S}: no isochrone file, see {out}/build.log")
    shutil.copy(src, f"{out}/isochrones.txt")
    neep = len(glob.glob(f"{W}/eeps/*.eep"))
    rep = checks(read_iso(f"{out}/isochrones.txt"))
    json.dump(dict(set=S, tracks=len(tr), eep_tracks=neep, interp=a.interp, Y=y, Z=z, FeH=feh, afe=afe, max_eep=MAX_EEP,
                   very_low_mass_limit=vlm,
                   track_ends=[(m, e) for m, e, _ in ends], dropped_holes=[(m, e) for m, e, _ in dropped], ages=rep),
              open(f"{out}/checks.json", "w"), indent=1)
    bad = [r["age_gyr"] for r in rep if not (r["mass_monotonic"] and r["reaches_rgb"])]
    say(f"{len(rep)} ages; {neep} EEP tracks; points per age {min(r['npts'] for r in rep)}-{max(r['npts'] for r in rep)}; "
        f"ages failing a check: {bad if bad else 'none'}")
    print(f"set {S}: {len(rep)} ages, {neep}/{len(tr)} EEP tracks, points {min(r['npts'] for r in rep)}-"
          f"{max(r['npts'] for r in rep)}, failing {len(bad)} -> {out}")
    if not a.keep:
        shutil.rmtree(W, ignore_errors=True)


if __name__ == "__main__":
    main()
