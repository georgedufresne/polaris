#!/usr/bin/env python3
"""Item 2: same var set, same age: W vs real-track isochrones.
  M15: W (emul_W14/gc_v7/iso_m15w1000) vs our DSEP4 Monte Carlo isochrones (M15/iso_dsep4mc, the m15_final_mc 'iso'),
       same runs (var files checked identical), same MIST BC table (the M15 setups' fehm225), same Z (W fed converted [Fe/H]).
  M30, M55: W (iso_<cl>w1000) vs Ying's Zenodo isochrones (zenodo/<CL>/<CL>_MC_iso.h5; cocoef >= 1 sets only, F02);
       his magnitudes are his own (PHOENIX) BCs, W's the fit's MIST table: absolute offsets include BCs, age derivatives
       mostly do not.
Features (absolute F606W, colour F606W-F814W): turnoff (bluest point, M < 1.2), SGB point (first point 0.05 redder than
the TO on the bright side), gap = TO - SGB F606W, MS colour (TO+0.6..2.4 mag), RGB colour at fixed M606 (2.5, 1.5) and
relative to the TO colour.   usage: same_physics.py <cluster> <nruns>   -> why/same_physics_<cl>.csv"""
import os, sys, glob
import h5py, numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import BCTable  # noqa
S = "/dartfs-hpc/scratch/f007058"; E = f"{S}/scmd_tb/ying8_W14v7"; OUTD = f"{E}/lit_fits/why"
CL = sys.argv[1]; NR = int(sys.argv[2]) if len(sys.argv) > 2 else 40
AGES = (12.0, 14.0, 15.0, 16.0)
LIM = {}
CFG = {"M15": dict(w=f"{S}/emul_W14/gc_v7/iso_m15w1000/{{run}}/isos/isochrones_example.txt",
                   bc=f"{S}/scmd_tb/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz",
                   wvar=f"{S}/emul_W14/gc_v7/m15_1000/var/varfeh-227.{{run}}", dvar=f"{S}/M15/dsep4/var/varfeh-227.{{run}}",
                   ref="dsep4", d=f"{S}/M15/iso_dsep4mc/{{run}}/isos/isochrones_example.txt"),
       "M30": dict(w=f"{S}/emul_W14/gc_v7/iso_m30w1000/{{run}}/isos/isochrones_example.txt",
                   bc=f"{E}/inputs/bc/bc_mist_acs_wfc_fehm225.npz", ref="ying", h5=f"{E}/zenodo/M30/M30_MC_iso.h5"),
       "M55": dict(w=f"{S}/emul_W14/gc_v7/iso_m55w1000/{{run}}/isos/isochrones_example.txt",
                   bc=f"{E}/inputs/bc/bc_mist_acs_wfc_fehm200.npz", ref="ying", h5=f"{E}/zenodo/M55/M55_MC_iso.h5"),
       **{c: dict(w=f"{S}/emul_W14/gc_v7/iso_{c.lower()}w1000/{{run}}/isos/isochrones_example.txt",
                  bc=f"{E}/inputs/bc/bc_mist_acs_wfc_fehm{t}.npz", ref="ying", h5=f"{E}/zenodo/{c}/{c}_MC_iso.h5")
          for c, t in (("NGC4147", "175"), ("NGC5466", "200"), ("NGC5053", "225"))},
       # M15 triangle: W vs Ying (M15Y) and DSEP4 vs Ying (M15DY; the "W" side is then DSEP4), same feature code
       "M15Y": dict(w=f"{S}/emul_W14/gc_v7/iso_m15w1000/{{run}}/isos/isochrones_example.txt",
                    bc=f"{S}/scmd_tb/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz", ref="ying", h5=f"{S}/M15/zenodo_ying2025/M15_MC_iso.h5"),
       "M15DY": dict(w=f"{S}/M15/iso_dsep4mc/{{run}}/isos/isochrones_example.txt", wkind="dsep4",
                     bc=f"{S}/scmd_tb/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz", ref="ying", h5=f"{S}/M15/zenodo_ying2025/M15_MC_iso.h5")}[CL]
BC = BCTable(CFG["bc"])

def w_block(path, age):
    """One age of a fixed-width W file by binary search (as tests/medoid_4147.py)."""
    with open(path, "rb") as fh:
        hdr = 0
        for line in fh:
            if not line.startswith(b"#"): break
            hdr += len(line)
        rl = len(line); n = (os.path.getsize(path) - hdr) // rl; t = age * 1e9
        def age_at(i):
            fh.seek(hdr + i * rl); return float(fh.read(rl)[29:57])
        def first(pred):
            lo, hi = 0, n
            while lo < hi:
                mid = (lo + hi) // 2
                if pred(age_at(mid)): hi = mid
                else: lo = mid + 1
            return lo
        a, b = first(lambda x: x >= t * (1 - 1e-6)), first(lambda x: x > t * (1 + 1e-6))
        fh.seek(hdr + a * rl)
        d = np.loadtxt(fh.read((b - a) * rl).decode().splitlines(), usecols=(2, 7, 10, 12))
    return d

_dcache = {}
def d_block(path, age):
    if path not in _dcache:
        _dcache[path] = np.loadtxt(path, comments="#", usecols=(1, 2, 7, 10, 12))
    d = _dcache[path]; s = np.abs(d[:, 0] - age * 1e9) < 1e3
    return d[s][:, 1:]

def mags(d):
    m = BC.absolute(pd.DataFrame({"initial_mass": d[:, 0], "log_L": d[:, 1], "log_Teff": d[:, 2], "log_g": d[:, 3]}))
    return d[:, 0], np.asarray(m["F606W"]), np.asarray(m["F606W"] - m["F814W"])

def y_block(h5, run, age):
    g = h5[f"{run}/isochrones/cmd/{int(round(age * 1000))}"]
    cols = [x.decode() for x in g["block0_items"][()]]; v = g["block0_values"][()]
    return v[:, cols.index("Mass")], v[:, cols.index("F606W")], v[:, cols.index("F814W")]  # his "F814W" column = colour

def feats(mass, m606, col):
    o = np.argsort(mass); mass, m, c = mass[o], m606[o], col[o]
    tip = int(np.argmin(m)); mass, m, c = mass[:tip + 1], m[:tip + 1], c[:tip + 1]
    i = int(np.argmin(np.where(mass < 1.2, c, 9))); j = i + int(np.argmax(c[i:] >= c[i] + 0.05))
    s = (m > m[i] + 0.5) & (m < m[i] + 2.5); oo = np.argsort(m[s])
    ms = np.mean(np.interp(np.linspace(m[i] + 0.6, m[i] + 2.4, 40), m[s][oo], c[s][oo]))
    r = slice(j, None); rm, rc = m[r], c[r]; oo = np.argsort(rm)
    out = dict(to_c=c[i], to_m=m[i], to_mass=mass[i], sgb_m=m[j], sgb_c=c[j], gap=m[i] - m[j], ms_c=ms)
    for M in (2.5, 1.5):
        out[f"rgb{M}"] = np.interp(M, rm[oo], rc[oo]) if rm.min() < M else np.nan
        out[f"rgb{M}_rel"] = out[f"rgb{M}"] - c[i]
    return out

if CFG["ref"] == "dsep4":
    wr = set(int(os.path.basename(p)) for p in glob.glob(os.path.dirname(os.path.dirname(os.path.dirname(CFG["w"]))) + "/*"))
    dr = set(int(x) for x in open(f"{S}/scmd_tb/m15_final_mc_refined/runs.txt").read().split())  # the 500 production DSEP4 MC runs
    runs = sorted(wr & dr)
    same = []
    for r in runs:
        a = [float(l.split()[0]) for l in open(CFG["wvar"].format(run=r)) if l.strip()]
        b = [float(l.split()[0]) for l in open(CFG["dvar"].format(run=r)) if l.strip()]
        same.append(np.allclose(a[:22], b[:22], atol=1e-6))
    print(f"M15: {len(runs)} runs in both W and DSEP4; var files identical (22 values) for {sum(same)}")
    runs = [r for r, s in zip(runs, same) if s]
    import json
    LIM.update({int(k): v for k, v in json.load(open(f"{S}/scmd_tb/m15_final_mc/m15_age_limits_d4mc.json")).items()})
    print("DSEP4 per-run age limits (m15_age_limits_d4mc.json) for these runs: min %.1f median %.1f max %.1f; >= 16.0: %d" % (
        min(LIM[r] for r in runs), np.median([LIM[r] for r in runs]), max(LIM[r] for r in runs), sum(LIM[r] >= 16.0 for r in runs)))
else:
    h5 = h5py.File(CFG["h5"], "r")
    wr = sorted(int(os.path.basename(p)) for p in glob.glob(os.path.dirname(os.path.dirname(os.path.dirname(CFG["w"]))) + "/*")
                if os.path.basename(p).isdigit())
    if CFG.get("wkind") == "dsep4":
        import json
        wr = sorted(int(x) for x in open(f"{S}/scmd_tb/m15_final_mc_refined/runs.txt").read().split())
        LIM.update({int(k): v for k, v in json.load(open(f"{S}/scmd_tb/m15_final_mc/m15_age_limits_d4mc.json")).items()})
    runs = [r for r in wr if str(r) in h5 and h5[f"{r}/var/block0_values"][0, 20] >= 1.0]
    print(f"{CL}: {len(wr)} W runs, {len(runs)} also in Zenodo with cocoef >= 1")
runs = runs[:: max(1, len(runs) // NR)][:NR]
rows = []
for r in runs:
    for a in AGES:
        if LIM and a > LIM.get(r, 99) + 1e-6:
            continue
        try:
            if CFG.get("wkind") == "dsep4" and a > LIM.get(r, 99) + 1e-6:
                continue
            fw = feats(*mags((d_block if CFG.get("wkind") == "dsep4" else w_block)(CFG["w"].format(run=r), a)))
            if CFG["ref"] == "dsep4":
                fr = feats(*mags(d_block(CFG["d"].format(run=r), a)))
            else:
                fr = feats(*y_block(h5, r, a))
        except Exception as ex:
            print(r, a, "skip", ex); continue
        rows.append(dict(run=r, age=a, **{f"w_{k}": v for k, v in fw.items()}, **{f"r_{k}": v for k, v in fr.items()}))
    _dcache.clear()
d = pd.DataFrame(rows); d.to_csv(f"{OUTD}/same_physics_{CL}.csv", index=False)
ref = "DSEP4" if CFG["ref"] == "dsep4" else "Ying"
L = [f"{CL}: W vs {ref}, {d.run.nunique()} runs, same var set and age (median, 16-84 %)"]
K = [("to_c", "TO colour"), ("to_m", "TO F606W"), ("to_mass", "TO mass"), ("sgb_m", "SGB F606W"), ("gap", "TO-SGB gap"),
     ("ms_c", "MS colour"), ("rgb2.5", "RGB colour M606=2.5"), ("rgb1.5", "RGB colour M606=1.5"),
     ("rgb2.5_rel", "RGB(2.5)-TO colour"), ("rgb1.5_rel", "RGB(1.5)-TO colour")]
for a in AGES:
    x = d[d.age == a]
    if not len(x): continue
    L.append(f" {a:.0f} Gyr ({x.run.nunique()} runs):")
    for k, lab in K:
        dd = x[f"w_{k}"] - x[f"r_{k}"]
        L.append(f"   {lab:22s} W {x[f'w_{k}'].median():+.4f}  {ref} {x[f'r_{k}'].median():+.4f}  W-{ref} {dd.median():+.4f} ({dd.quantile(.16):+.4f} {dd.quantile(.84):+.4f})")
L.append(" change per Gyr (median over runs; each interval uses the runs that have both ages):")
p = d.pivot(index="run", columns="age")
for k, lab in K:
    for a0, a1 in ((12.0, 14.0), (14.0, 15.0), (15.0, 16.0), (14.0, 16.0)):
        if (f"w_{k}", a1) not in p.columns: continue
        w = (p[(f"w_{k}", a1)] - p[(f"w_{k}", a0)]) / (a1 - a0); rr = (p[(f"r_{k}", a1)] - p[(f"r_{k}", a0)]) / (a1 - a0)
        L.append(f"   {lab:22s} {a0:.0f}->{a1:.0f}: W {w.median():+.4f}/Gyr  {ref} {rr.median():+.4f}/Gyr  ratio {(w / rr).median():.2f}")
open(f"{OUTD}/same_physics_{CL}.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
