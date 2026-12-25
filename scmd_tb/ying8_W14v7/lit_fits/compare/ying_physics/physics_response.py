#!/usr/bin/env python3
"""Did M. Ying's Monte Carlo isochrones actually use the Monte Carlo physics? (2026-12-25; user: "i kinda think these
isochrones are broken and used the catherine defaults"). Two checks on M30, same sets, isochrones at 12.0 Gyr:
  1. his files' block headers record the mixing length and overshoot used: compare with each set's var file.
  2. response: features of each isochrone (absolute F606W, F606W-F814W): turnoff colour and F606W (bluest point), SGB
     F606W (first point 0.10 redder than the TO above it), RGB colour 2.5 mag above the TO, MS colour 1 and 2 mag below
     the TO; regressed (OLS) on the standardised var-file inputs. Physics that is applied moves the features (mixing
     length -> RGB colour, diffusion / pp rate -> TO); physics that is ignored has zero coefficient. Same for W8 (W ext +
     v8 isochrones, MIST BCs at [Fe/H] -2.25) as the reference that is known to respond.
    physics_response.py [NSETS]   -> physics_response.txt"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import read_isochrones, read_dsep, select_age, BCTable  # noqa: E402
from isochronetoolbox.scmd import posterior as P  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__))
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
YING = f"{E8}/iso_ying/M30/{{run}}/ying_cmd.{{run}}"
W8 = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v8/iso_m30w1000/{run}/isos/isochrones_example.txt"
BC = f"{E8}/inputs/bc/bc_mist_acs_wfc_fehm225.npz"
VAR = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{run}"
AGE = 12.0
PH = ["FeH", "Y", "alphafe", "CMIXLA", "FGRY", "FGRZ", "KTTAU", "ALPHAE", "ALPHAC", "SSTANDARD(1) -- PP", "SSTANDARD(2) -- He3+He3",
      "SSTANDARD(3) -- He3+He4", "SSTANDARD(4) -- P+C12", "SSTANDARD(5) -- P+C13", "SSTANDARD(6) -- P+N14", "SSTANDARD(7) -- P+O16",
      "alexcoef", "opalcoef2", "talphacoef", "plascoef", "cocoef", "deboercoef"]


def header_mixlen(path, age_myr=12000.0):
    L = open(path).read().split("\n")
    for i, l in enumerate(L):
        if l.startswith("#NPTS") and i + 1 < len(L):
            h = L[i + 1].lstrip("#").split()
            if abs(float(h[3].rstrip(".")) - age_myr) < 1:
                return float(h[1]), float(h[2])
    return np.nan, np.nan


def features(m, v, c):
    o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    ok = (v > 1.5) & (v < 6.5)
    if ok.sum() < 10:
        return None
    i = np.where(ok)[0][np.argmin(c[ok])]
    vto, cto = v[i], c[i]
    up = np.arange(i, len(m)); j = up[c[up] >= cto + 0.10]
    if not len(j):
        return None
    vsgb = v[j[0]]
    rgb = np.arange(j[0], len(m)); rgb = rgb[np.r_[True, np.diff(v[rgb]) < 0]]
    tgt = vto - 2.5
    crgb = np.interp(tgt, v[rgb][::-1], c[rgb][::-1]) if v[rgb].min() < tgt else np.nan
    ms = np.arange(0, i + 1)
    cms1 = np.interp(vto + 1.0, v[ms][::-1], c[ms][::-1]); cms2 = np.interp(vto + 2.0, v[ms][::-1], c[ms][::-1])
    return dict(v_to=vto, c_to=cto, v_sgb=vsgb, c_rgb=crgb, c_ms1=cms1, c_ms2=cms2)


def main(n):
    runs = sorted(int(r) for r in os.listdir(f"{E8}/iso_ying/M30") if r.isdigit())
    runs = sorted(np.random.default_rng(0).choice(runs, min(n, len(runs)), replace=False).tolist())
    ph = P.read_mc_inputs(VAR, runs).set_index("simulation_id")
    from multiprocessing import Pool
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))) as pool:
        rows = pool.map(one, runs)
    x = pd.DataFrame(rows).set_index("simulation_id").join(ph[PH])
    report(x)


def one(r):
    bc = BCTable(BC)
    if True:
        rec = dict(simulation_id=r)
        try:
            ml, ov = header_mixlen(YING.format(run=r)); rec.update(hdr_mixlen=ml, hdr_overshoot=ov)
            _, d = select_age(read_dsep(YING.format(run=r)), AGE, True)
            f = features(d.initial_mass.values, d.F606W.values, (d.F606W - d.F814W).values)
            if f:
                rec.update({f"Y_{k}": x for k, x in f.items()})
        except Exception as e:
            rec["err_y"] = str(e)[:60]
        try:
            _, d = select_age(read_isochrones(W8.format(run=r)), AGE, True); a = bc.absolute(d)
            f = features(d.initial_mass.values, a["F606W"], a["F606W"] - a["F814W"])
            if f:
                rec.update({f"W_{k}": x for k, x in f.items()})
        except Exception as e:
            rec["err_w"] = str(e)[:60]
    return rec


def report(x):
    x.to_csv(f"{HERE}/physics_response.csv")
    out = [f"M30, {len(x)} sets (random, seed 0), isochrones at {AGE} Gyr; Ying = his Zenodo isochrones (../../../iso_ying), W8 = W ext + v8 (MIST BCs)"]
    d = x.dropna(subset=["hdr_mixlen"])
    out.append(f"1. header mixing length vs var-file CMIXLA ({len(d)} sets): max |diff| {np.abs(d.hdr_mixlen - d.CMIXLA).max():.2e}, "
               f"corr {np.corrcoef(d.hdr_mixlen, d.CMIXLA)[0, 1]:.4f}; header overshoot unique values {np.unique(np.round(d.hdr_overshoot, 4))[:6]}")
    for pre, lab in (("Y_", "Ying's isochrones"), ("W_", "W8 isochrones")):
        out.append(f"2. {lab}: feature = a + sum b_k z_k (z = standardised input); R^2; the largest effects (mmag per 1 sd)")
        for f in ("v_to", "c_to", "v_sgb", "c_rgb", "c_ms1", "c_ms2"):
            col = pre + f
            if col not in x:
                continue
            d = x.dropna(subset=[col] + PH)
            Z = (d[PH] - d[PH].mean()) / d[PH].std().replace(0, 1); X = np.column_stack([np.ones(len(d)), Z.values]); yv = d[col].values
            b, *_ = np.linalg.lstsq(X, yv, rcond=None); res = yv - X @ b; r2 = 1 - res.var() / yv.var()
            top = sorted(zip(PH, b[1:]), key=lambda t: -abs(t[1]))[:6]
            out.append(f"   {f:6s} sd {1000 * yv.std():6.1f} mmag, R^2 {r2:.3f}, resid sd {1000 * res.std():5.1f}: "
                       + ", ".join(f"{k.split(' -- ')[-1]} {1000 * v:+.1f}" for k, v in top))
    both = x.dropna(subset=["Y_v_to", "W_v_to"])
    out.append(f"3. W8 - Ying, same sets ({len(both)}): " + ", ".join(
        f"{f} {1000 * (both['W_' + f] - both['Y_' + f]).mean():+.0f} +- {1000 * (both['W_' + f] - both['Y_' + f]).std():.0f} mmag"
        for f in ("v_to", "c_to", "v_sgb", "c_rgb", "c_ms1", "c_ms2") if 'W_' + f in both and 'Y_' + f in both))
    txt = "\n".join(out); open(f"{HERE}/physics_response.txt", "w").write(txt + "\n"); print(txt)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 300)
