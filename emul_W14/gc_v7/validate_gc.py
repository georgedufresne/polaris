#!/usr/bin/env python3
"""Checks before the M15 / 47 Tuc W grid (2026-11-28). For one KTTAU 0/5 run of each cluster:
1. gen_gc_iso's isochrone equals isochrone_W.w_isochrone of the same package (age head v7) at two ages;
2. age head v7 vs v6: the same isochrone recipe with each head; differences in log Teff at fixed log L on the main
   sequence (log L -0.8 to -0.1), the turn-off (bluest point: log L and log Teff), and the subgiant/lower giant branch
   (log L 0.4 to 1.5);
3. W (v7) vs our Monte Carlo-on DSEP4 isochrone of the same var file (the one our production fit used), same measures.
Ages: 47 Tuc 11 and 12 Gyr, M15 13 and 14 Gyr. Output: logs/validate_gc_<job>.out."""
import os
import subprocess
import sys

import numpy as np

G = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
sys.path.insert(0, G)
import gen_gc_iso as gg                                                        # noqa: E402
from isochrone_W import central_mode, w_isochrone                              # noqa: E402
from predict_W import WEmulator, AgeHead, MODELS                               # noqa: E402

DSEP = {"47tuc": "/dartfs-hpc/scratch/f007058/scmd_tb/tuc_iso_d4v2_mcfix/{run}/isos/isochrones_example.txt",
        "m15": "/dartfs-hpc/scratch/f007058/M15/iso_dsep4mc/{run}/isos/isochrones_example.txt"}
CASES = [("47tuc", int(open(f"{G}/runs_47tuc.txt").read().split()[0]), (11.0, 12.0)),
         ("m15", int(open(f"{G}/runs_m15.txt").read().split()[0]), (13.0, 14.0))]


def read_mist(path):
    """{age_gyr: (log_Teff, log_L)} of a MIST-format isochrone file (24 columns; age col 2, log_L 8, log_Teff 11)."""
    M = np.loadtxt(path, comments="#")
    return {round(a / 1e9, 4): (M[M[:, 1] == a, 10], M[M[:, 1] == a, 7]) for a in np.unique(M[:, 1])}


def measures(lT, lL, lT_ref, lL_ref):
    """(median |dlogTeff| MS, TO dlogL, TO dlogTeff, median |dlogTeff| SGB/RGB) of (lT, lL) minus the reference."""
    def on(lT_, lL_, lo, hi, up):
        k = (lL_ > lo) & (lL_ < hi)
        if up is not None:
            k &= up
        return lT_[k], lL_[k]
    ito, jto = int(np.argmax(lT)), int(np.argmax(lT_ref))      # turn-off: hottest point
    out = []
    for lo, hi, branch in ((-0.8, -0.1, "ms"), (0.4, 1.5, "rgb")):
        a = np.arange(len(lT)) <= ito if branch == "ms" else np.arange(len(lT)) > ito
        b = np.arange(len(lT_ref)) <= jto if branch == "ms" else np.arange(len(lT_ref)) > jto
        t1, l1 = on(lT, lL, lo, hi, a)
        t2, l2 = on(lT_ref, lL_ref, lo, hi, b)
        o = np.argsort(l2)
        out.append(np.median(np.abs(t1 - np.interp(l1, l2[o], t2[o]))) if len(t1) and len(t2) else np.nan)
    return out[0], lL[ito] - lL_ref[jto], lT[ito] - lT_ref[jto], out[1]


def main():
    W = WEmulator()
    ah7 = AgeHead()
    ah6 = AgeHead(ckpt=MODELS["v14"]["age"].replace("age_head_v7", "age_head_v6"))
    print(f"default age head: {os.path.basename(MODELS['v14']['age'])}", flush=True)
    lh, default = W.fmt["label_header"], W.fmt["label_default"]
    for cl, run, ages in CASES:
        cfg = gg.CLUSTERS[cl]
        gg.PREFIX = cfg["prefix"]
        phys = gg.phys_for(run, cfg["vardir"], lh, default, "zero")
        feh, afe = phys[0], phys[2]
        fw = gg.feh_for_z(gg.getz(feh, afe) / 1.121, afe)
        phys[lh.index("FeH")] = fw
        p22 = np.asarray(phys[:22], float)
        print(f"\n{cl} run {run}: [Fe/H] {feh:+.4f} -> W {fw:+.4f}, [a/Fe] {afe}, Y {phys[1]:.4f}, KTTAU "
              f"{phys[lh.index('Surface Boundary Condition')]:g}", flush=True)
        D = read_mist(DSEP[cl].format(run=run))
        tabs = {}
        for name, ah in (("v7", ah7), ("v6", ah6)):
            eg, mg, LA = gg.age_table(ah, p22[:len(ah.theta)], 0.10, 2.5, 1200)
            tabs[name] = (ah, eg, mg, LA)
        for age in ages:
            res = {}
            for name, (ah, eg, mg, LA) in tabs.items():
                m, e = gg.invert(ah, p22[:len(ah.theta)], eg, mg, LA, age, 0.10, 2.5)
                o = central_mode(W, e, m, phys)
                res[name] = (o["log_Teff"], o["log_L"])
                if name == "v7":
                    ref = w_isochrone(W, ah7, phys, age, mlo=0.10, mhi=2.5, nm=1200)
                    same = np.array_equal(ref["eep"], e) and np.array_equal(ref["log_Teff"], o["log_Teff"])
                    print(f"  {age:4.1f} Gyr: {len(e)} points; identical to isochrone_W.w_isochrone (v7): {same}", flush=True)
            dT, dL = D[age]
            for lab, (a, b) in (("v7 - v6", (res["v7"], res["v6"])), ("W v7 - DSEP4", (res["v7"], (dT, dL)))):
                ms, tol, tot, rgb = measures(a[0], a[1], b[0], b[1])
                print(f"    {lab:13s} MS median |dlogTeff| {ms * 1e3:6.2f} mdex; turn-off dlogL {tol * 1e3:+7.2f} mdex, "
                      f"dlogTeff {tot * 1e3:+6.2f} mdex; SGB/RGB median |dlogTeff| {rgb * 1e3:6.2f} mdex", flush=True)


if __name__ == "__main__":
    main()
