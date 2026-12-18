#!/usr/bin/env python3
"""Decisive test of "is it the masses in the isochrones?": keep each isochrone's CMD locus, swap only the mass assigned to
each point, and score the M30 data with the frozen production code (same setup as M30_yingiso_refined: data, artificial
stars, IMF -0.80, binaries 0.012, ridge cut, 2D KS; isochrones read through the "dsep" path).
Variants per set and age (all in Ying's colours: W through the V&C table at the set's composition):
  Y        Ying's isochrone (his magnitudes and masses)
  W        W's isochrone (W's magnitudes and masses), written in his file format
  Yloc_Wm  Ying's magnitudes, W's masses   (mass mapped point by point along the sequence)
  Wloc_Ym  W's magnitudes, Ying's masses
Mapping along the sequence, in three pieces with monotonic keys: main sequence to the turnoff (bluest point) by M606;
turnoff to the subgiant knee (turnoff colour + 0.05) by colour - turnoff colour; knee to the tip by M606.
Score: lowest KS over mu 14.56-14.96 (0.02) x E 0.000-0.060 (0.005), then mu 0.01 x E 0.001 (+-0.02, +-0.005) around
the 5 best cells (production refines E at 0.001: the KS is that sensitive to E); CRN seed of the setup; z against the Ying-iso null.
If the age preference follows the masses (Yloc_Wm behaves like W, Wloc_Ym like Y), the masses decide the age.
    mass_swap.py RUN[,RUN...] AGE[,AGE...] [OUT]  -> mass_swap_<tag>.csv (this folder)"""
import json, os, sys, time
import h5py, numpy as np, pandas as pd
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"; H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, y_block                     # noqa: E402
from hypo_rescore import read_var                                     # noqa: E402
from isochronetoolbox.scmd import Setup, context                      # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__))
HY = f"{Z}/hybrid"
SETUP = f"{E8}/lit_fits/fits/M30_yingiso_refined/setup.json"
NULL = f"{E8}/lit_fits/fits/M30_yingiso_refined/bootstrap_2d_ks_results.csv"
MU = np.round(np.arange(14.56, 14.961, 0.02), 3)
EB = np.round(np.arange(0.0, 0.0601, 0.005), 4)


def pieces(m, v, c):
    """index arrays and keys of the three pieces of an isochrone given in increasing-mass order"""
    o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    tip = int(np.argmin(v)); m, v, c = m[:tip + 1], v[:tip + 1], c[:tip + 1]
    i = int(np.argmin(np.where(m < 1.2, c, 9)))
    j = i + int(np.argmax(c[i:] >= c[i] + 0.05))
    seg = [(np.arange(0, i + 1), v[:i + 1]), (np.arange(i, j + 1), c[i:j + 1] - c[i]), (np.arange(j, len(m)), v[j:])]
    return m, v, c, seg


def map_mass(A, B):
    """masses for A's points from B, piece by piece; monotonic, strictly increasing"""
    mA, vA, cA, sA = A
    mB, vB, cB, sB = B
    out = np.empty_like(mA)
    for (ia, ka), (ib, kb) in zip(sA, sB):
        o = np.argsort(kb)
        out[ia] = np.interp(ka, kb[o], mB[ib][o])
    out = np.maximum.accumulate(out) + np.arange(len(out)) * 1e-9
    return mA * 0 + out, vA, cA


def write_block(fh, age, m, v, c):
    fh.write(f"#NPTS {len(m)}\n#{len(m)} 1.0 0.0 {age * 1000:.0f}.\n# EEP Mass F606W F606W-F814W\n")
    for k, (a, b, d) in enumerate(zip(m, v, c), 1):
        fh.write(f"{k} {a:.8f} {b:.5f} {d:.5f}\n")


def build(run, ages, h5):
    v = read_var(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{run}")
    bc = BCTable(f"{H}/t9/bc/bc_vcs_feh{round(v['FeH'], 2):+.2f}_afe{round(v['alphafe'], 2):+.2f}.npz")
    files = {k: open(f"{HY}/{k}.{run}", "w") for k in ("Y", "W", "Yloc_Wm", "Wloc_Ym")}
    for age in ages:
        ym, yv, yc = y_block(h5, run, age)
        wm, wv, wc = mags(w_block(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{run}/isos/isochrones_example.txt", age), bc)
        Y, W = pieces(np.asarray(ym), np.asarray(yv), np.asarray(yc)), pieces(np.asarray(wm), np.asarray(wv), np.asarray(wc))
        write_block(files["Y"], age, *Y[:3])
        write_block(files["W"], age, *W[:3])
        write_block(files["Yloc_Wm"], age, *map_mass(Y, W))
        write_block(files["Wloc_Ym"], age, *map_mass(W, Y))
    for f in files.values():
        f.close()


def main():
    runs = [int(x) for x in sys.argv[1].split(",")]
    ages = [float(x) for x in sys.argv[2].split(",")]
    tag = sys.argv[3] if len(sys.argv) > 3 else "_".join(sys.argv[1].split(","))
    os.makedirs(HY, exist_ok=True)
    h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")
    for r in runs:
        build(r, ages, h5)
    js = json.load(open(SETUP))
    boot = pd.read_csv(NULL).ks_statistic.values
    m0, s0 = boot.mean(), boot.std()
    rec = []
    for var in ("Y", "W", "Yloc_Wm", "Wloc_Ym"):
        js2 = dict(js, iso=f"{HY}/{var}.{{run}}", iso_format="dsep")
        S = Setup(**{k: val for k, val in js2.items() if k in Setup.__dataclass_fields__})
        ctx = context(S)
        for r in runs:
            for age in ages:
                t0 = time.time()
                _, make = ctx.model(r, age)
                def score(mu, e):
                    cat = make(np.random.RandomState(S.crn_seed), float(mu), float(e))
                    return ctx.stage3(cat)["ks_statistic"] if cat is not None else 9.0
                seen = {}
                for mu in MU:                                  # stage 1: mu 0.02 x E 0.005
                    for e in EB:
                        seen[(round(float(mu), 3), round(float(e), 4))] = score(mu, e)
                for (mu0, e0), _ in sorted(seen.items(), key=lambda kv: kv[1])[:5]:   # stage 2: mu 0.01, E 0.001 around the 5 best
                    for mu in np.round(np.arange(mu0 - 0.02, mu0 + 0.0201, 0.01), 3):
                        for e in np.round(np.arange(max(0.0, e0 - 0.005), e0 + 0.00501, 0.001), 4):
                            k = (round(float(mu), 3), round(float(e), 4))
                            if k not in seen:
                                seen[k] = score(mu, e)
                (bmu, be), bks = min(seen.items(), key=lambda kv: kv[1])
                best = (bks, bmu, be)
                rec.append(dict(variant=var, run=r, age=age, ks=best[0], z=(best[0] - m0) / s0, mu=best[1], E=best[2]))
                print(f"{var:8s} {r} {age:4.1f}: best KS {best[0]:.5f} (z {(best[0] - m0) / s0:+.2f}) at mu {best[1]}, E {best[2]}"
                      f"  ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(rec).to_csv(f"{Z}/mass_swap_{tag}.csv", index=False)


if __name__ == "__main__":
    main()
