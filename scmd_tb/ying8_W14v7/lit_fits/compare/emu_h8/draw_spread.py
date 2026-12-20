#!/usr/bin/env python3
"""H draw spread along a real M30 isochrone (2026-12-20; user: "the decision of the flow matching, how many draws, how
did we lower the scatter"). Set 20012, Ying's Z, 12 Gyr: at 8 points from the lower MS to the RGB (taken from the
generated gc_h8 file: same EEP and mass), 32 raw H draws (CPU): the std of the draws per output, the expected noise of
their median (1.2533 std / sqrt(32)), and the point-to-point jitter actually seen in the generated file there.
    draw_spread.py -> draw_spread.txt"""
import importlib.util, os, sys
import numpy as np, pandas as pd, torch
torch.set_num_threads(4)
spec = importlib.util.spec_from_file_location("gen_h", "/dartfs-hpc/scratch/f007058/emul_W14/gc_h8/gen_gc_iso_h.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); g = m.g
H = m._H("cpu"); lh, default = H.fmt["label_header"], H.fmt["label_default"]
g.PREFIX = g.CLUSTERS["m30w1000"]["prefix"]   # set inside gen_gc_iso.main otherwise
run = 20012
phys = m.phys_for(run, g.CLUSTERS["m30w1000"]["vardir"], lh, default, "zero")
phys[lh.index("FeH")] = g.feh_for_z(g.getz(phys[0], phys[2]) / 1.0, phys[2])
a = pd.read_csv(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_h8/iso_m30w1000/{run}/isos/isochrones_example.txt", sep=r"\s+",
                comment="#", header=None, usecols=[0, 1, 2, 7, 10]).values
b = a[np.isclose(a[:, 1], 12e9)]
e, ms, L, T = b[:, 0], b[:, 2], b[:, 3], b[:, 4]
pick = [np.argmin(np.abs(e - x)) for x in (300, 380, 440, 470, 520, 600, 700, 800)]
raw = H.predict(e[pick], ms[pick], phys=phys, method="median", n_samples=32, raw=True, seed=7)
out = [f"set {run}, 12 Gyr, 32 raw H draws per point (mdex); 'median noise' = 1.2533 std / sqrt(32); 'jitter' = rms of the "
       "second difference / 2 of the generated file over +-20 rows around the point (W ext central: ~0.06 / 0.005 there)"]
out.append(f"{'EEP':>6s} {'mass':>7s} {'log L':>6s} | {'std logL':>8s} {'std logTeff':>11s} | {'median noise L':>14s} {'T':>6s} | {'jitter L':>8s} {'T':>6s}")
for j, k in enumerate(pick):
    sL, sT = raw["log_L"][j].std() * 1e3, raw["log_Teff"][j].std() * 1e3
    w = slice(max(1, k - 20), min(len(e) - 1, k + 20))
    jL = np.sqrt(np.mean((np.diff(L[max(0, k - 21):k + 22], 2) / 2) ** 2)) * 1e3
    jT = np.sqrt(np.mean((np.diff(T[max(0, k - 21):k + 22], 2) / 2) ** 2)) * 1e3
    out.append(f"{e[k]:6.1f} {ms[k]:7.4f} {L[k]:6.2f} | {sL:8.2f} {sT:11.2f} | {1.2533 * sL / np.sqrt(32):14.2f} {1.2533 * sT / np.sqrt(32):6.2f} | {jL:8.2f} {jT:6.2f}")
txt = "\n".join(out); print(txt); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "draw_spread.txt"), "w").write(txt + "\n")
