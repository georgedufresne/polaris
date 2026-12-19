#!/usr/bin/env python3
"""Timing and sanity of gen_gc_iso_h.py on one GPU (2026-12-19): set 20814, 3 ages (12.0-12.2), z-factor 1.0, into
test/iso; then, for the 12.0 Gyr backbone, the 32-draw median vs H's central prediction (max |diff| per output)."""
import importlib.util, sys, time
import numpy as np
spec = importlib.util.spec_from_file_location("gen_h", "/dartfs-hpc/scratch/f007058/emul_W14/gc_h8/gen_gc_iso_h.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
g = m.g
g.CLUSTERS["m30w1000"]["ages"] = (12.0, 12.2)
sys.argv = ["x", "--cluster", "m30w1000", "--z-factor", "1.0", "--device", "cuda", "--outdir",
            "/dartfs-hpc/scratch/f007058/emul_W14/gc_h8/test/iso", "20814"]
t = time.time(); g.main(); print(f"3 ages incl. setup: {time.time() - t:.1f} s", flush=True)
H = m._H("cuda"); ah = m._age_head()
lh, default = H.fmt["label_header"], H.fmt["label_default"]
phys = m.phys_for(20814, g.CLUSTERS["m30w1000"]["vardir"], lh, default, "zero")
fw = g.feh_for_z(g.getz(phys[0], phys[2]) / 1.0, phys[2]); phys[lh.index("FeH")] = fw
p22 = np.asarray(phys[:22], float)[:len(ah.theta)]
eg, mg, LA = g.age_table(ah, p22, 0.10, 2.5, 1200)
mm, e = g.invert(ah, p22, eg, mg, LA, 12.0, 0.10, 2.5)
t = time.time(); md = m.median_draws(H, e, mm, phys); t1 = time.time() - t
t = time.time(); ce = H.predict(e, mm, phys=phys, method="central"); t2 = time.time() - t
print(f"12.0 Gyr, {len(e)} points: median of 32 draws {t1:.1f} s, central {t2:.1f} s", flush=True)
for k in ("log_Teff", "log_L", "log_g", "log_R"):
    d = md[k] - ce[k]; lo = mm < 0.75
    print(f"  {k}: median - central: max |d| {np.abs(d).max() * 1e3:.3f} mdex, median |d| MS (M<0.75) {np.median(np.abs(d[lo])) * 1e3:.3f}, post-TO {np.median(np.abs(d[~lo])) * 1e3:.3f} mdex")
