#!/usr/bin/env python3
"""F35 verify: does the NGC 6791 PDMF slope (-1.02 used everywhere vs ~-0.2 measured flat MF) move the 2D-KS age?

Frozen NGC 6791 pipeline (Setup() defaults: Gaia regional-scatter model, quota from the mock's G counts, KS window
BP-RP 0.9-1.7, G 16.25-18.0, 95th-percentile KS).  Run 22098 (the run the referee mock was drawn from), truth 8.3 Gyr,
DM 13.28, E(B-V) 0.20.  Reference CMDs drawn with slope R, fitted with model slope F over an age x DM grid (E fixed at
truth), each cell's KS averaged over NSEED model draws (common random numbers across cells).
"""
import sys, time, itertools
import numpy as np
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.pipeline import Setup, Context, _window   # noqa: E402
from isochronetoolbox.scmd.stats import rank2d, ks_2d                # noqa: E402

RUN, AGE0, DM0, E0 = 22098, 8.3, 13.28, 0.20
AGES = [round(7.7 + 0.1 * i, 1) for i in range(13)]          # 7.7 .. 8.9
DMS = [round(13.20 + 0.02 * i, 2) for i in range(9)]          # 13.20 .. 13.36
NSEED, NREF = int(sys.argv[1]) if len(sys.argv) > 1 else 3, int(sys.argv[2]) if len(sys.argv) > 2 else 3
SLOPES = (-1.02, -0.2)

ctx = {a: Context(Setup(imf_slope=a)) for a in SLOPES}
c0 = ctx[-1.02]
win = c0.s.ks_window
t0 = time.time()
# references
refs = {}
for R in SLOPES:
    _, make = ctx[R].model(RUN, AGE0)
    for k in range(NREF):
        cat = make(np.random.RandomState(1000 + k), DM0, E0)
        p = c0.points(cat); p = p[_window(p, win)]
        refs[(R, k)] = (p, rank2d(p) / len(p))
print(f"refs built {time.time()-t0:.1f}s; n in KS window:", {k: len(v[0]) for k, v in refs.items()}, flush=True)

# model catalogues: for each fit slope, age, dm, seed
res = {}   # (F, R, k) -> array [age, dm] mean KS
for F in SLOPES:
    arr = {(R, k): np.zeros((len(AGES), len(DMS))) for R in SLOPES for k in range(NREF)}
    for ia, age in enumerate(AGES):
        _, make = ctx[F].model(RUN, age)
        for idm, dm in enumerate(DMS):
            for s in range(NSEED):
                cat = make(np.random.RandomState(7 + s), dm, E0)
                sim = c0.points(cat); sim = sim[_window(sim, win)]
                for (R, k), (ref, cdf) in refs.items():
                    arr[(R, k)][ia, idm] += ks_2d(ref, sim, cdf, 95.0)[0] / NSEED
        print(f"F {F} age {age} done {time.time()-t0:.0f}s", flush=True)
    for key, a in arr.items():
        res[(F,) + key] = a

rows = []
for (F, R, k), a in sorted(res.items()):
    ia, idm = np.unravel_index(np.argmin(a), a.shape)
    w = (a <= 0.0468).astype(float)          # the NGC 6791 KS cut, flat weights
    wa = (w.sum(1) @ np.array(AGES)) / w.sum() if w.sum() else np.nan
    prof = a.min(1)
    rows.append((F, R, k, AGES[ia], DMS[idm], a.min(), wa, int(w.sum())))
    print(f"fit {F:+.2f} ref {R:+.2f} #{k}: best age {AGES[ia]} DM {DMS[idm]} KS {a.min():.4f}; "
          f"mean age of cells KS<=0.0468 {wa:.3f} (n={int(w.sum())}); age profile min-KS: "
          + " ".join(f"{x:.3f}" for x in prof), flush=True)
np.save(sys.argv[3] if len(sys.argv) > 3 else "slope_age_test.npy", {str(k): v for k, v in res.items()}, allow_pickle=True)
print("summary (mean over refs): fit slope, ref slope, best age, cut-weighted age")
for F, R in itertools.product(SLOPES, SLOPES):
    sel = [r for r in rows if r[0] == F and r[1] == R]
    print(f"  fit {F:+.2f} ref {R:+.2f}: best age {np.mean([r[3] for r in sel]):.3f} +- {np.std([r[3] for r in sel]):.3f}; "
          f"cut-weighted {np.nanmean([r[6] for r in sel]):.3f}; best DM {np.mean([r[4] for r in sel]):.3f}")
print(f"total {time.time()-t0:.0f}s")
