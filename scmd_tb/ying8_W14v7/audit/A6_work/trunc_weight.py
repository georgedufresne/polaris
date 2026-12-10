"""A6: weight and best-KS of W 'truncated' ages (emul_W14/gc_v7/truncated_<key>.tsv) in each W fit; and what part of the
isochrone a truncated block loses (mass/logL/logTeff coverage vs the neighbouring ages). Read-only."""
import os, sys
import numpy as np, pandas as pd
G = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
S = "/dartfs-hpc/scratch/f007058/scmd_tb"
FITS = {"m15w1000": f"{S}/m15_final_W14v7_1000_refined", "47tuc": f"{S}/tuc_final_W14v7_refined"}
for cl, k in [("NGC4147", "ngc4147w1000"), ("NGC5053", "ngc5053w1000"), ("NGC5466", "ngc5466w1000"),
              ("NGC6362", "ngc6362w1000"), ("M55", "m55w1000"), ("M30", "m30w1000")]:
    FITS[k] = f"{S}/ying8_W14v7/fits/{cl}_refined"

def w_block(path, age):
    with open(path, "rb") as fh:
        hdr = 0
        for line in fh:
            if not line.startswith(b"#"):
                break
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
        d = np.loadtxt(fh.read((b - a) * rl).decode().splitlines(), usecols=(0, 2, 7, 10, 12))
    return d

mode = (sys.argv[1] if len(sys.argv) > 1 else "none") if __name__ == "__main__" else "none"
for key, fit in (FITS.items() if mode != "none" else []):
    T = pd.read_csv(f"{G}/truncated_{key}.tsv", sep="\t")
    tset = set(zip(T.run.astype(int), np.round(T.age, 1)))
    if mode == "weight":
        out = [f"{key}: {len(T)} truncated ages in {T.run.nunique()} runs"]
        for post in ("posterior_strict",):
            p = f"{fit}/{post}/posterior_weights.csv"
            if not os.path.exists(p):
                # some fits name variants (e.g. _yingbox, _D17)
                cand = [d for d in os.listdir(fit) if d.startswith("posterior_strict")]
                p = f"{fit}/{cand[0]}/posterior_weights.csv" if cand else None
            if p is None: continue
            W = pd.read_csv(p, usecols=["simulation_id", "age_gyr", "P_KS_normalized"])
            on = np.array([(int(r), round(a, 1)) in tset for r, a in zip(W.simulation_id, W.age_gyr)])
            out.append(f"  {os.path.basename(os.path.dirname(p))}: weight on truncated cells {W.P_KS_normalized[on].sum():.4f} "
                       f"({on.sum()} of {len(W)} cells)")
        C = pd.read_csv(f"{fit}/combined_2d_ks_results.csv", usecols=["simulation_id", "age_gyr", "ks_statistic"])
        best = C.groupby(["simulation_id", "age_gyr"]).ks_statistic.min()
        d = []
        for r, a in tset:
            if (r, a) not in best.index: d.append(np.nan); continue
            nb = [best.get((r, round(a + s, 1)), np.nan) for s in (-0.1, 0.1)]
            d.append(best[(r, a)] - np.nanmean(nb))
        d = np.array(d)
        out.append(f"  best KS at truncated age minus neighbours' mean: median {np.nanmedian(d):+.4f}, min {np.nanmin(d):+.4f}, "
                   f"n<-0.002: {np.sum(d < -0.002)}, missing from table: {np.isnan(d).sum()}")
        print("\n".join(out), flush=True)
    else:
        rows = T.sample(min(4, len(T)), random_state=1) if len(T) else T
        for _, r in rows.iterrows():
            path = f"{G}/iso_{key}/{int(r.run)}/isos/isochrones_example.txt"
            s = []
            for a in (round(r.age - 0.1, 1), round(r.age, 1), round(r.age + 0.1, 1)):
                try: d = w_block(path, a)
                except Exception as e: s.append(f"{a}: ERR"); continue
                if d.ndim < 2 or not len(d): s.append(f"{a}: empty"); continue
                s.append(f"{a}: n{len(d)} EEP {d[:,0].min():.0f}-{d[:,0].max():.0f} m {d[:,1].min():.3f}-{d[:,1].max():.4f} logL {d[:,2].min():.2f}-{d[:,2].max():.2f}")
            print(f"{key} {int(r.run)}: " + " | ".join(s), flush=True)
