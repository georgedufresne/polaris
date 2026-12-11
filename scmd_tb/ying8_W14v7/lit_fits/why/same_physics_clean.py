"""Post-process same_physics_<CL>.csv: drop (run, age) rows whose reference OR W isochrone is defective (TO F606W, SGB F606W or the
TO-SGB gap more than 0.08 mag from that age's median over runs, or no RGB at M606 = 1.5), then re-tabulate.  usage: <CL>"""
import sys, numpy as np, pandas as pd
CL = sys.argv[1]; d = pd.read_csv(f"same_physics_{CL}.csv"); ref = "DSEP4" if CL == "M15" else "Ying"; wl = "DSEP4" if CL == "M15DY" else "W"
bad = np.zeros(len(d), bool)
for a in d.age.unique():
    s = d.age == a
    for side in ("w", "r"):
        for k in ("to_m", "sgb_m", "gap"):
            x = d.loc[s, f"{side}_{k}"]; bad[s.values] |= (np.abs(x - x.median()) > 0.08).values
        bad[s.values] |= d.loc[s, f"{side}_rgb1.5"].isna().values
L = [f"{CL}: W vs {ref}, defective isochrones dropped (|TO, SGB or gap - age median| > 0.08 mag, or no RGB at M606 1.5)"]
for a in sorted(d.age.unique()):
    s = d.age == a
    L.append(f" {a:.0f} Gyr: {s.sum()} (run, age) rows, dropped {int((bad & s.values).sum())} "
             f"(W-side {int(sum(((np.abs(d.loc[s,'w_'+k]-d.loc[s,'w_'+k].median())>0.08).values for k in ('to_m','sgb_m','gap'))).astype(bool).sum())}, "
             f"{ref}-side {int(sum(((np.abs(d.loc[s,'r_'+k]-d.loc[s,'r_'+k].median())>0.08).values for k in ('to_m','sgb_m','gap'))).astype(bool).sum())})")
g = d[~bad]
K = [("to_c", "TO colour"), ("to_m", "TO F606W"), ("to_mass", "TO mass"), ("sgb_m", "SGB F606W"), ("gap", "TO-SGB gap"),
     ("ms_c", "MS colour"), ("rgb2.5", "RGB colour M606=2.5"), ("rgb1.5", "RGB colour M606=1.5"), ("rgb2.5_rel", "RGB(2.5)-TO colour")]
for a in sorted(g.age.unique()):
    x = g[g.age == a]; L.append(f" {a:.0f} Gyr ({len(x)} runs):")
    for k, lab in K:
        dd = x[f"w_{k}"] - x[f"r_{k}"]
        L.append(f"   {lab:22s} W {x[f'w_{k}'].median():+.4f}  {ref} {x[f'r_{k}'].median():+.4f}  W-{ref} {dd.median():+.4f} ({dd.quantile(.16):+.4f} {dd.quantile(.84):+.4f})")
p = g.pivot(index="run", columns="age")
ages = sorted(g.age.unique())
L.append(" change per Gyr, median over runs that have both ages (W / ref, ratio of medians):")
for k, lab in K:
    s = f"   {lab:22s}"
    for a0, a1 in zip(ages[:-1], ages[1:]):
        w = ((p[(f"w_{k}", a1)] - p[(f"w_{k}", a0)]) / (a1 - a0)).dropna(); rr = ((p[(f"r_{k}", a1)] - p[(f"r_{k}", a0)]) / (a1 - a0)).dropna()
        s += f" | {a0:.0f}->{a1:.0f} (n={len(w)}): {w.median():+.4f} / {rr.median():+.4f} = {w.median()/rr.median() if rr.median() else np.nan:.2f}"
    L.append(s)
open(f"same_physics_{CL}_clean.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
