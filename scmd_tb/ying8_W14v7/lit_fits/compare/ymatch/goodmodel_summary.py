#!/usr/bin/env python3
"""Summary of goodmodel.py: does a better mass function make the models fit, and what is the age gap then?
Per set and model: best age at Ying's global slope (-0.8), at the literature local slope (-0.3), and with the slope
profiled (best over -0.8 .. +0.4); the KS at each; then the gaps W - real, Ying - real, W - Ying (per set; median and
spread over the sets), and how many sets prefer each slope.
    goodmodel_summary.py -> goodmodel_summary.txt, goodmodel_summary.png"""
import glob, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); INK, MUTED = "#1a1a1a", "#5f5e5a"
C = {"real": "#1a1a1a", "realnosw": "#888780", "W": "#257de0", "Y": "#f47230"}
NAME = {"real": "real tracks", "realnosw": "real tracks, no 0.69 Msun switch", "W": "W (Ying-matched)", "Y": "Ying's isochrones"}
NULL_SD = 0.00386
d = pd.concat([pd.read_csv(f) for f in glob.glob(f"{HERE}/goodmodel/*.csv")])
out = []
rows = []
for (run, model), x in d.groupby(["run", "model"]):
    r = dict(run=run, model=model)
    for lab, sel in (("a08", x.alpha == -0.8), ("a03", x.alpha == -0.3), ("prof", x.alpha > -9)):
        y = x[sel]
        if y.empty:
            continue
        b = y.loc[y.ks.idxmin()]
        r[f"age_{lab}"], r[f"ks_{lab}"], r[f"alpha_{lab}"] = b.age, b.ks, b.alpha
    rows.append(r)
R = pd.DataFrame(rows)
out.append("per set and model: best age (KS) at alpha -0.8 | at -0.3 | slope profiled (best alpha)")
for _, r in R.sort_values(["run", "model"]).iterrows():
    out.append(f"  {r.run} {r.model:8s}: {r.get('age_a08', np.nan):5.1f} ({r.get('ks_a08', np.nan):.4f}) | {r.get('age_a03', np.nan):5.1f} "
               f"({r.get('ks_a03', np.nan):.4f}) | {r.get('age_prof', np.nan):5.1f} ({r.get('ks_prof', np.nan):.4f}, alpha {r.get('alpha_prof', np.nan):+.1f})")
out.append("\nfit improvement from the slope (KS at -0.8 minus profiled, in null sd), median over sets:")
for m, x in R.groupby("model"):
    out.append(f"  {NAME[m]:34s}: {np.median((x.ks_a08 - x.ks_prof) / NULL_SD):+.2f} sd; preferred slopes {x.alpha_prof.value_counts().to_dict()}")
out.append("\nage gaps per set (median; 16-84 %), each model at its own best:")
P = {lab: R.pivot(index="run", columns="model", values=f"age_{lab}") for lab in ("a08", "a03", "prof")}
for lab, name in (("a08", "slope -0.8 (Ying's)"), ("a03", "slope -0.3 (literature local)"), ("prof", "slope profiled")):
    p = P[lab]
    for a, b in (("W", "real"), ("Y", "real"), ("W", "Y"), ("realnosw", "real")):
        if a in p and b in p:
            g = (p[a] - p[b]).dropna()
            if len(g):
                out.append(f"  {name:30s} {a:8s} - {b:5s}: {np.median(g):+.2f} Gyr ({np.percentile(g, 16):+.2f} .. {np.percentile(g, 84):+.2f}; {len(g)} sets)")
    out.append("  " + "  ".join(f"{NAME[m]} median age {p[m].median():.1f}" for m in p.columns))
txt = "\n".join(out); open(f"{HERE}/goodmodel_summary.txt", "w").write(txt + "\n"); print(txt)

fig, axs = plt.subplots(1, 3, figsize=(18, 5.2))
for ax in axs:
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
for m, col in C.items():
    x = d[d.model == m]
    if x.empty:
        continue
    for ax, sel, ttl in ((axs[0], x.alpha == -0.8, "slope −0.8 (Ying's global value)"), (axs[1], x.alpha == -0.3, "slope −0.3 (M30's local value)")):
        g = x[sel].groupby("age").ks.median()
        ax.plot(g.index, g.values, color=col, lw=2, marker="o", label=NAME[m]); ax.set_title(ttl, fontsize=10, color=INK, loc="left")
    g = x.groupby(["run", "age"]).ks.min().groupby("age").median()
    axs[2].plot(g.index, g.values, color=col, lw=2, marker="o", label=NAME[m])
axs[2].set_title("slope free (best per set and age)", fontsize=10, color=INK, loc="left")
for ax in axs:
    ax.set_xlabel("Age (Gyr)", color=INK); ax.set_ylabel("median best KS over the sets (lower = better)", color=INK)
axs[0].legend(frameon=False, fontsize=8)
fig.suptitle("M30, same 6 physics sets: fit quality by age for each isochrone set, with Ying's global mass-function slope, "
             "M30's local slope, and the slope fitted", fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.05, right=0.99, top=0.85, bottom=0.12, wspace=0.25)
fig.savefig(f"{HERE}/goodmodel_summary.png", dpi=125, facecolor="white")
