"""BCVAL2 checks: (1) ACS short vs long exposure: RGB residual (data-MIST) for stars measured in short (w=2) vs long (w=1)
exposures at overlapping magnitudes, clean clusters; (2) clean-cluster RGB-TO residuals vs TO magnitude and E(B-V);
(3) gct_vi (reddening-free Sirianni-synthetic test) for E(B-V)<=0.05 clean+named clusters."""
import sys
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/v2/work")
import numpy as np, pandas as pd, rstats
c = pd.read_csv(f"{rstats.STARS}/../summ/final_clusters.csv")
v = pd.read_csv(f"{rstats.STARS}/../summ/final_variants.csv")
cl = c[c.clean]
print("(1) short-long RGB residual difference at overlapping magnitudes (data-MIST):")
dd = []
for n in cl.ngc:
    d, m = rstats.load(n)
    s = rstats.select(d)
    s = s[s.region.isin(["RGB1", "RGB2", "RGB3"])]
    lo = s[(s.wV == 1) & (s.wI == 1)]; sh = s[(s.wV == 2) & (s.wI == 2)]
    if len(lo) < 5 or len(sh) < 5:
        print(f"  {n}: long {len(lo)} short {len(sh)} (skip)"); continue
    # overlapping F606W range
    a, b = max(lo.F606W.min(), sh.F606W.min()), min(lo.F606W.max(), sh.F606W.max())
    l2 = lo[(lo.F606W >= a - 0.3) & (lo.F606W <= b + 0.3)]; s2 = sh[(sh.F606W >= a - 0.3) & (sh.F606W <= b + 0.3)]
    if len(l2) < 5 or len(s2) < 5:
        print(f"  {n}: no overlap (long {lo.F606W.min():.2f}-{lo.F606W.max():.2f}, short {sh.F606W.min():.2f}-{sh.F606W.max():.2f})"); continue
    rl = (l2.C - l2.p_mist).values; rs = (s2.C - s2.p_mist).values
    rl = rl[rstats.clipmask(rl)]; rs = rs[rstats.clipmask(rs)]
    e = np.hypot(rl.std() / np.sqrt(len(rl)), rs.std() / np.sqrt(len(rs)))
    dd.append((rs.mean() - rl.mean(), e))
    print(f"  {n}: short-long {rs.mean() - rl.mean():+.4f} +- {e:.4f}  (n {len(rs)}, {len(rl)}; F606W {a:.2f}-{b:.2f})")
if dd:
    x = np.array(dd); w = 1 / x[:, 1] ** 2
    print(f"  weighted mean short-long {np.sum(w * x[:, 0]) / np.sum(w):+.4f} +- {np.sqrt(1 / np.sum(w)):.4f}")
print("(2) clean clusters: correlation of RGB-TO residual with TO magnitude and E(B-V):")
for t in ["mist", "marcs", "sirsyn", "sirobs"]:
    p1 = np.polyfit(cl.mTO, cl[t], 1); p2 = np.polyfit(cl.ebv, cl[t], 1)
    print(f"  {t:7s} slope vs mTO {p1[0]:+.4f}/mag (mTO {cl.mTO.min():.1f}-{cl.mTO.max():.1f}); vs E(B-V) {p2[0]:+.4f}/mag")
print("(3) gct_vi (GCT Sirianni-synthetic V-I minus Stetson V-I, RGB-TO) for E(B-V)<=0.05:")
x = c[(c.ebv <= 0.05) & c.gct_vi.notna()].sort_values("feh")
for _, r in x.iterrows():
    print(f"  {r.ngc:8s} feh {r.feh:+.2f} E {r.ebv:.2f} clean {r.clean!s:5s} gct_vi {r.gct_vi:+.4f}  sirsyn/0.72 {r.sirsyn / 0.72:+.4f}")
xc = x[x.clean]
print(f"  clean low-E mean gct_vi {xc.gct_vi.mean():+.4f} +- {xc.gct_vi.std(ddof=1) / np.sqrt(len(xc)):.4f} (N {len(xc)})")
print("rgb_long variant N:", v[(v.variant == "rgb_long") & v.clean & v.mist.notna()].shape[0])
