"""BCVAL2 final: per-cluster RGB-TO residuals for the four transformations under baseline + systematic variants,
transformation-independent quality flags, pooled results vs [Fe/H] (cluster bootstrap).
Outputs v2/work/summ/final_clusters.csv, final_variants.csv, final_pooled.txt"""
import glob
import os
import sys

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/v2/work")
import numpy as np
import pandas as pd

import rstats

SUMM = f"{rstats.STARS}/../summ"
TR = ["mist", "marcs", "sirsyn", "sirobs"]
FLOOR = 0.006  # per-star floor added to the expected scatter in the quality ratio
VARIANTS = {
    "base": dict(),
    "dcx002": dict(cut=dict(dcx=0.002, fx=0.01)),
    "blendcorr": dict(corr=0.6),
    "allneigh": dict(cut=dict(fa=0.10, dca=0.005)),
    "strictq": dict(cut=dict(eg=0.03, sharp=0.25, chi=2.0)),
    "rgb1": dict(ra=("RGB1",)),
    "rgb2": dict(ra=("RGB2",)),
    "rgb3": dict(ra=("RGB3",)),
    "refMS1": dict(rb=("MS1",)),
    "outer": dict(outer=True),
    "inner": dict(inner=True),
    "rgb_long": dict(rgbw=1),
    "rgb_short": dict(rgbw=2),
}


def stats_variant(d, v):
    s = rstats.select(d, **v.get("cut", {}))
    if v.get("outer") or v.get("inner"):
        rm = np.median(s.R)
        s = s[s.R >= rm] if v.get("outer") else s[s.R < rm]
    if "corr" in v:
        for t in rstats.TR:
            s[t] = s[t] - v["corr"] * s.dCx  # residual r = C - p ; r + 0.6 dCx  <=>  p - 0.6 dCx
    if "rgbw" in v:
        w = v["rgbw"]
        s = s[~s.region.isin(["RGB1", "RGB2"]) | ((s.wV == w) & (s.wI == w))]
    ra = v.get("ra", ("RGB1", "RGB2")); rb = v.get("rb", ("TO",))
    st = rstats.region_stats(s, ra, rb, nboot=500)
    out = dict(nA=st["p_mist"]["nA"], nB=st["p_mist"]["nB"])
    for t in rstats.TR:
        out[t[2:]] = st[t]["AB"]; out["e_" + t[2:]] = st[t]["eAB"]
    xa = s[s.region.isin(ra)]; xb = s[s.region.isin(rb)]
    if len(xa) > 4 and len(xb) > 4:
        ga = (xa.VIg - xa.VI).values; gb = (xb.VIg - xb.VI).values
        ga = ga[rstats.clipmask(ga)]; gb = gb[rstats.clipmask(gb)]
        out["gct_vi"] = ga.mean() - gb.mean()
        out["VI_A"] = xa.VI.median(); out["VI_B"] = xb.VI.median()
    return out


def quality(d):
    s = rstats.select(d)
    q = {}
    for reg in ["MS1", "TO"]:
        x = s[s.region == reg]
        if len(x) < 10:
            q[f"q_{reg}"] = np.nan; q[f"med_{reg}"] = np.nan
            continue
        r = (x.C - x.p_mist).values
        md = np.median(r); sr = 1.4826 * np.median(np.abs(r - md))
        se = np.median(np.sqrt((0.72 * np.hypot(x.eV, x.eI)) ** 2 + x.eV606 ** 2 + x.eI814 ** 2 + FLOOR ** 2))
        q[f"q_{reg}"] = sr / se; q[f"med_{reg}"] = md
    q["jump"] = q["med_MS1"] - q["med_TO"]
    return q


def pooled(df, col, ecol, label, lines, nboot=2000, seed=3):
    """Weighted mean with errors inflated by sqrt(chi2/nu) and a cluster bootstrap; linear fit vs [Fe/H]."""
    x = df.dropna(subset=[col, ecol])
    if len(x) < 3:
        return
    w = 1 / x[ecol] ** 2
    m = np.sum(w * x[col]) / np.sum(w)
    chi = np.sum(w * (x[col] - m) ** 2) / (len(x) - 1)
    em = np.sqrt(1 / np.sum(w)) * np.sqrt(max(chi, 1))
    um = x[col].mean(); eum = x[col].std(ddof=1) / np.sqrt(len(x))
    rng = np.random.default_rng(seed)
    bs, bsl = [], []
    for _ in range(nboot):
        i = rng.integers(0, len(x), len(x))
        xb = x.iloc[i]
        bs.append(xb[col].mean())
        if xb.feh.std() > 0.05:
            bsl.append(np.polyfit(xb.feh, xb[col], 1))
    p = np.polyfit(x.feh, x[col], 1)
    bsl = np.array(bsl)
    sl = p[0]; esl = bsl[:, 0].std()
    at = lambda f: p[1] + p[0] * f  # noqa
    eat = lambda f: (bsl[:, 1] + bsl[:, 0] * f).std()  # noqa
    lines.append(f"{label:38s} {col:7s} N={len(x):2d}  wmean {m:+.4f}+-{em:.4f} (chi2/nu {chi:.1f})  mean {um:+.4f}+-{eum:.4f}"
                 f" (boot {np.std(bs):.4f}) scatter {x[col].std(ddof=1):.4f} | fit: slope {sl:+.4f}+-{esl:.4f}/dex,"
                 f" at -2.3 {at(-2.3):+.4f}+-{eat(-2.3):.4f}, -1.9 {at(-1.9):+.4f}+-{eat(-1.9):.4f},"
                 f" -1.5 {at(-1.5):+.4f}+-{eat(-1.5):.4f}, -0.8 {at(-0.8):+.4f}+-{eat(-0.8):.4f}")


def main():
    rows, vrows = [], []
    for f in sorted(glob.glob(f"{rstats.STARS}/*.json")):
        n = os.path.basename(f)[:-5]
        d, m = rstats.load(n)
        q = quality(d)
        for vn, v in VARIANTS.items():
            o = stats_variant(d, v)
            o.update(ngc=n, variant=vn, feh=m["feh"], ebv=m["ebv"], mTO=m["mTO"])
            vrows.append(o)
            if vn == "base":
                o2 = dict(o); o2.update(q); rows.append(o2)
        print(n, "done", flush=True)
    c = pd.DataFrame(rows); v = pd.DataFrame(vrows)
    c["clean"] = (c.q_TO < 1.5) & (c.q_MS1 < 1.5) & (c.jump.abs() < 0.01) & (c.nA >= 20) & (c.nB >= 40)
    c.to_csv(f"{SUMM}/final_clusters.csv", index=False, float_format="%.5f")
    v = v.merge(c[["ngc", "clean"]], on="ngc")
    v.to_csv(f"{SUMM}/final_variants.csv", index=False, float_format="%.5f")
    lines = []
    for vn in VARIANTS:
        x = v[(v.variant == vn) & v.clean]
        for t in TR:
            pooled(x, t, "e_" + t, f"clean/{vn}", lines)
        pooled(x.assign(e_gct=x.e_sirsyn / 0.72), "gct_vi", "e_gct", f"clean/{vn}", lines)
        lines.append("")
    for sel, lab in ((c.nA.ge(20) & c.nB.ge(40), "all(nA>=20,nB>=40)"),
                     (c.nA.ge(20) & c.nB.ge(40) & (c.ebv <= 0.15), "all, E(B-V)<=0.15")):
        x = c[sel]
        for t in TR:
            pooled(x, t, "e_" + t, lab, lines)
        lines.append("")
    open(f"{SUMM}/final_pooled.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
