"""BCVAL2 step 4: per-cluster residual statistics (observed ACS F606W-F814W minus predicted from ground V,I).
Common star sample for all transformations (clipped on the MIST residual), clipped means per region, RGB-minus-TO with
bootstrap errors. Import `select`, `region_stats` from other scripts; run as
python -I rstats.py NGC7099 [...] [--cut key=val ...] to print."""
import json
import sys

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/v2/work")
import numpy as np
import pandas as pd

STARS = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/v2/work/stars"
TR = ["p_mist", "p_marcs", "p_sirsyn", "p_sirobs"]
BASE = dict(eg=0.05, ng=3, sharp=0.5, chi=3.0, ea=0.02, q=0.05, oth=0.05, fu=1e9, dcu=1e9, fx=0.03, dcx=0.005, fa=1e9, dca=1e9, edge=6.0,
            dmatch=0.3, wflag=None, rmin=0.0, rmax=1e9, vary=None)


def load(ngc):
    d = pd.read_csv(f"{STARS}/{ngc}.csv")
    m = json.load(open(f"{STARS}/{ngc}.json"))
    return d, m


def select(d, **kw):
    c = dict(BASE); c.update(kw)
    k = ((d.eV < c["eg"]) & (d.eI < c["eg"]) & (d.NV >= c["ng"]) & (d.NI >= c["ng"]) & (d.sharp.abs() < c["sharp"])
         & (d.chi < c["chi"]) & (d.eV606 < c["ea"]) & (d.eI814 < c["ea"]) & (d.qV < c["q"]) & (d.qI < c["q"])
         & (d.othv < c["oth"]) & (d.othi < c["oth"]) & (d.fVu < c["fu"]) & (d.fIu < c["fu"]) & (d.dCu.abs() < c["dcu"])
         & (d.fVx < c["fx"]) & (d.fIx < c["fx"]) & (d.dCx.abs() < c["dcx"])
         & (d.fV < c["fa"]) & (d.fI < c["fa"]) & (d.dCa.abs() < c["dca"]) & (d.dedge > c["edge"])
         & (d.dmatch < c["dmatch"]) & d.onseq & (d.R >= c["rmin"]) & (d.R < c["rmax"]))
    if c["vary"] is not None:
        k &= d.vary < c["vary"]
    if c["wflag"] is not None:  # 'long' or 'short' (ACS w flag: 1 = long exposures, 2 = short), both bands
        w = 1 if c["wflag"] == "long" else 2
        k &= (d.wV == w) & (d.wI == w)
    for t in TR:
        k &= np.isfinite(d[t])
    return d[k].copy()


def clipmask(r, ns=3.0, it=6):
    k = np.isfinite(r)
    for _ in range(it):
        md = np.median(r[k]); s = 1.4826 * np.median(np.abs(r[k] - md))
        k2 = np.isfinite(r) & (np.abs(r - md) < ns * max(s, 1e-3))
        if (k2 == k).all():
            break
        k = k2
    return k


def region_stats(d, regs_a=("RGB1", "RGB2"), regs_b=("TO",), nboot=1000, seed=1, clip_on="p_mist"):
    """Mean residual (clipped, common sample) in region set A and B, A-B per transformation, bootstrap errors."""
    rng = np.random.default_rng(seed)
    out = {}
    sub = {}
    for name, regs in (("A", regs_a), ("B", regs_b)):
        x = d[d.region.isin(regs)]
        r = (x.C - x[clip_on]).values
        x = x[clipmask(r)]
        sub[name] = x
    for t in TR:
        ra = (sub["A"].C - sub["A"][t]).values; rb = (sub["B"].C - sub["B"][t]).values
        if len(ra) < 5 or len(rb) < 5:
            out[t] = dict(A=np.nan, B=np.nan, AB=np.nan, eAB=np.nan, nA=len(ra), nB=len(rb))
            continue
        bs = [rng.choice(ra, len(ra)).mean() - rng.choice(rb, len(rb)).mean() for _ in range(nboot)]
        out[t] = dict(A=ra.mean(), B=rb.mean(), AB=ra.mean() - rb.mean(), eAB=float(np.std(bs)), nA=len(ra), nB=len(rb),
                      sA=ra.std(), sB=rb.std())
    return out


def per_region(d, clip_on="p_mist"):
    rows = []
    for reg in ["MS2", "MS1", "TO", "RGB1", "RGB2", "RGB3"]:
        x = d[d.region == reg]
        if len(x) < 5:
            continue
        x = x[clipmask((x.C - x[clip_on]).values)]
        row = dict(region=reg, n=len(x), F606W=x.F606W.median(), VI=x.VI.median(), C=x.C.median(), logg=x.logg.median())
        for t in TR:
            r = x.C - x[t]
            row[t] = r.mean(); row["e_" + t] = r.std() / np.sqrt(len(r))
        row["VIg-VI"] = (x.VIg - x.VI).mean()
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if "=" not in a]
    kw = {}
    for a in sys.argv[1:]:
        if "=" in a:
            k, v = a.split("=")
            kw[k] = v if k == "wflag" else float(v)
    pd.set_option("display.width", 250); pd.set_option("display.precision", 4)
    for n in args:
        d, m = load(n)
        s = select(d, **kw)
        print(n, m["feh"], m["ebv"], "matched", len(d), "selected", len(s))
        print(per_region(s).to_string(index=False))
        st = region_stats(s)
        print("RGB(1+2)-TO:", {t: f"{v['AB']:+.4f}+-{v['eAB']:.4f} (nA {v['nA']}, nB {v['nB']})" for t, v in st.items()})
