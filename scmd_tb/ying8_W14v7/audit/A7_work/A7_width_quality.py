"""Is the observed MS width excess carried by poorly measured stars?  Robust MS colour width (offset from the production
ridge, zp-corrected fit stars, F606W SGB+0.6..SGB+1.9) split by the ACS catalogue's quality columns: qfitV+qfitI (PSF-fit
quality), othv+othi (neighbour flux), Nv+Ni (number of exposures) -- quartiles of each, and the photometric error columns."""
import numpy as np
import pandas as pd
from A7_common import setup, fit_stars, robust_sigma
for cl in ["M15", "47Tuc", "M30", "M55", "NGC4147", "NGC5053", "NGC5466", "NGC6362"]:
    s = setup(cl)
    raw, keep, rc = fit_stars(s)
    q = pd.read_csv(s.obs_raw, sep=r"\s+", usecols=["err", "err.2", "Nv", "Ni", "othv", "othi", "qfitV", "qfitI"]).iloc[:len(raw)]
    o = np.argsort(rc.ridge.mag)
    off = raw.vi.values - np.interp(raw.v.values, rc.ridge.mag[o], rc.ridge.color[o])
    ms = keep & (raw.v.values > s.sgb_v + 0.6) & (raw.v.values < s.sgb_v + 1.9)
    # remove the magnitude trend of the width: centre per 0.1 mag
    b = np.digitize(raw.v.values, np.arange(s.sgb_v + 0.6, s.sgb_v + 1.91, 0.1))
    line = [f"{cl}: MS n {ms.sum()}, width all {robust_sigma(off[ms]):.4f}; catalogue colour error median {np.median(np.hypot(q['err'].values[ms], q['err.2'].values[ms])):.4f}"]
    for name, val in (("qfit", q.qfitV.values + q.qfitI.values), ("oth", q.othv.values + q.othi.values), ("Nexp", q.Nv.values + q.Ni.values)):
        v = val[ms]
        edges = np.nanpercentile(v, [0, 25, 50, 75, 100])
        ws = []
        for a, c in zip(edges[:-1], edges[1:]):
            m = (v >= a) & (v <= c)
            ws.append(f"{robust_sigma(off[ms][m]):.4f}")
        line.append(f"   {name} quartiles {np.round(edges, 3).tolist()}: width {' / '.join(ws)}")
    print("\n".join(line))
