"""Blue-straggler exclusion box and SGB point: how many ridge-band stars does the box remove, where is the observed ridge
relative to the box, and is sgb_v the ridge point 0.05 redder than the turnoff (Ying's definition)?"""
import numpy as np
from A7_common import setup, fit_stars
for cl in ["M15", "47Tuc", "M30", "M55", "NGC4147", "NGC5053", "NGC5466", "NGC6362"]:
    s = setup(cl)
    raw, keep, rc = fit_stars(s)
    (c0, c1), (m0, m1) = s.ridge_exclude[0]
    r = rc.ridge
    o = np.argsort(r.mag)
    # stars within the ridge band, ignoring the exclusion box
    inb = (raw.v > rc.mag_range[0]) & (raw.v < rc.mag_range[1]) & (raw.vi > rc.color_range[0]) & (raw.vi < rc.color_range[1])
    band = inb.values & (r.distance(raw.vi.values, raw.v.values) <= rc.width)
    inbox = (raw.vi > c0) & (raw.vi < c1) & (raw.v > m0) & (raw.v < m1)
    lost = band & inbox.values
    # ridge colour in the box's magnitude range (the ridge itself skips the box)
    mm = (r.mag > m0) & (r.mag < m1)
    to = r.color.min(); vto = r.mag[np.argmin(r.color)]
    # sgb: ridge point 0.05 redder than turnoff, bright side
    br = (r.mag < vto)
    j = np.argmin(np.abs(r.color[br] - (to + 0.05)))
    print(f"{cl}: box colour {c0:.3f}-{c1:.3f}, F606W {m0:.2f}-{m1:.2f}; ridge in that F606W range colour {r.color[mm].min():.3f}-{r.color[mm].max():.3f}"
          f" (red edge of box {c1:.3f}); ridge-band stars inside box {int(lost.sum())} of {int(band.sum())} ({lost.sum() / band.sum():.4f}); "
          f"all raw stars in box {int(inbox.sum())}")
    print(f"   ridge turnoff colour {to:.3f} at F606W {vto:.2f}; ridge point turnoff+0.05 on the bright side at F606W {r.mag[br][j]:.3f} "
          f"(setup sgb_v {s.sgb_v}); window {s.sgb_v - 2:.2f}-{s.sgb_v + 2:.2f}")
    # where in F606W are the lost stars, and their colour offset from the ridge
    if lost.sum():
        print(f"   lost stars F606W {raw.v[lost].min():.2f}-{raw.v[lost].max():.2f}, median {raw.v[lost].median():.2f}; colour median {raw.vi[lost].median():.3f}")
