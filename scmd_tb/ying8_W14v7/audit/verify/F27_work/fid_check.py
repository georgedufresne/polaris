"""Compare Ying's iso_fit fiducial (<CL>_obs_iso.dat) with inputs/<CL>/fiducial_lines.csv and with the running median colour
of his 2D-KS fit stars; also how many 2D-KS fit stars lie in the fiducial fit's V window."""
import numpy as np, pandas as pd
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"; I = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs"
for cl in ("M30", "M55"):
    a = pd.read_csv(f"{C}/{cl}/simulateCMD/{cl}_obs_iso.dat"); b = pd.read_csv(f"{I}/{cl}/fiducial_lines.csv")
    b = b.sort_values("v"); bi = np.interp(a.v, b.v, b.vi)
    print(cl, "obs_iso V", a.v.min().round(2), a.v.max().round(2), "| fiducial_lines V", b.v.min().round(2), b.v.max().round(2),
          "| max|dvi| obs_iso - fiducial_lines in overlap: %.4f" % np.nanmax(np.abs(a.vi - bi)[(a.v > b.v.min()) & (a.v < b.v.max())]))
    s = pd.read_csv(f"{I}/{cl}/ying_{cl}_fitstars_2dKS_ZPCR.dat", sep=r"\s+|,", engine="python")
    print("  fitstar cols", list(s.columns)[:6], len(s))
    cols = [c.lower() for c in s.columns]; s.columns = cols
    if "vi" not in cols and "i" in cols: s["vi"] = s["v"] - s["i"]
    if "v" in cols:
        print("  fit stars V range %.2f-%.2f; in obs_iso window: %d" % (s.v.min(), s.v.max(), ((s.v > a.v.min()) & (s.v < a.v.max())).sum()))
        for v0 in np.arange(a.v.min() + 0.25, a.v.max(), 0.5):
            m = (s.v > v0 - 0.1) & (s.v < v0 + 0.1)
            if m.sum() > 10:
                print("   V %.2f  n %4d  median vi %.4f  obs_iso %.4f  diff %+.4f" % (v0, m.sum(), s.vi[m].median(), np.interp(v0, a.v, a.vi), s.vi[m].median() - np.interp(v0, a.v, a.vi)))
