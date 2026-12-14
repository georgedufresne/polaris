"""Validate Gaia DR3 GSPC synthetic V, I (JKC) against Stetson's ground-based standards in metal-poor GC fields
(dl/stetson/<NGC>.pos/.pho): cone 6' around the Stetson field centre, GSPC stars, nearest match < 0.5" (epoch-2016 positions;
cluster members' proper motions are a few mas/yr, negligible). Output dl/viz/gaia_stetson_<NGC>.csv and a summary."""
import sys, csv, io, subprocess
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/work")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
import s3_acs_vs_stetson as s3
V = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/dl/viz"
FLAG = int(sys.argv[1])
for cl in sys.argv[2:]:
    ngc = s3.CL[cl][1]
    s = s3.read_stetson(ngc)
    s = s[(s.sV < 0.02) & (s.sI < 0.02) & (s.V < 17.5)]
    ra0, dec0 = np.median(s.ra), np.median(s.dec)
    q = (f"SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag, s.v_jkc_mag, s.i_jkc_mag, s.v_jkc_flag, s.i_jkc_flag "
         f"FROM gaiadr3.gaia_source AS g JOIN gaiadr3.synthetic_photometry_gspc AS s ON s.source_id = g.source_id "
         f"WHERE 1 = CONTAINS(POINT(g.ra, g.dec), CIRCLE({ra0}, {dec0}, 0.1))")
    r = subprocess.run(["curl", "-sS", "--max-time", "100", "https://gea.esac.esa.int/tap-server/tap/sync", "--data-urlencode",
                        "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL", "--data-urlencode", "FORMAT=csv", "--data-urlencode",
                        f"QUERY={q}"], capture_output=True, text=True)
    g = pd.read_csv(io.StringIO(r.stdout))
    g.to_csv(f"{V}/gaia_stetson_{ngc}.csv", index=False)
    gx, gy = s3.tangent(g.ra.values, g.dec.values, ra0, dec0); sx, sy = s3.tangent(s.ra.values, s.dec.values, ra0, dec0)
    d, i = cKDTree(np.column_stack([gx, gy])).query(np.column_stack([sx, sy]), distance_upper_bound=0.5)
    ok = np.isfinite(d)
    m = s[ok].copy(); gg = g.iloc[i[ok]]
    m["dV"] = gg.v_jkc_mag.values - m.V.values; m["dI"] = gg.i_jkc_mag.values - m.I.values
    m["dVI"] = m.dV - m.dI; m["vi"] = m.V - m.I
    m = m[(np.abs(m.dV) < 0.2) & (gg.v_jkc_flag.values == FLAG) & (gg.i_jkc_flag.values == FLAG)]
    for lo, hi in ((0.4, 0.7), (0.7, 0.85), (0.85, 1.0), (1.0, 1.3)):
        x = m[(m.vi >= lo) & (m.vi < hi)]
        if len(x) >= 3:
            print(f"flag={FLAG} {cl:8s} V-I {lo:.2f}-{hi:.2f}: N {len(x):3d}  median Gaia-Stetson V {np.median(x.dV):+.3f}  I {np.median(x.dI):+.3f}  V-I {np.median(x.dVI):+.3f} (MAD {np.median(np.abs(x.dVI - np.median(x.dVI))):.3f})", flush=True)
