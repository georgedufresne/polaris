"""BCVAL2: per-cluster photometric-quality metric, independent of which transformation is right: robust scatter of the
residual (ACS - MIST prediction; the choice of transformation changes the scatter by <1 mmag) in each region, divided by
the scatter expected from the quoted errors (0.72 * ground sigma(V-I) (+) ACS sigma), plus the residual-profile jump
MS1 - TO and MS2 - MS1 (same colour range, so transformation-independent to ~2 mmag)."""
import glob, os, sys
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/v2/work")
import numpy as np, pandas as pd, rstats
rows = []
for f in sorted(glob.glob(f"{rstats.STARS}/*.json")):
    n = os.path.basename(f)[:-5]
    d, m = rstats.load(n)
    s = rstats.select(d)
    row = dict(ngc=n, feh=m["feh"], ebv=m["ebv"], mTO=m["mTO"])
    for reg in ["MS2", "MS1", "TO", "RGB1", "RGB2"]:
        x = s[s.region == reg]
        if len(x) < 10:
            continue
        r = (x.C - x.p_mist).values
        md = np.median(r); sr = 1.4826 * np.median(np.abs(r - md))
        se = np.median(np.sqrt((0.72 * np.hypot(x.eV, x.eI)) ** 2 + x.eV606 ** 2 + x.eI814 ** 2))
        row[f"q_{reg}"] = sr / se; row[f"med_{reg}"] = md; row[f"n_{reg}"] = len(x)
    rows.append(row)
q = pd.DataFrame(rows)
q["jump_MS1_TO"] = q.med_MS1 - q.med_TO
q["jump_MS2_MS1"] = q.med_MS2 - q.med_MS1
q.to_csv(f"{rstats.STARS}/../summ/quality.csv", index=False, float_format="%.4f")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(q[["ngc", "feh", "ebv", "mTO", "n_TO", "q_MS2", "q_MS1", "q_TO", "q_RGB1", "q_RGB2", "jump_MS1_TO", "jump_MS2_MS1"]]
      .sort_values("feh").round(4).to_string(index=False))
