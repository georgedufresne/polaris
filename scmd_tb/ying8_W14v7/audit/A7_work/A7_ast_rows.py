"""AST provenance: does row k of <NGC>A.XYVIQ belong to input k of ARTSTAR.LIST (column 19 = input number), do positions
agree for recovered stars, do the setup AST tables equal ARTSTAR.LIST + A.XYVIQ, and how is NGC 6362's partial run
distributed (radius, magnitude, position) against the full input list."""
import numpy as np
import pandas as pd
ACS = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/acs"
IN = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs"
CL = {"M15": ("NGC7078.M15", "NGC7078", "/dartfs-hpc/scratch/f007058/scmd_tb/m15_grid_d4/inputs/M15artstars.csv"),
      "47Tuc": ("NGC0104.47T", "NGC0104", "/dartfs-hpc/scratch/f007058/Files_from_Martin/47Tuc_data/47Tucartstars.dat"),
      "M30": ("NGC7099.M30", "NGC7099", f"{IN}/M30/M30artstars.csv"),
      "M55": ("NGC6809.M55", "NGC6809", f"{IN}/M55/M55artstars.csv"),
      "NGC4147": ("NGC4147", "NGC4147", f"{IN}/NGC4147/NGC4147artstars.csv"),
      "NGC5053": ("NGC5053", "NGC5053", f"{IN}/NGC5053/NGC5053artstars.csv"),
      "NGC5466": ("NGC5466", "NGC5466", f"{IN}/NGC5466/NGC5466artstars.csv"),
      "NGC6362": ("NGC6362", "NGC6362", f"{IN}/NGC6362/NGC6362artstars.csv")}
for cl, (d, n, tab) in CL.items():
    a = f"{ACS}/{d}/final/ARTS"
    inp = np.loadtxt(f"{a}/ARTSTAR.LIST", comments="#", usecols=(0, 1, 2, 3, 4))
    out = np.loadtxt(f"{a}/{n}A.XYVIQ", usecols=(0, 1, 2, 3, 18, 19, 20, 21, 22))
    ids = out[:, 4].astype(int)
    seq = np.array_equal(ids, np.arange(1, len(out) + 1))
    # columns 20-21 of A.XYVIQ repeat x, y (2 decimals): compare with the input to see which position they hold
    k = ids - 1
    dpos = np.hypot(inp[k, 0] - out[:, 0], inp[k, 1] - out[:, 1])
    rec = (dpos < 0.5) & (np.abs(inp[k, 2] - out[:, 2]) < 0.75) & (np.abs(inp[k, 3] - out[:, 3]) < 0.75)
    # what happens to non-recovered stars' output values
    lost_vals = out[~rec, 2]
    print(f"{cl}: inputs {len(inp)}, outputs {len(out)}, ids 1..n in order: {seq}; recovered (0.5 px, 0.75 mag) {rec.mean():.3f};"
          f" median |dpos| {np.median(dpos):.3f} px; |dpos| > 5 px: {(dpos > 5).sum()}; non-recovered with output mag > 0 (no detection?): {(lost_vals > 0).sum()}")
    t = pd.read_csv(tab)
    tt = t[["InputX", "InputY", "InputF606W", "InputF814W", "OutputX", "OutputY", "OutputF606W", "OutputF814W"]].values
    ref = np.column_stack([inp[:len(out), :4], out[:, :4]])
    same = tt.shape == ref.shape and np.allclose(tt, ref, atol=6e-4)
    print(f"   setup AST table {tab.split('/')[-1]}: rows {len(tt)}, equals ARTSTAR.LIST + A.XYVIQ cols 1-4: {same}"
          + ("" if same else f" (max diff {np.abs(tt - ref).max() if tt.shape == ref.shape else 'shape'})"))
    r = inp[:, 4]
    if len(out) < len(inp):
        used = np.zeros(len(inp), bool); used[:len(out)] = True
        print(f"   PARTIAL: used inputs 1-{len(out)}; radius (rart) percentiles used / dropped: "
              f"{np.percentile(r[used], [10, 50, 90]).round(0)} / {np.percentile(r[~used], [10, 50, 90]).round(0)}")
        print(f"   F606W_inst percentiles used / dropped: {np.percentile(inp[used, 2], [10, 50, 90]).round(2)} / {np.percentile(inp[~used, 2], [10, 50, 90]).round(2)}")
        print(f"   x,y means used / dropped: {inp[used, 0].mean():.0f},{inp[used, 1].mean():.0f} / {inp[~used, 0].mean():.0f},{inp[~used, 1].mean():.0f}")
        # KS-type check of the radius distribution
        from scipy.stats import ks_2samp
        print(f"   2-sample KS used vs dropped: radius p = {ks_2samp(r[used], r[~used]).pvalue:.3f}, F606W p = {ks_2samp(inp[used, 2], inp[~used, 2]).pvalue:.3f}")
    # input distribution in radius and magnitude
    h = np.histogram(r, [0, 100, 200, 400, 800, 1600, 3200, 5000])[0]
    print(f"   input radius histogram (0,100,200,400,800,1600,3200,5000 px): {h}; F606W_inst range {inp[:, 2].min():.2f} to {inp[:, 2].max():.2f}")
