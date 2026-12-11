"""Figure for WHY.md item 3/4: observed minus model ridge colour vs F606W, and Hess residual maps, for M30 and M55:
W best 12 Gyr cell, W best old cell, Ying-iso 12 Gyr cell (from resid_<label>_<tag>.npz) -> why/ridge_residuals.png"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
cells = {"M30": [("M30W", "young", "W 12.0 Gyr (21098)", "#d62728"), ("M30W", "old", "W 16.5 Gyr (20814)", "#1f77b4"),
                 ("M30Y", "young", "Ying-iso 12.0 Gyr (20264)", "#2ca02c")],
         "M55": [("M55W", "young", "W 12.0 Gyr (21285)", "#d62728"), ("M55W", "old", "W 17.0 Gyr (20441)", "#1f77b4"),
                 ("M55Y", "young", "Ying-iso 12.0 Gyr (20636)", "#2ca02c")]}
sgb = {"M30": 18.0, "M55": 17.29}
fig, ax = plt.subplots(2, 4, figsize=(17, 9.5), gridspec_kw=dict(width_ratios=[1.3, 1, 1, 1]))
for i, cl in enumerate(cells):
    a = ax[i, 0]
    for lab, tag, name, col in cells[cl]:
        z = np.load(f"resid_{lab}_{tag}.npz")
        a.plot(z["ridge_obs"] - z["ridge_mod"], z["ridge_v"] + 0.025, color=col, lw=1.6, label=f"{name}: KS {float(z['ks']):.4f}")
    a.axvline(0, color="k", lw=0.6); a.axhline(sgb[cl], color="grey", ls=":", lw=0.8); a.text(0.06, sgb[cl] - 0.05, "SGB", color="grey", fontsize=8)
    a.set_xlim(-0.12, 0.08); a.invert_yaxis(); a.set_xlabel("ridge colour, data - model (F606W-F814W)"); a.set_ylabel("F606W")
    a.set_title(f"{cl}: ridge, data - model (negative = model redder)", fontsize=10); a.legend(fontsize=8, loc="lower left")
    for j, (lab, tag, name, col) in enumerate(cells[cl]):
        z = np.load(f"resid_{lab}_{tag}.npz"); Ho, Hm = z["Ho"], z["Hm"]
        R = (Ho - Hm) / np.sqrt(Hm + 1.0)
        b = ax[i, j + 1]
        im = b.imshow(R.T, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-4, vmax=4,
                      extent=[z["CB"][0], z["CB"][-1], z["VB"][0], z["VB"][-1]])
        b.set_xlim(z["CB"][0] + 0.05, z["CB"][0] + 0.55); b.invert_yaxis(); b.set_title(f"{cl} {name}", fontsize=9)
        b.set_xlabel("F606W-F814W")
fig.colorbar(im, ax=ax[:, 1:].ravel().tolist(), shrink=0.6, label="(data - model)/sqrt(model + 1), 0.01 x 0.1 mag bins")
fig.suptitle("M30 / M55: W's 12 Gyr cells have a lower RGB and SGB too red against a matched turnoff; Ying's 12 Gyr isochrones and W at 16.5-17 Gyr do not", fontsize=11)
fig.savefig("ridge_residuals.png", dpi=110, bbox_inches="tight"); print("ok")
