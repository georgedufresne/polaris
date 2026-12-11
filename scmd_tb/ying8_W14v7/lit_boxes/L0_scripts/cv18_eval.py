"""Evaluate Casagrande & VandenBerg 2018 (arXiv:1806.01953) Table tab:tabler Gaia DR2 fits, per nominal E(B-V)."""
C = {"G": (1.4013, 3.1406, -1.5626, -0.0101), "BP": (1.7895, 4.2355, -2.7071, -0.0253), "RP": (1.8593, 0.3985, -0.1771, 0.0026)}
R = lambda f, T, z: C[f][0] + T / 1e4 * (C[f][1] + C[f][2] * T / 1e4) + C[f][3] * z
print("means <R>: G 2.740 BP 3.374 RP 2.035 -> E(BP-RP)/E = 1.339")
print(f"{'Teff':>5} {'FeH':>5} {'R_G':>6} {'R_BP':>6} {'R_RP':>6} {'E(BP-RP)':>8}")
for z in (-2.0, -1.0, 0.0, 0.25, 0.30):
    for T in (5250, 5500, 5600, 5800, 6000, 6250, 6500, 7000):
        g, b, r = (R(f, T, z) for f in ("G", "BP", "RP"))
        print(f"{T:5d} {z:5.2f} {g:6.3f} {b:6.3f} {r:6.3f} {b-r:8.3f}")
