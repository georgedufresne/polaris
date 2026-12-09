#!/usr/bin/env python3
"""A2 audit: verify that the inverse-CDF draw used in ast.py (make_scmd_ast, lines 494-498), in Ying's MakeTestCMD.f90
(lines 167-175) and in the NGC 6791 pipeline (sample_imf) gives dN/dm ~ m^alpha.  Draw 2e6 masses in 0.58-0.81 Msun, fit
alpha by maximum likelihood (truncated power law) and by a log-log histogram slope."""
import numpy as np
from scipy.optimize import minimize_scalar

rs = np.random.RandomState(1)
m_lo, m_hi = 0.58, 0.81

def ours(r, a):                         # ast.py:494-498
    e = a + 1.0
    if abs(e) < 1e-9:
        return m_lo * (m_hi / m_lo) ** r
    return (r * (m_hi ** e - m_lo ** e) + m_lo ** e) ** (1 / e)

def ying(r, a):                         # MakeTestCMD.f90:167-175 (single precision there)
    m1 = np.float32(m_hi) ** np.float32(a + 1.) - np.float32(m_lo) ** np.float32(a + 1.)
    m2 = np.float32(m_lo) ** np.float32(a + 1.)
    powmass = np.float32(1.0) / np.float32(a + 1.)
    return (m1 * r.astype(np.float32) + m2) ** powmass

def nll(a, m):
    e = a + 1.0
    norm = np.log(m_hi / m_lo) if abs(e) < 1e-9 else (m_hi ** e - m_lo ** e) / e
    return -(a * np.log(m).sum() - len(m) * np.log(norm))

for a in (-2.35, -1.36, -1.0, -0.99, -0.84, -0.45, 0.03):
    r = rs.random_sample(2_000_000)
    for name, f in (("ours", ours), ("ying", ying)):
        if name == "ying" and abs(a + 1) < 1e-9:
            print(f"alpha {a:+.2f} {name}: (a+1)=0 -> powmass = 1/0 (Fortran gives Inf; m1 = 0 -> every mass = 1**Inf); unusable")
            continue
        m = f(r, a).astype(float)
        fit = minimize_scalar(lambda x: nll(x, m), bounds=(-5, 3), method="bounded").x
        h, edges = np.histogram(m, bins=20, range=(m_lo, m_hi))
        c = 0.5 * (edges[1:] + edges[:-1])
        sl = np.polyfit(np.log(c), np.log(h / np.diff(edges)), 1)[0]
        print(f"alpha {a:+.2f} {name}: ML fit {fit:+.3f}  log-log histogram slope of dN/dm {sl:+.3f}  "
              f"N(m<0.70)/N(m>=0.70) = {np.mean(m < 0.70) / np.mean(m >= 0.70):.3f}")
