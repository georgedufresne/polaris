"""Reweight the NGC 5466 strict posterior with the recommended priors. Usage: python -I reweight_ngc5466.py <weights.csv>"""
import sys
import numpy as np
import pandas as pd
R = 2.68
pw = pd.read_csv(sys.argv[1], usecols=["age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized"])
w = pw["P_KS_normalized"].to_numpy(); w = w / w.sum()
a = pw["age_gyr"].to_numpy(); mu = pw["distance_modulus"].to_numpy(); e = pw["extinction_ebv"].to_numpy()
m0 = mu - R * e
def st(g, lab):
    g = g / g.sum(); am = np.sum(g * a)
    print("  %-62s age %.2f +- %.2f (eff N %.0f)" % (lab, am, np.sqrt(np.sum(g * (a - am) ** 2)), 1 / np.sum(g ** 2)))
st(w, "strict posterior as is")
st(w * np.exp(-0.5 * ((m0 - 15.98) / .08) ** 2), "mu0 ~ N(15.98, 0.08)")
st(w * np.exp(-0.5 * ((m0 - 15.98) / .08) ** 2) * np.exp(-0.5 * ((e - .016) / .005) ** 2), "mu0 ~ N(15.98, 0.08) x E68 ~ N(0.016, 0.005)")
k = (mu <= 16.22)
st(w * k, "box cut mu606 <= 16.22 (proposed box top), existing grid")
k2 = k & (np.abs(e - .016) <= .0125)
st(w * k2, "box mu606 <= 16.22 and E68 0.0035-0.0285")
