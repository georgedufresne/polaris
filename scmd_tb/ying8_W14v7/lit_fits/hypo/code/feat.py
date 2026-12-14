"""Feature code of lit_fits/why/same_physics.py (copied verbatim, made importable): W block reader, Ying h5 reader, features.
Features (absolute F606W, colour F606W-F814W): turnoff (bluest point, M < 1.2), SGB point (first point 0.05 redder than
the TO on the bright side), gap = TO - SGB F606W, MS colour (TO+0.6..2.4 mag), RGB colour at fixed M606 (2.5, 1.5) and
relative to the TO colour."""
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import BCTable  # noqa


def w_block(path, age):
    """One age of a fixed-width W file by binary search (as tests/medoid_4147.py): mass, log L, log Teff, log g."""
    with open(path, "rb") as fh:
        hdr = 0
        for line in fh:
            if not line.startswith(b"#"): break
            hdr += len(line)
        rl = len(line); n = (os.path.getsize(path) - hdr) // rl; t = age * 1e9
        def age_at(i):
            fh.seek(hdr + i * rl); return float(fh.read(rl)[29:57])
        def first(pred):
            lo, hi = 0, n
            while lo < hi:
                mid = (lo + hi) // 2
                if pred(age_at(mid)): hi = mid
                else: lo = mid + 1
            return lo
        a, b = first(lambda x: x >= t * (1 - 1e-6)), first(lambda x: x > t * (1 + 1e-6))
        fh.seek(hdr + a * rl)
        d = np.loadtxt(fh.read((b - a) * rl).decode().splitlines(), usecols=(2, 7, 10, 12))
    return d


def mags(d, bc):
    m = bc.absolute(pd.DataFrame({"initial_mass": d[:, 0], "log_L": d[:, 1], "log_Teff": d[:, 2], "log_g": d[:, 3]}))
    return d[:, 0], np.asarray(m["F606W"]), np.asarray(m["F606W"] - m["F814W"])


def y_block(h5, run, age):
    g = h5[f"{run}/isochrones/cmd/{int(round(age * 1000))}"]
    cols = [x.decode() for x in g["block0_items"][()]]; v = g["block0_values"][()]
    return v[:, cols.index("Mass")], v[:, cols.index("F606W")], v[:, cols.index("F814W")]  # his "F814W" column = colour


def feats(mass, m606, col):
    o = np.argsort(mass); mass, m, c = mass[o], m606[o], col[o]
    tip = int(np.argmin(m)); mass, m, c = mass[:tip + 1], m[:tip + 1], c[:tip + 1]
    i = int(np.argmin(np.where(mass < 1.2, c, 9))); j = i + int(np.argmax(c[i:] >= c[i] + 0.05))
    s = (m > m[i] + 0.5) & (m < m[i] + 2.5); oo = np.argsort(m[s])
    ms = np.mean(np.interp(np.linspace(m[i] + 0.6, m[i] + 2.4, 40), m[s][oo], c[s][oo]))
    r = slice(j, None); rm, rc = m[r], c[r]; oo = np.argsort(rm)
    out = dict(to_c=c[i], to_m=m[i], to_mass=mass[i], sgb_m=m[j], sgb_c=c[j], gap=m[i] - m[j], ms_c=ms)
    for M in (2.5, 1.5):
        out[f"rgb{M}"] = np.interp(M, rm[oo], rc[oo]) if rm.min() < M else np.nan
        out[f"rgb{M}_rel"] = out[f"rgb{M}"] - c[i]
    return out


def theo_blocks(path):
    """iso2-format isochrone file (Ying's feh227.<run>, t3/out/iso2.<run>) -> {age_Myr: array(mass, logL, logTeff, logg,
    F606W, F606W-F814W)}"""
    out, lines, i = {}, open(path).read().split("\n"), 0
    while i < len(lines):
        if lines[i].startswith("#NPTS"):
            h = lines[i + 1].lstrip("#").split()
            n, age = int(h[0]), float(h[3].rstrip("."))
            out[round(age)] = np.array([[float(p[1]), float(p[4]), float(p[3]), float(p[2]), float(p[-2]), float(p[-1])]
                                        for p in (r.split() for r in lines[i + 3:i + 3 + n])])
            i += 3 + n
        else:
            i += 1
    return out
