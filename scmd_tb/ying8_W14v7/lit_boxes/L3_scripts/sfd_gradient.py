"""Plane fit of SFD E(B-V) around a position (gradient in mag/arcmin, E positive = east). Usage: python -I sfd_gradient.py <fits> <ra0> <dec0>"""
import sys, numpy as np
f, ra0, de0 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
raw = open(f, "rb").read(); hdr = {}
for k in range(0, 2880 * 10, 80):
    card = raw[k:k + 80].decode("ascii", "replace")
    if card[:8].strip() == "END":
        hend = (k // 2880 + 1) * 2880; break
    if card[8:10] == "= ":
        hdr[card[:8].strip()] = card[10:].split("/")[0].strip().strip("'").strip()
nx, ny = int(hdr["NAXIS1"]), int(hdr["NAXIS2"])
d = np.frombuffer(raw[hend:hend + nx * ny * 8], dtype=">f8").reshape(ny, nx).astype(float)
crv1, crv2 = np.radians(float(hdr["CRVAL1"])), np.radians(float(hdr["CRVAL2"]))
yy, xx = np.mgrid[1:ny + 1, 1:nx + 1]
x = np.radians((xx - float(hdr["CRPIX1"])) * float(hdr["CDELT1"])); y = np.radians((yy - float(hdr["CRPIX2"])) * float(hdr["CDELT2"]))
rho = np.hypot(x, y); c = np.arctan(rho)
with np.errstate(invalid="ignore", divide="ignore"):
    dec = np.arcsin(np.cos(c) * np.sin(crv2) + np.where(rho > 0, y * np.sin(c) * np.cos(crv2) / rho, 0))
    ra = crv1 + np.arctan2(x * np.sin(c), rho * np.cos(crv2) * np.cos(c) - y * np.sin(crv2) * np.sin(c))
ra, dec = np.degrees(ra), np.degrees(dec)
dra = ((ra - ra0 + 180) % 360 - 180) * np.cos(np.radians(de0)) * 60; dde = (dec - de0) * 60
for R in (5, 10, 20):
    m = np.hypot(dra, dde) < R
    A = np.c_[np.ones(m.sum()), dra[m], dde[m]]
    co, *_ = np.linalg.lstsq(A, d[m], rcond=None)
    print("r<%2d': E0 %.4f, dE/dx(east) %+.5f /arcmin, dE/dy(north) %+.5f /arcmin; across 3.4': %+.4f (E-W), %+.4f (N-S)" % (R, co[0], co[1], co[2], 3.4 * co[1], 3.4 * co[2]))
