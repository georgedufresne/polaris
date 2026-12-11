"""SFD98 E(B-V) statistics from an IRSA DUST cutout (TAN, header parsed by hand; no astropy in the env).
Usage: python -I sfd_field.py <fits> <ra0> <dec0>"""
import sys
import numpy as np

f, ra0, de0 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
raw = open(f, "rb").read()
hdr = {}
for k in range(0, 2880 * 10, 80):
    card = raw[k:k + 80].decode("ascii", "replace")
    key = card[:8].strip()
    if key == "END":
        hend = (k // 2880 + 1) * 2880
        break
    if card[8:10] == "= ":
        val = card[10:].split("/")[0].strip().strip("'").strip()
        hdr[key] = val
nx, ny = int(hdr["NAXIS1"]), int(hdr["NAXIS2"])
d = np.frombuffer(raw[hend:hend + nx * ny * 8], dtype=">f8").reshape(ny, nx).astype(float)
crv1, crv2 = np.radians(float(hdr["CRVAL1"])), np.radians(float(hdr["CRVAL2"]))
crp1, crp2 = float(hdr["CRPIX1"]), float(hdr["CRPIX2"])
cd1, cd2 = float(hdr["CDELT1"]), float(hdr["CDELT2"])
yy, xx = np.mgrid[1:ny + 1, 1:nx + 1]
x = np.radians((xx - crp1) * cd1)
y = np.radians((yy - crp2) * cd2)
# inverse gnomonic
rho = np.hypot(x, y)
c = np.arctan(rho)
with np.errstate(invalid="ignore", divide="ignore"):
    dec = np.arcsin(np.cos(c) * np.sin(crv2) + np.where(rho > 0, y * np.sin(c) * np.cos(crv2) / rho, 0))
    ra = crv1 + np.arctan2(x * np.sin(c), rho * np.cos(crv2) * np.cos(c) - y * np.sin(crv2) * np.sin(c))
ra, dec = np.degrees(ra), np.degrees(dec)
dra = ((ra - ra0 + 180) % 360 - 180) * np.cos(np.radians(de0)) * 60
dde = (dec - de0) * 60
r = np.hypot(dra, dde)
i = np.unravel_index(np.argmin(r), r.shape)
print("cutout %dx%d, pixel %.2f' ; nearest pixel to centre at r=%.2f': E_SFD %.4f" % (nx, ny, abs(cd1) * 60, r[i], d[i]))
# bilinear-ish: inverse-distance of 4 nearest
o = np.argsort(r.ravel())[:4]
wts = 1 / np.maximum(r.ravel()[o], 1e-3)
print("4-nearest IDW centre E_SFD %.4f" % (np.sum(d.ravel()[o] * wts) / wts.sum()))
for lab, m in [("ACS field, pixels within |dx|,|dy|<=1.7'+0.75'", (np.abs(dra) <= 2.45) & (np.abs(dde) <= 2.45)),
               ("r<5'", r < 5), ("r<10'", r < 10), ("r<15'", r < 15), ("r<30'", r < 30), ("r<60'", r < 60)]:
    v = d[m]
    print("%-48s N=%4d mean %.4f sd %.4f min %.4f max %.4f | x0.86 (SF11) mean %.4f" % (lab, v.size, v.mean(), v.std(), v.min(), v.max(), 0.86 * v.mean()))
