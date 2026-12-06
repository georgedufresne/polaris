#!/usr/bin/env python

# Append to effective python path so that can find plplot modules.
from plplot_python_start import *
from rho_T_loci_dir import *

import sys
from plplot import *
from numpy import *
# Import and prepare contour data
file_name = "context.in"
nx = int(pread_columns(file_name,1,1,0,1)[0][0]+0.5)
ny = int(pread_columns(file_name,3,1,0,1)[0][0]+0.5)
xone = pread_columns(file_name,5,nx,0,1)[0]
yone = pread_columns(file_name,6+nx,ny,0,1)[0]
x = resize(xone, (ny, nx))
y = transpose(resize(yone, (nx, ny)))
results = pread_columns(file_name,7+nx+ny,nx*ny,0,18)
valid = results[0] > 0.
valid.shape = (ny, nx)
logp = results[1]
logp.shape = (ny,nx)
grada = results[2]
grada.shape = (ny,nx)
q = results[3]
q.shape = (ny,nx)
logf = results[4]/log(10.)
logf.shape = (ny,nx)
gamma_c = results[5]
gamma_c.shape = (ny,nx)
h2plus = results[6]
h2plus.shape = (ny,nx)
h2 = results[7]
h2.shape = (ny,nx)
hplus = results[8]
hplus.shape = (ny,nx)
heplus = results[9]
heplus.shape = (ny,nx)
heplus2 = results[10]
heplus2.shape = (ny,nx)
pr_ratio = results[11]
pr_ratio.shape = (ny,nx)
ppie_ratio = results[12]
ppie_ratio.shape = (ny,nx)
pc_ratio = results[13]
pc_ratio.shape = (ny,nx)
pex_ratio = results[14]
pex_ratio.shape = (ny,nx)
gamma1 = results[15]
gamma1.shape = (ny,nx)
alpha = results[16]
alpha.shape = (ny,nx)
chirho = results[17]
chirho.shape = (ny,nx)

print("nrho, nT, nrho*nT", nx, ny, nx*ny, file=sys.stderr)

# Transform results according to validity
for ix in range(nx):
    for iy in range(ny-1,-1,-1):
        if valid[iy][ix] == 0:
            assert iy+1 < ny, "Invalid highest temperature data"
            # If data not valid for this temperature use data from next higher
            # temperature.
            x[iy][ix] = x[iy+1][ix]
            y[iy][ix] = y[iy+1][ix]
            logp[iy][ix] = logp[iy+1][ix]
            grada[iy][ix] = grada[iy+1][ix]
            q[iy][ix] = q[iy+1][ix]
            logf[iy][ix] = logf[iy+1][ix]
            gamma_c[iy][ix] = gamma_c[iy+1][ix]
            h2plus[iy][ix] = h2plus[iy+1][ix]
            h2[iy][ix] = h2[iy+1][ix]
            hplus[iy][ix] = hplus[iy+1][ix]
            heplus[iy][ix] = heplus[iy+1][ix]
            heplus2[iy][ix] = heplus2[iy+1][ix]
            pr_ratio[iy][ix] = pr_ratio[iy+1][ix]
            ppie_ratio[iy][ix] = ppie_ratio[iy+1][ix]
            pc_ratio[iy][ix] = pc_ratio[iy+1][ix]
            pex_ratio[iy][ix] = pex_ratio[iy+1][ix]
            gamma1[iy][ix] = gamma1[iy+1][ix]
            alpha[iy][ix] = alpha[iy+1][ix]
            chirho[iy][ix] = chirho[iy+1][ix]

logg = (y - 9.7730446) + 0.5*log10(1. + 10.**logf)
h = 1. - (h2plus+h2+hplus)
he = 1. - (heplus + heplus2)

# Plot results that have been collected....

# Parse and process command line arguments
plparseopts(sys.argv, PL_PARSE_FULL)
# Allocate more than default colours
plscmap0n(17)
# White background
plscol0(0,255,255,255)
# Black pen required for png plots with white background
plscol0(16,0,0,0)
cmap1_init(0)
plinit()
# Load and select the extended fonts.
plfontld(2)
plfont(2)
plcol0(16)
plwidth(3.0)
# character size
plschr(0., 1.0)
# SI units for density.
SI = 3.
# CGS units for density.
#SI = 0.
xmin = -6.9
xmax = 3.9
ymin = 3.1
ymax = 7.5

xtitle = "log #gr"
ytitle = "log T"
title = [ \
"H#d2#u fraction", \
"Monatomic neutral H fraction", \
"H#d2#u#u+#d fraction", \
"H#u+#d fraction", \
"Neutral He fraction", \
"He#u+#d fraction", \
"He#u++#d fraction", \
"#gx#d#gr#u", \
]

NS=20
fill_width = 2.0

for index_kind in [0,1,2,3,7]:
    title[index_kind] = title[index_kind] + " for pure H abundance"
    pladv(0)
    plvpor(0.1, 0.9, 0.1, 0.9)
    plwind(xmin, xmax, ymin, ymax)
    plpsty(0)
    if index_kind == 0 :
        z=h2
    elif index_kind == 1:
        z=h
    elif index_kind == 2:
        z=h2plus
    elif index_kind == 3:
        z=hplus
    elif index_kind == 4:
        z=he
    elif index_kind == 5:
        z=heplus
    elif index_kind == 6:
        z=heplus2
    if index_kind <= 6:
        # Impose range of 0. to 1. to be standard for all fractions and also
        # use choose to insure z is within this range (in case of numerical
        # noise taking z outside the range).
        zmin = 0.
        zchoose = less(zmin,z)
        z = choose(zchoose, (zmin, z))
        zmax = 1.
        zchoose = greater(z,zmax)
        z = choose(zchoose, (z,zmax))
    elif index_kind == 7:
        z = chirho
        zmax = max(z.flat)
        zmin = min(z.flat)
        print("chirho (real) min, max = ", zmin, zmax, file=sys.stderr)
        # Force all negative chirho values to be the negative of zmax so
        # they will all appear blue.
        zmin = -zmax
        z = choose(less(z,0.), (z, zmin))

    clevel = zmin + (zmax - zmin) * (arange(NS)+0.5)/NS
    shedge = zmin + (zmax - zmin) * (arange(NS+1))/NS

    plshades(z, shedge, fill_width, 0, pltr2, x, y)

    # thin black lines for model labels.
    plwidth(1.0)
    plcol0(16)

    # Label model loci.
    #plptex(1.5, 7.880, 5., 2.*0.02, 0., "RGT")
    #plptex(1., 7.350, 5., 2.*0.75, 0., "CG")
    plptex(0., 6.725, 5., 2.*0.60, 0., "1.0")
    plptex(-0.02, 5.840, 5., 2.*1.70, 0., "0.3")
    plptex(-0.19, 5.02, 5., 2.*1.80, 0., "0.1")

    # thick black lines for model loci.
    plwidth(2.)
    plcol0(16)

    # Prepare loop over models.
    nmodel = 3
    name = [ \
    rho_T_loci_dir + "/0.1.modelc", \
    rho_T_loci_dir + "/0.3.modelc", \
    rho_T_loci_dir + "/1.0.modelc", \
    rho_T_loci_dir + "/1.0.rgbtip.modelc", \
    rho_T_loci_dir + "/1.0.zahb.modelc" \
    ]
    pllsty(1)
    for imodel in range(nmodel):
        print(name[imodel], file=sys.stderr)
        rho = pread_columns(name[imodel],0,None,2,1)[0]
        nrho = len(rho)
        print("nrho =",nrho, file=sys.stderr)
        T = pread_columns(name[imodel],0,nrho,3,1)[0]
        plline(rho, T)

    # Convert to SI units for the box.  Everything prior to here is CGS.
    # Use black thin lines for box and labels
    plcol0(16)
    plwidth(1.)
    plwind(xmin+SI, xmax+SI, ymin, ymax)
    plbox("bcnst", 0., 0, "bcnstv", 0., 0)
    pllab(xtitle, ytitle, title[index_kind])
    # Default spacing isn't correct for xtitle with pllab, so do separately.
    # plmtex("b", 4.0, .5, .5, xtitle)
plend()
sys.exit()
