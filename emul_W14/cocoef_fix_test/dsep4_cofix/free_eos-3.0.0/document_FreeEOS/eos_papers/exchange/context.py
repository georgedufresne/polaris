#!/usr/bin/env python

# Append to effective python path so that can find plplot modules.
from plplot_python_start import *
from rho_T_loci_dir import *

import sys
from plplot import *
from numpy import *
# Parse and process command line arguments
plparseopts(sys.argv, PL_PARSE_FULL)
# Allocate more than default colours
plscmap0n(17)
# White background
plscol0(0,255,255,255)
# Black pen required for png plots with white background
plscol0(16,0,0,0)
plinit()
# Load and select the extended fonts.
plfontld(2)
plfont(2)
plcol0(16)
# Use normal width for box and contour labels.
plwidth(1.0)
# character size
plschr(0., 1.0)
# SI units for density.
SI = 3.
# CGS units for density.
#SI = 0.
xmin = -10.5
xmax = 8.9
ymin = 3.2
ymax = 10.5
plenv(xmin+SI, xmax+SI, ymin, ymax, 0, 0)
# That concludes possible SI units.
# Everything beyond here is cgs.
plwind(xmin, xmax, ymin, ymax)
plptex(-8.1, 4.755, 5., 2.*0.13, 0., "He#u+")
plptex(-8.8, 4.360, 5., 2.*0.13, 0., "He")
plptex(-9.5, 4.090, 5., 2.*0.13, 0., "H")
plptex(-9.5, 3.620, 5., 2.*0.13, 0., "H#d2")
#plptex(-1., 7.82, 5., 2.*1.67, 0., "#gy = -10.")
#plptex(3.3, 7.87, 5., 2.*1.67, 0., "#gy = 0.")
#plptex(3.6, 7.07, 5., 2.*1.67, 0., "#gy = 10.")
#plptex(3.9, 6.27, 5., 2.*1.60, 0., "#gy = 100.")
#plptex(1.5, 8.14, 5., 2.*0.82, 0., "#gG = 0.01")
#plptex(4.5, 8.11, 5., 2.*0.82, 0., "#gG = 0.1")
#plptex(4.5, 7.10, 5., 2.*0.82, 0., "#gG = 1.")
#plptex(4.5, 6.10, 5., 2.*0.82, 0., "#gG = 10.")

xtitle = "log #gr"
ytitle = "log T"
#title = "EOS Results and Stellar Model Loci in the log #gr, log T plane"
title = ""
pllab("", ytitle, title)
# Default spacing isn't correct for xtitle with pllab, so do separately.
plmtex("b", 4.0, .5, .5, xtitle)

# Label model loci.
plptex(1.5, 7.880, 5., 2.*0.02, 0., "RGT")
plptex(1., 7.350, 5., 2.*0.75, 0., "CG")
plptex(0., 6.725, 5., 2.*0.60, 0., "1.0")
plptex(-0.02, 5.840, 5., 2.*1.70, 0., "0.3")
plptex(-0.19, 5.02, 5., 2.*1.80, 0., "0.1")

# Prepare contours
file_name = "context.in"
nx = int(pread_columns(file_name,1,1,0,1)[0][0]+0.5)
ny = int(pread_columns(file_name,3,1,0,1)[0][0]+0.5)
xone = pread_columns(file_name,5,nx,0,1)[0]
yone = pread_columns(file_name,6+nx,ny,0,1)[0]
x = resize(xone, (ny, nx))
y = transpose(resize(yone, (nx, ny)))
results = pread_columns(file_name,7+nx+ny,nx*ny,0,15)
valid = results[0] > 0.
valid.shape = (ny, nx)
logf = results[4]/log(10.)
logf.shape = (ny,nx)
#gamma = results[5]
#gamma.shape = (ny,nx)
h2 = results[7]
h2.shape = (ny,nx)
h = results[8]
h.shape = (ny,nx)
he = results[9]
he.shape = (ny,nx)
pr_ratio = results[11]
pr_ratio.shape = (ny,nx)
ppie_ratio = results[12]
ppie_ratio.shape = (ny,nx)
pc_ratio = results[13]
pc_ratio.shape = (ny,nx)
pex_ratio = results[14]
pex_ratio.shape = (ny,nx)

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
            logf[iy][ix] = logf[iy+1][ix]
            #gamma[iy][ix] = gamma[iy+1][ix]
            h2[iy][ix] = h2[iy+1][ix]
            h[iy][ix] = h[iy+1][ix]
            he[iy][ix] = he[iy+1][ix]
            pr_ratio[iy][ix] = pr_ratio[iy+1][ix]
            ppie_ratio[iy][ix] = ppie_ratio[iy+1][ix]
            pc_ratio[iy][ix] = pc_ratio[iy+1][ix]
            pex_ratio[iy][ix] = pex_ratio[iy+1][ix]

logg = (y - 9.7730446) + 0.5*log10(1. + 10.**logf)
# Thin lines with various dashing patterns for pr_ratio, ppie_ratio,
# pc_ratio, and pex contours.
plwidth(0.5)
clevel = array([0.5])
#pllsty(1)
#plptex(-7., 5.5, 3., 1., 0., "P#dR#u/P = 0.5")
#plptex(-9.5, 8., 3., 0., 0., "P#dR#u/P = 0.5")
pllsty(2)
#pljoin(-5.5, 8.0, -4.0, 8.)
plcont(pr_ratio, clevel, pltr2, x, y)
#clevel = array([-0.01])
#pllsty(1)
#plptex(-9.5, 7.5, 5., 0., 0., "-P#dC#u/P = 0.01")
#pllsty(4)
#pljoin(-5.5, 7.5, -4.0, 7.5)
#plcont(pc_ratio, clevel, pltr2, x, y)
#clevel = array([0.01])
#pllsty(1)
#plptex(-9.5, 7.0, 5., 0., 0., "P#dPI#u/P = 0.01")
#pllsty(5)
#pljoin(-5.5, 7.0, -4.0, 7.0)
#plcont(ppie_ratio, clevel, pltr2, x, y)
# plcont(pex_ratio, clevel, pltr2, x, y)

# Thin solid lines for ionization fraction contours.
plwidth(0.5)
pllsty(1)
clevel = array([0.5])
# N.B. middle of both first and second ionization zones defined by He+ consuming
# half the helium.
plcont(he, clevel, pltr2, x, y)
plcont(h, clevel, pltr2, x, y)
plcont(h2, clevel, pltr2, x, y)

# Maximum width lines for remaining contours and models.
#plwidth(10.)
#pllsty(2)
## clevel = exp(log(10.)*(arange(4)-2))
# Note, Gamma = 10 barely shows on plot, so my idea of Gamma = 172 contour
# is entirely off plot and therefore I have commented it out.
#clevel = array([172.])
#plcont(gamma, clevel, pltr2, x, y)

clevel = array([0.])
pllsty(3)
plcont(logf, clevel, pltr2, x, y)
pllsty(5)
plcont(logg, clevel, pltr2, x, y)

# thick lines for model loci.
plwidth(2.)

# Prepare loop over models.
nmodel = 5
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

# Put in boundary of valid region
# with medium thickness line.
plwidth(1.5)
# log rho_lim = log rho_5 + 1.5*log (T/10^5)
logrho5 = 0.3
pljoin(logrho5-7.5,0., logrho5+1.5, 6.)
pljoin(logrho5+1.5, 6., 20., 6.)
plend()
sys.exit()
#indexymin,indexymax = indexylimits(transpose(valid))
#logrho = []
#logT = []
#index_old = indexymin[0]
#for ix in range(nx):
#    if indexymin[ix] == index_old:
#       logrho.append(xone[ix])
#       logT.append(yone[index_old])
#    else:
#       logrho.append(x_old)
#       logrho.append(xone[ix])
#       index_old = indexymin[ix]
#       logT.append(yone[index_old])
#       logT.append(yone[index_old])
#    x_old = xone[ix]
#plline(logrho, logT)
