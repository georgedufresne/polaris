#!/usr/bin/env python

# Plot log (abs (ln |residuals|)) for no exchange, linear exchange,
# and non-relativistic exchange cases.

name_list = [ \
"no_exchange_dlnp_yplot.in", \
"no_exchange_dgamma1_yplot.in", \
"linear_exchange_dlnp_yplot.in", \
"linear_exchange_dgamma1_yplot.in", \
"nr_exchange_dlnp_yplot.in", \
"nr_exchange_dgamma1_yplot.in", \
]
title = [ \
"No exchange", \
"No exchange", \
"Linear exchange", \
"Linear exchange", \
"Non-relativistic exchange", \
"Non-relativistic exchange", \
]
xtitle = [ \
"log #gr", \
"log #gr", \
"log #gr", \
"log #gr", \
"log #gr", \
"log #gr", \
]
ytitle = [ \
"log T", \
"log T", \
"log T", \
"log T", \
"log T", \
"log T", \
]
ztitle = [ \
"log |#gD ln P|", \
"log |#gD #gG#d1#u|", \
"log |#gD ln P|", \
"log |#gD #gG#d1#u|", \
"log |#gD ln P|", \
"log |#gD #gG#d1#u|", \
]

alt = [ \
30., \
30., \
30., \
30., \
30., \
30., \
]
az = [ \
60., \
60., \
60., \
60., \
60., \
60., \
]
# Append to effective python path so that can find plplot modules.
from plplot_python_start import *

import sys
from plplot import *
from numpy import *
# Parse and process command line arguments
plparseopts(sys.argv, PL_PARSE_FULL)
# White background
plscol0(0,255,255,255)
# Black pen required for white background
plscol0(15,0,0,0)
plinit()
plssub(2,3)
# Load and select the extended fonts.
plfontld(2)
plfont(2)
# Black pen
plcol0(15)
k = 0
pllightsource(1., 1., 1.)
cmap1_init(0)
modulus = log(10.)
# Convert from CGI to SI units
SI = 3.
# Don't convert from CGI to SI units
#SI = 0.
for name in name_list:
    plwidth(1.)
    nx = int(pread_columns(name,1,1,0,1)[0][0]+0.5)
    ny = int(pread_columns(name,3,1,0,1)[0][0]+0.5)
    print("nf, ng, nf*ng = ", nx, ny, nx*ny, file=sys.stderr)
    x = pread_columns(name,5,nx,0,1)[0] + SI
    y = pread_columns(name,6+nx,ny,0,1)[0]
    z = pread_columns(name,7+nx+ny,nx*ny,0,1)[0]
    xmin = min(x)
    xmax = max(x)
    print("xmin, xmax = ", xmin, xmax, file=sys.stderr)
    ymin = min(y)
    ymax = max(y)
    print("ymin, ymax = ", ymin, ymax, file=sys.stderr)
    # The number of rows, columns is ny, nx with column order the fastest
    # changing input index.
    z.shape = (ny,nx)
    # First index must correspond to x.
    # Compensate for Numeric bug.  Something wrong with attributes of transpose
    # so that subsequent flat won't work unless put in redundant array command.
    z = array(transpose(z))
    zdefined = less(z,1.e299)
    z = abs(z)
    znonzero = greater(z,0.)
    zmin = 1.e-15
    z = choose(znonzero, (zmin, z))
    # Mark undefined regions by something that will plot if we screw up
    # undefined logic.
    z = choose(zdefined, (1.e-14, z))
    z = log10(z)
#    zmin = min(z.flat)
    zmin = -8.5
    zmax = max(z.flat)
    print("zmin, zmax = ", zmin, zmax, file=sys.stderr)
    zmax = -0.1
    indexymin,indexymax = indexylimits(zdefined)
    clevel_inc = 1.
    clevel = -8. + clevel_inc*arange(15)
    pladv(0)
    plvpor(0.0, 1.0, 0.0, 0.95)
    # character size
    plschr(0., 1.5)
    plwind(-1.4, 0.70, -0.7, 1.5)
    plw3d(1.0, 1.0, 1.2, xmin, xmax, ymin, ymax, zmin, zmax, alt[k], az[k])
    plcol0(15)
    # Set up back plane lines for plsurf3d call
    plbox3("", "", 0.0, 0, \
    "", "", 0.0, 0, \
    "d", "", clevel_inc, 0)
    plwidth(1.)
    plsurf3dl(x, y, z, MAG_COLOR | BASE_CONT | SURF_CONT, clevel, 0, indexymin, indexymax)
    plwidth(1.)
    plcol0(15)
    # Finish plot box and labels (which on top of 3D surface).
    plbox3("bntuf", xtitle[k], 0.0, 0, \
    "bntuf", ytitle[k], 0.0, 0, \
    "bcntuf", ztitle[k], clevel_inc, 0)
    plmtex("t", -0.5, 0.5, 0.5, title[k])
    k += 1

plend()
sys.exit()
