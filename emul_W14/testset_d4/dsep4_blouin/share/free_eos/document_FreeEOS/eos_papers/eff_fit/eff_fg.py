#!/usr/bin/env python

# Plot log (abs (ln pstar residuals)) for morder=3 (EFF), morder=3, 5, 8

name_list = [ \
"eff_check_fg23_yplot.in", \
"eff_check_fg13_yplot.in", \
"eff_check_fg15_yplot.in", \
"eff_check_fg18_yplot.in", \
]
title = [ \
"k#dNR#u = 0; M,N = 3; log |#gD ln P#de#u|#dmax#u = ", \
"k#dNR#u = 1; M,N = 3; log |#gD ln P#de#u|#dmax#u = ", \
"k#dNR#u = 1; M,N = 5; log |#gD ln P#de#u|#dmax#u = ", \
"k#dNR#u = 1; M,N = 8; log |#gD ln P#de#u|#dmax#u = ", \
]
xtitle = [ \
"log f", \
"log f", \
"log f", \
"log f", \
]
ytitle = [ \
"log g", \
"log g", \
"log g", \
"log g", \
]
ztitle = [ \
"log |#gD ln P#de#u|", \
"log |#gD ln P#de#u|", \
"log |#gD ln P#de#u|", \
"log |#gD ln P#de#u|", \
]

alt = [ \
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
plssub(2,2)
# Load and select the extended fonts.
plfontld(2)
plfont(2)
# Black pen
plcol0(15)
k = 0
pllightsource(1., 1., 1.)
cmap1_init(0)
modulus = log(10.)
for name in name_list:
    # "large" width for box, tick marks, etc.
    plwidth(1.)
    nx = int(pread_columns(name,1,1,0,1)[0][0]+0.5)
    ny = int(pread_columns(name,3,1,0,1)[0][0]+0.5)
    print("nf, ng, nf*ng = ", nx, ny, nx*ny, file=sys.stderr)
    x = pread_columns(name,5,nx,0,1)[0]/modulus
    y = pread_columns(name,6+nx,ny,0,1)[0]/modulus
    z = pread_columns(name,7+nx+ny,nx*ny,0,1)[0]
    xmin = min(x)
    xmax = max(x)
    print("xmin, xmax = ", xmin, xmax, file=sys.stderr)
#    ymin = min(y)
#    ymax = max(y)
    ymin = -20./modulus
    ymax = 15./modulus
    print("ymin, ymax = ", ymin, ymax, file=sys.stderr)
    # The number of rows, columns is ny, nx with column order the fastest
    # changing input index.
    z.shape = (ny,nx)
    # First index must correspond to x.
    # Compensate for Numeric bug.  Something wrong with attributes of transpose
    # so that subsequent flat won't work unless put in redundant array command.
    z = log10(abs(array(transpose(z))))
    # zfloor = -10.
    # z = choose(greater(z,zfloor), (zfloor, z))
    # zmin = min(z.flat)
    zmin = -15.
    zmax = max(z.flat)
    print("zmin, zmax = ", zmin, zmax, file=sys.stderr)
    zmax_label = "%0.2f" % zmax
    # uniform zmax for all plots.
    zmax = -2.6
    clevel_inc = 2.
    clevel = -16. + clevel_inc*arange(15)
    pladv(0)
    plvpor(0.0, 1.0, 0.0, 0.95)
    # character size
    plschr(0., 1.2)
    plwind(-1., 0.7, -0.6, 1.5)
    plw3d(1.0, 1.0, 1.2, xmin, xmax, ymin, ymax, zmin, zmax, alt[k], az[k])
    plcol0(15)
    # Set up back plane lines for plsurf3d call
    plbox3("", "", 0.0, 0, \
    "", "", 0.0, 0, \
    "d", "", clevel_inc, 0)
    # "small" width for 3D surface and contours plotted by plsurf3d
    plwidth(1.)
    plsurf3d(x, y, z, MAG_COLOR | BASE_CONT | SURF_CONT, clevel)
    # "large" width for box, tick marks, etc.
    plwidth(1.)
    plcol0(15)
    # Finish plot box and labels (which on top of 3D surface).
    plbox3("bnstuf", xtitle[k], 0.0, 0, \
    "bnstuf", ytitle[k], 0.0, 0, \
    "bcnstuf", "", clevel_inc, 0)
    # default ztitle spacing for plbox3 not good so use explicit plmtex3 call instead to specify good spacing.
    plmtex3("zp", 4., 0.5, 0.5, ztitle[k])
    plmtex("t", -0.5, 0.5, 0.5, title[k] + zmax_label)
    k += 1

plend()
sys.exit()
