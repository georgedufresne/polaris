#!/usr/bin/env python

# Plot log (abs (ln pstar residuals)) for morder=3 (EFF), morder=3, 5, 8

name_list = [ \
"tc_yplot.in", \
]
title = [ \
"Thermodynamic Consistency", \
]
xtitle = [ \
"log T", \
]
ytitle = [ \
"log #gr", \
]
ztitle = [ \
"|#ga|", \
]

alt = [ \
30., \
]
az = [ \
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
plssub(1,1)
# Load and select the extended fonts.
plfontld(2)
plfont(2)
# Black pen
plcol0(15)
# narrow pen width for lettering, box, etc.
plwid(1)
k = 0
pllightsource(1., 1., 1.)
cmap1_init(0)
for name in name_list:
    nx = int(pread_columns(name,1,1,0,1)[0][0]+0.5)
    ny = int(pread_columns(name,3,1,0,1)[0][0]+0.5)
    print >> sys.stderr, "nf, ng, nf*ng = ", nx, ny, nx*ny
    x = pread_columns(name,5,nx,0,1)[0]
    y = pread_columns(name,6+nx,ny,0,1)[0]
    z = pread_columns(name,7+nx+ny,nx*ny,0,1)[0]
    xmin = min(x)
    xmax = max(x)
    print >> sys.stderr, "xmin, xmax = ", xmin, xmax
    ymin = min(y)
    ymax = max(y)
    print >> sys.stderr, "ymin, ymax = ", ymin, ymax
    # The number of rows, columns is ny, nx with column order the fastest
    # changing input index.
    z.shape = (ny,nx)
    # First index must correspond to x.
    # Compensate for Numeric bug.  Something wrong with attributes of transpose
    # so that subsequent flat won't work unless put in redundant array command.
    z = abs(array(transpose(z)))
    zdefined = less(z,1.e299)
    zmin = 0.
    # Mark undefined regions by something that will plot if we screw up
    # undefined logic.
    z = choose(zdefined, (zmin, z))
    zmax = max(z.flat)
    print >> sys.stderr, "zmin, zmax = ", zmin, zmax
    indexymin,indexymax = indexylimits(zdefined)
    clevel_inc = 0.
    clevel = arange(0)
    pladv(0)
    plvpor(0.0, 1.0, 0.0, 0.95)
    # character size
    plschr(0., 1.0)
    plwind(-1., 0.7, -0.6, 1.5)
    plw3d(1.0, 1.0, 1.2, xmin, xmax, ymin, ymax, zmin, zmax, alt[k], az[k])
    plcol0(15)
    plbox3("bnstuf", xtitle[k], 0.0, 0, \
    "bnstuf", ytitle[k], 0.0, 0, \
    "bcdnstu", ztitle[k], clevel_inc, 0)
    plmtex("t", -0.5, 0.5, 0.5, title[k])
    k += 1
#    narrow pen width for contour plots.
    plwid(1)
    plcol0(15)
    plsurf3dl(x, y, z, MAG_COLOR, clevel, 0, indexymin, indexymax)

plend()
sys.exit()
