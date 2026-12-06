#!/usr/bin/env python

# Plot log (abs (ln pstar residuals)) for morder=1 (non-relativistic case)

name_list = [ \
"eff_check_f18_yplot.in", \
]
xtitle = [ \
"log f", \
]
ytitle = [ \
"log |#gD ln P#de#u|", \
]
title = [ \
"Residuals in the non-relativistic limit (log |#gD ln P#de#u|#dmax#u = ", \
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
plstar(1,1)
# Load and select the extended fonts.
plfontld(2)
plfont(2)
k = 0
modulus = log(10.)
for name in name_list:
    nx = int(pread_columns(name,1,1,0,1)[0][0]+0.5)
    ny = int(pread_columns(name,3,1,0,1)[0][0]+0.5)
    print("nf, ng, nf*ng = ", nx, ny, nx*ny, file=sys.stderr)
    x = pread_columns(name,5,nx,0,1)[0]/modulus
    y = pread_columns(name,6+nx,ny,0,1)[0]
    y = pread_columns(name,7+nx+ny,nx*ny,0,1)[0]
    xmin = min(x)
    xmax = max(x)
    print("xmin, xmax = ", xmin, xmax, file=sys.stderr)
    if ny != 1:
        print("Data error: ny should be one", file=sys.stderr)
        sys.exit()
    # The number of rows, columns is ny, nx with column order the fastest
    # changing input index.
    # only one y value so reshape array to be single dimension
    y = abs(y.flatten())
    ymin = -13.5
    yfloor = 10.**ymin
    y = choose(greater(y,yfloor), (yfloor, y))
    y = log10(y)
    ymax = max(y)
    ymax_label = ("%0.2f" % ymax) + ")"
    ymax = max(y) + 0.5
    print("ymin, ymax = ", ymin, ymax, file=sys.stderr)
    # Black pen
    plcol0(15)
    plwidth(1.)
    # character size
    plschr(0., 1.0)
    plenv(xmin, xmax, ymin, ymax, 0, 0)
    pllab(xtitle[k], ytitle[k], title[k] + ymax_label)
    plcol0(15)
    plline(x,y)
    k += 1

plend()
sys.exit()
