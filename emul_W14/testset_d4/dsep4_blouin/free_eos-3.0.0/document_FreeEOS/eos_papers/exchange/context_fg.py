#!/usr/bin/env python

from rho_T_loci_dir import *

# Plot Model loci for fitting parameters

# These relative pathnames imply this script must be executed in a
# directory where the relative sub-directories exist where
# free_eos_model has been run to create these free_eos_model_results

name_list = [ \
"0.1.modelc/free_eos_model_results", \
"0.3.modelc/free_eos_model_results", \
"1.0.modelc/free_eos_model_results", \
"1.0.rgbtip.modelc/free_eos_model_results", \
"1.0.zahb.modelc/free_eos_model_results", \
]
title = "Stellar Model Loci"
xtitle = "log f"
ytitle = "log g"
# Append to effective python path so that can find plplot modules.
from plplot_python_start import *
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
plwidth(1.)
# character size
plschr(0., 1.0)
modulus = log(10.)

plenv(-24./modulus, 6./modulus, -15.5/modulus, -1./modulus, 0, 0)
pllab(xtitle, ytitle, title)

# Label model loci.
plptex(-4.6, -3.01, 5., 2.8, 0., "RGT")
plptex(-3.3, -3.01, 5., 2.1, 0., "CG")
plptex(-2.1, -3.07, 5., 1.9, 0., "1.0")
plptex(-1.9, -5.20, 5., 1.6, 0., "0.3")
plptex(-1.1, -5.29, 5., 1.3, 0., "0.1")

for name in name_list:
    x = pread_columns(name,0,None,6,1)[0]
    npoints = len(x)
    # constant = log10(k/(m_e c^2))
    y = 0.5*log(1.+exp(x)) + \
    modulus*(pread_columns(name,0,npoints,1,1)[0] - 9.7730446)
    x = x/modulus
    y = y/modulus
    xmin = min(x)
    xmax = max(x)
    ymin = min(y)
    ymax = max(y)
    print("name =", name, file=sys.stderr)
    print("xmin, xmax, ymin, ymax = ", xmin, xmax, ymin, ymax, file=sys.stderr)
    plline(x,y)
plend()
sys.exit()
