#!/usr/bin/env python

# Plot thermodynamic functions and differences of same for a model.

name_pteh = "free_eos_model_results"
title = "Results for a solar-mass model"
overall_lnymin = -5.
overall_lnymax = -1.
overall_ymin = -0.015
overall_ymax = 0.015
multiplier = 1.e2
multiplier_label = "10#u2#d x "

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
plschr(0., 0.8)
pladv(0)
# nplot different plots in viewport + top title area + x label area.
nplot = 4
# fraction of viewport y space for either title area or x label area.
eps = 0.5
# (nplot - 2)* dvpy + 2*(dvpy*(1. + eps)) = 1.
# ==> dvpy = 1./(nplot+2*eps)
dvpy = 1./(nplot+2.*eps)
vpxmin = 0.20
vpxmax = 1.
# Make room for title at top.
vpymax = 1. - dvpy*eps
vpymin = vpymax - dvpy
plvpor(vpxmin, vpxmax, vpymin, vpymax)
# independent variable = log T.
x = pread_columns(name_pteh,0,None,1,1)[0]
xlabel = "log T(r)"
xmin = min(x)
xmax = max(x)
range = xmax - xmin
xmin = xmin - 0.05*range
xmax = xmax + 0.05*range
npoints = len(x)
ylabel = "#gG#d1#u"
y = pread_columns(name_pteh,0,None,4,1)[0]
if npoints != len(y):
    print >> sys.stderr, "Error: inconsistent file length data"
    sys.exit()
# Save for later calculation.
gamma1 = y
ymin = 1.0001
ymax = max(y)*1.05
plwind(xmin, xmax, ymin, ymax)
plbox("bct", 0., 0, "bctnv", 0., 0)
# first viewport has special pllab with title specified.
pllab("", ylabel, title)
plline(x,y)

vpymax = vpymin
vpymin = vpymax - dvpy
plvpor(vpxmin, vpxmax, vpymin, vpymax)
ylabel = multiplier_label + "#gD #gG#d1#u"
y_pteh = pread_columns(name_pteh,0,npoints,10,1)[0]
# Save for future use
deltagamma1_pteh = y_pteh
#y_pteh = log10(abs(y_pteh))
y_pteh = multiplier*y_pteh
ymin = multiplier*overall_ymin
ymax = multiplier*overall_ymax
range = ymax-ymin
ymin = ymin - 0.1*range
ymax = ymax + 0.1*range
plwind(xmin, xmax, ymin, ymax)
pllsty(1)
plbox("bct", 0., 0, "bctnv", 0., 0)
pllab("", ylabel, "")
plline(x,y_pteh)

vpymax = vpymin
vpymin = vpymax - dvpy
plvpor(vpxmin, vpxmax, vpymin, vpymax)
ylabel = multiplier_label + "#gD ln P"
y_pteh = pread_columns(name_pteh,0,npoints,8,1)[0]
# Save for future use
deltalnp_pteh = y_pteh
#y_pteh = log10(abs(y_pteh))
y_pteh = multiplier*y_pteh
ymin = multiplier*overall_ymin
ymax = multiplier*overall_ymax
range = ymax-ymin
ymin = ymin - 0.1*range
ymax = ymax + 0.1*range
plwind(xmin, xmax, ymin, ymax)
pllsty(1)
plbox("bct", 0., 0, "bctnv", 0., 0)
pllab("", ylabel, "")
plline(x,y_pteh)

vpymax = vpymin
vpymin = vpymax - dvpy
plvpor(vpxmin, vpxmax, vpymin, vpymax)
ylabel = "log |#gD ln v#ds#u#u2#d|"
# Using non-relativistic approximation here that
# ln v_s^2 = ln (Gamma_1 P/rho), and fact that EOS calculations were
# done with consistent rho, T.
y_pteh = deltagamma1_pteh/gamma1 + deltalnp_pteh
y_pteh = log10(abs(y_pteh))
ymin = overall_lnymin
ymax = overall_lnymax
range = ymax-ymin
ymin = ymin - 0.1*range
ymax = ymax + 0.1*range
plwind(xmin, xmax, ymin, ymax)
pllsty(1)
plbox("bctn", 0., 0, "bctnv", 0., 0)
# last viewport has special pllab.
pllab(xlabel, ylabel, "")
plline(x,y_pteh)

plend()
sys.exit()
