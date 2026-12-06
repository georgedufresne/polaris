#!/usr/bin/env python

# Python script to plot results from coulomb_adjust.stdout file in same directory

# Add useful plotting functions.
from plplot_python_start import *

import sys
from plplot import *
from numpy import *

# Determine results to be plotted.

file_name = "coulomb_adjust.stdout"
results = pread_columns(file_name, 0, None, 0,7)
x = results[0]
y = results[1]

# Calculate dh, original ocp, and pteh residuals.
dh = results[2] - y
oocp = results[3] - y
pteh = results[4] - y

# Input first and second derivatives of y.
dy = results[5]
dy2 = results[6]

# Convert independent variable from ln to log
x = x/log(10.)
dy = dy*log(10.)
dy2 = dy2*log(10.)*log(10.)

# Convert dependent variable from natural to base 10 log
y = y/log(10.)
dy = dy/log(10.)
dy2 = dy2/log(10.)

# These ln residuals converted to log and multiplied by 100.
dh = 1.e2*dh/log(10.)
oocp = 1.e2*oocp/log(10.)
pteh = 1.e2*pteh/log(10.)

# Determine minima and maxima for plotting.
xmin=min(x)
xmax=max(x)
#xmin = -0.5
#xmax = 0.1
xmin = xmin - 0.1*(xmax-xmin)
xmax = xmax + 0.1*(xmax-xmin)

ymin=min(y)
ymax=max(y)
ymin = ymin - 0.15*(ymax-ymin)
ymax = ymax + 0.15*(ymax-ymin)

ptehmin=min(pteh)
ptehmax=max(pteh)
ptehmin = ptehmin - 0.15*(ptehmax-ptehmin)
ptehmax = ptehmax + 0.15*(ptehmax-ptehmin)

#use same scale for original ocp
oocpmax = ptehmax
oocpmin = ptehmin
#use negative of same scale for dh
dhmax = -ptehmin
dhmin = -ptehmax

dymin=min(dy)
dymax=max(dy)
dymin = dymin - 0.15*(dymax-dymin)
dymax = dymax + 0.15*(dymax-dymin)

dy2min=min(dy2)
dy2max=max(dy2)
dy2min = dy2min - 0.15*(dy2max-dy2min)
dy2max = dy2max + 0.15*(dy2max-dy2min)

# Plot results.

# Parse and process command line arguments
plparseopts(sys.argv, PL_PARSE_FULL)
# Allocate more than default colours
plscmap0n(17)
# White background
plscol0(0,255,255,255)
# Black pen for all plots.
plscol0(16,0,0,0)
plinit()			#Initialize plotting
pladv(0)			#and move onto the current subpage
plfontld(1)			#Load and select the extended fonts
plfont(2)
plcol0(16)

#set up plot box, labels, etc.
plstick(2, 3, 1, 1, 1., 0., 0., 1.5)
plwind(xmin, xmax, ymin, ymax)		#axis ranges
plwidth(1.)				#healthy pen width for box annotation
plschr(0, 1.2)
plssym(0, 1.2)
plbox("bcst", 0., 0, "bcnstv", 0, 0)	#box and axis labels
#x and y labels
plmtex("l", 4.5, .5, .5, "Y(X) = log(g#dc#u)")
pllsty(1)
plline(x, y)

plstick(2, 3, 1, 2, 0., 0., 0., 1.5)
plwind(xmin, xmax, dymin, dymax)	#axis ranges
plwidth(1.)				#healthy pen width for box annotation
plschr(0, 1.2)
plssym(0, 1.2)
plbox("bcst", 0., 0, "bcnstv", 0, 0)	#box and axis labels
#x and y labels
plmtex("l", 4.5, .5, .5, "Y'(X)")
pllsty(1)
plline(x, dy)

plstick(2, 3, 1, 3, 0., 0., 1., 1.5)
plwind(xmin, xmax, dy2min, dy2max)	#axis ranges
plwidth(1.)				#healthy pen width for box annotation
plschr(0, 1.2)
plssym(0, 1.2)
plbox("bcnst", 0., 0, "bcnstv", 0, 0)	#box and axis labels
#x and y labels
plmtex("b", 4.0, .5, .5, "X = log #gG")
plmtex("l", 4.5, .5, .5, "Y''(X)")
pllsty(1)
plline(x, dy2)

plstick(2, 3, 2, 1, 1., 0., 0., 1.5)
plwind(xmin, xmax, dhmin, dhmax)	#axis ranges
plwidth(1.)				#healthy pen width for box annotation
plschr(0, 1.2)
plssym(0, 1.2)
plbox("bcst", 0., 0, "bcnstv", 0, 0)	#box and axis labels
#x and y labels
plmtex("l", 4.5, .5, .5, "10#u2#d [log(g#dDH#u)-Y]")
pllsty(1)
plline(x, dh)

plstick(2, 3, 2, 2, 0., 0., 0., 1.5)
plwind(xmin, xmax, oocpmin, oocpmax)	#axis ranges
plwidth(1.)				#healthy pen width for box annotation
plschr(0, 1.2)
plssym(0, 1.2)
plbox("bcst", 0., 0, "bcnstv", 0, 0)	#box and axis labels
#x and y labels
plmtex("l", 4.5, .5, .5, "10#u2#d [log(g#dOCP#u)-Y]")
pllsty(1)
plline(x, oocp)

plstick(2, 3, 2, 3, 0., 0., 1., 1.5)
plwind(xmin, xmax, ptehmin, ptehmax)	#axis ranges
plwidth(1.)				#healthy pen width for box annotation
plschr(0, 1.2)
plssym(0, 1.2)
plbox("bcnst", 0., 0, "bcnstv", 0, 0)	#box and axis labels
#x and y labels
plmtex("b", 4.0, .5, .5, "X = log #gG")
plmtex("l", 4.5, .5, .5, "10#u2#d [log(g#dPTEH#u)-Y]")
pllsty(1)
plline(x, pteh)

plend()
sys.exit()
