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
plscmap0n(18)
# White background
plscol0(0,255,255,255)
# Black pen required for png plots with white background
plscol0(16,0,0,0)
# Grey fill colour.
plscol0(17,240,240,240)
# Dark primary colors for lines to contrast with light background.
primary = 200
plscol0(1, primary, 0, 0)
plscol0(2, 0, primary, 0)
plscol0(3, 0, 0, primary)

plinit()
# Load and select the extended fonts.
plfontld(2)
plfont(2)
plcol0(16)
# Use normal width for box and contour labels.
plwidth(1.0)
# character size
plschr(0., 0.8)

# This part uses CGS coordinates.
# Determine independent variables of plot.
file_name = "context.in"
nx = int(pread_columns(file_name,1,1,0,1)[0][0]+0.5)
ny = int(pread_columns(file_name,3,1,0,1)[0][0]+0.5)
xone = pread_columns(file_name,5,nx,0,1)[0]
yone = pread_columns(file_name,6+nx,ny,0,1)[0]
x = resize(xone, (ny, nx))
y = transpose(resize(yone, (nx, ny)))
xmin = min(xone)
xmax = max(xone)
ymin = min(yone)
ymax = max(yone)
pladv(0)
plvpor(0.1, 0.99, 0.1, 0.99)
plwind(xmin, xmax, ymin, ymax)

# Fill region where FreeEOS can diverge.
plwidth(1.)
plcol0(17)
# x_lim = logx5 + 1.5*(y - log(10^5))
logx5 = 0.3
yfill=[ymin, 6., 6., ymin]
xfill=[logx5 + 1.5*(yfill[0] - 5.), logx5 + 1.5*(yfill[1] - 5.), xmax, xmax]
plfill(xfill,yfill)

plcol0(16)

# Temporarily use SI density units for plotting box.
SI = 3.
# CGS units for density.
#SI = 0.
plwind(xmin+SI, xmax+SI, ymin, ymax)
plbox( "bcnst", 0.0, 0, "bcnstv", 0.0, 0 )

# CGS from now on.
plwind(xmin, xmax, ymin, ymax)

plptex(-8.1, 4.735, 5., 2.*0.13, 0., "He#u+")
plptex(-8.8, 4.340, 5., 2.*0.13, 0., "He")
plptex(-9.5, 4.080, 5., 2.*0.13, 0., "H")
plptex(-9.5, 3.570, 5., 2.*0.13, 0., "H#d2")

xtitle = "log #gr"
ytitle = "log T"
#title = "EOS Results and Stellar Model Loci in the log #gr, log T plane"
title = ""
pllab("", ytitle, title)
# Default spacing isn't correct for xtitle with pllab, so do separately.
plmtex("b", 4.0, .5, .5, xtitle)

# Label model loci.
plptex(1.5, 7.830, 5., 2.*0.02, 0., "RGT")
plptex(1., 7.310, 5., 2.*0.75, 0., "CG")
plptex(0., 6.680, 5., 2.*0.55, 0., "1.0")
plptex(0.1, 5.840, 5., 2.*1.70, 0., "0.3")
plptex(-0.1, 5.02, 5., 2.*1.80, 0., "0.1")

# Prepare contours
results = pread_columns(file_name,7+nx+ny,nx*ny,0,19)
valid = results[0] > 0.
valid.shape = (ny, nx)
fl = results[4]
fl.shape = (ny,nx)
#gamma = results[5]
#gamma.shape = (ny,nx)
#h2plus = results[6]
#h2plus.shape = (ny, nx)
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
gl = results[18]
gl.shape = (ny,nx)
#print("x, y, fl, gl at lowest y", file=sys.stderr)
#print(x[0], file=sys.stderr)
#print(y[0], file=sys.stderr)
#print(fl[0], file=sys.stderr)
#print(gl[0], file=sys.stderr)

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
            fl[iy][ix] = fl[iy+1][ix]
#            gamma[iy][ix] = gamma[iy+1][ix]
            h2[iy][ix] = h2[iy+1][ix]
            h[iy][ix] = h[iy+1][ix]
            he[iy][ix] = he[iy+1][ix]
            pr_ratio[iy][ix] = pr_ratio[iy+1][ix]
            ppie_ratio[iy][ix] = ppie_ratio[iy+1][ix]
            pc_ratio[iy][ix] = pc_ratio[iy+1][ix]
            pex_ratio[iy][ix] = pex_ratio[iy+1][ix]
            gl[iy][ix] = gl[iy+1][ix]

# Thin lines with various dashing patterns for g, pr_ratio, ppie_ratio,
# pc_ratio, and pex contours.
plwidth(1.0)

pllsty(1)
plcol0(1)
clevel = array([0.5])
plcont(pr_ratio, clevel, pltr2, x, y)

pllsty(1)
plcol0(2)
clevel = array([1.0])
plcont(exp(gl), clevel, pltr2, x, y)

pllsty(1)
plcol0(3)
clevel = array([1.0])
plcont(exp(fl), clevel, pltr2, x, y)

pllsty(2)
plcol0(1)
clevel = array([-0.01])
plcont(pc_ratio, clevel, pltr2, x, y)

pllsty(2)
plcol0(2)
clevel = array([-0.01])
plcont(pex_ratio, clevel, pltr2, x, y)

pllsty(2)
plcol0(3)
clevel = array([0.01])
plcont(ppie_ratio, clevel, pltr2, x, y)

# Thin solid lines for ionization fraction contours.
plwidth(1.0)
plcol0(16)
pllsty(1)
clevel = array([0.5])
# N.B. middle of both first and second ionization zones defined by He+ consuming
# half the helium.
plcont(he, clevel, pltr2, x, y)
plcont(h, clevel, pltr2, x, y)
plcont(h2, clevel, pltr2, x, y)

# Maximum width lines for remaining contours and models.
#plwidth(2.)
#pllsty(2)
#clevel = exp(log(10.)*(arange(4)-2))
#plcont(gamma, clevel, pltr2, x, y)

#clevel = array([-10., 0., 10., 100.])
#pllsty(3)
#plcont(eta, clevel, pltr2, x, y)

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
    #print(name[imodel], file=sys.stderr)
    rho = pread_columns(name[imodel],0,None,2,1)[0]
    nrho = len(rho)
    #print("nrho =",nrho, file=sys.stderr)
    T = pread_columns(name[imodel],0,nrho,3,1)[0]
    plline(rho, T)

# Draw a legend.
nlegend = 8
# Set up legend arrays with the correct size, type.
opt_array = zeros(nlegend, "int")
text_colors = zeros(nlegend, "int")
text = zeros(nlegend, "S100")
box_colors = zeros(nlegend, "int")
box_patterns = zeros(nlegend, "int")
box_scales = zeros(nlegend)
box_line_widths = zeros(nlegend)
line_colors = zeros(nlegend, "int")
line_styles = zeros(nlegend, "int")
line_widths = zeros(nlegend)
symbol_colors = zeros(nlegend, "int")
symbol_scales = zeros(nlegend)
symbol_numbers = zeros(nlegend, "int")
symbols = zeros(nlegend, "S10")
# Only specify legend data that are required according to the
# value of opt_array for that entry.

# Default data for all legend entries.
for ilegend in arange(nlegend):
    opt_array[ilegend] = PL_LEGEND_LINE
    text_colors[ilegend] = 16
    line_widths[ilegend] = 1.0

text[0] = "Model loci"
line_widths[0] = 2.
line_colors[0] = 16
line_styles[0] = 1

text[1] = "Ion./diss. zones"
line_colors[1] = 16
line_styles[1] = 1

text[2] = "P#dR#u/P = 0.5"
line_colors[2] = 1
line_styles[2] = 1

text[3] = "g = 1.0"
line_colors[3] = 2
line_styles[3] = 1

text[4] = "f = 1.0"
line_colors[4] = 3
line_styles[4] = 1

text[5] = "P#dC#u/P = -0.01"
line_colors[5] = 1
line_styles[5] = 2

text[6] = "P#dX#u/P = -0.01"
line_colors[6] = 2
line_styles[6] = 2

text[7] = "P#dPI#u/P = 0.01"
line_colors[7] = 3
line_styles[7] = 2

#text[8] = "Some FreeEOS divergence"
#opt_array[8] = PL_LEGEND_COLOR_BOX
#line_styles[8] = 1
#box_colors[8] = 17
#box_patterns[8] = 0
#box_scales[8] = 0.8
#box_line_widths[8] = 1

(legend_width, legend_height) = \
pllegend( PL_LEGEND_TEXT_LEFT | PL_LEGEND_BOUNDING_BOX | PL_LEGEND_BACKGROUND,
PL_POSITION_LEFT|PL_POSITION_TOP, 0.06, 0.04,
0.20,
0, 16, 1,
0, 0,
opt_array,
0.5, 0.8, 2.0,
0., text_colors, text,
box_colors, box_patterns, box_scales, box_line_widths,
line_colors, line_styles, line_widths,
symbol_colors, symbol_scales, symbol_numbers, symbols )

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
#plend()
#sys.exit()
