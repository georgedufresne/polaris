import numpy
import plplot
import re

# Routine for giving black result at lower extreme value.
def odd_cmap1():
    # For center control points, pick black or white, whichever is closer to bg
    # Be careful to pick just short of top or bottom else hue info is lost
    vertex = sum(numpy.array(plplot.plgcolbg()))/(3.*255.)
    if vertex < 0.5:
        vertex = 0.01
        midpt = 0.10
    else:
        vertex = 0.99
        midpt = 0.90
    # Independent variable of control points.
    i = numpy.array((0., 1.e-15, 0.44, 0.50, 0.50, 0.56, 1.))
    # Hue for control points.  Blue-violet to red
    h = numpy.array((260., 260., 260., 260., 0., 0., 0.))
    # Lightness ranging from medium to vertex to medium
    l = numpy.array((0., 0.5, midpt, vertex, vertex, midpt, 0.5))
    # Saturation is complete for default
    s = numpy.array((1., 1., 1., 1., 1., 1., 1.))
    # Integer flag array is zero (no interpolation along far-side of colour
    # figure.)
    rev = numpy.array((0, 0, 0, 0, 0, 0, 0))
    # Default number of cmap1 colours
    plplot.plscmap1n(128)
    # Interpolate between control points to set up default cmap1.
    plplot.plscmap1l(0, i, h, l, s, rev)

# Routine for restoring colour map1 to default.
# See static void plcmap1_def(void) in plctrl.c for reference.
def restore_cmap1():
    # For center control points, pick black or white, whichever is closer to bg
    # Be careful to pick just short of top or bottom else hue info is lost
    vertex = sum(numpy.array(plplot.plgcolbg()))/(3.*255.)
    if vertex < 0.5:
        vertex = 0.01
        midpt = 0.10
    else:
        vertex = 0.99
        midpt = 0.90
    # Independent variable of control points.
    i = numpy.array((0., 0.44, 0.50, 0.50, 0.56, 1.))
    # Hue for control points.  Blue-violet to red
    h = numpy.array((260., 260., 260., 0., 0., 0.))
    # Lightness ranging from medium to vertex to medium
    l = numpy.array((0.5, midpt, vertex, vertex, midpt, 0.5))
    # Saturation is complete for default
    s = numpy.array((1., 1., 1., 1., 1., 1.))
    # Integer flag array is zero (no interpolation along far-side of colour
    # figure.)
    rev = numpy.array((0, 0, 0, 0, 0, 0))
    # Default number of cmap1 colours
    plplot.plscmap1n(128)
    # Interpolate between control points to set up default cmap1.
    plplot.plscmap1l(0, i, h, l, s, rev)

# Routine for defining a specific color map 1 in HLS space.
# if gray is true, use basic grayscale variation from light to half dark.
# otherwise use false color variation from blue (240 deg) to red (360 deg).
def cmap1_init(gray):
    # Independent variable of control points.
    i = numpy.array((0., 1.))
    if gray:
        # Hue for control points.  Doesn't matter since saturation is zero.
        h = numpy.array((0., 0.))
        # Lightness ranging from lightish to darkish.
        l = numpy.array((0.5, 0.9))
        # Gray scale has zero saturation
        s = numpy.array((0., 0.))
    else:
        # Hue ranges from blue (240 deg) to red (0 or 360 deg)
        h = numpy.array((240., 0.))
        # Lightness and saturation set for pure colours.
        l = numpy.array((0.5, 0.5))
        s = numpy.array((1., 1.))

    # Integer flag array is zero (no interpolation along far-side of colour
    # figure.)
    rev = numpy.array((0, 0))
    # number of cmap1 colours is 256 in this case.
    plplot.plscmap1n(256)
    # Interpolate between control points to set up cmap1.
    plplot.plscmap1l(0, i, h, l, s, rev)

def pread_columns(name, first_record, number_records, \
first_column, number_columns):
    # Open a file, read a white-space delimited range of columns from it from
    # first_record for number_records where the first_record of the file
    # is characterized by an index of 0 and the first_column is
    # characterized by an index of 0 (i.e., C convention, not fortran!)
    # If number_records is None then read entire file.
    result = []
    for column in range(number_columns):
        result.append([])
    separator = re.compile(r'\s+')
    separator_begin = re.compile(r'^\s+')
    separator_end = re.compile(r'\s+$')
    file = open(name)
    # skip first_record records
    for i in range(first_record):
        line = file.readline()
    # Process number_records records
    if number_records is None:
        line = file.readline()
        while line:
            line = re.split(separator, re.sub(separator_end,'',re.sub(separator_begin,'',line)))
            # Fill in empty columns with 0.
            for column in range(len(line),first_column+number_columns):
                line.append('0.')
            for column in range(first_column, first_column+number_columns):
                data = line[column]
                if len(data) > 4 and (data[-4] == '+' or data[-4] == '-') \
                   and data[-5] != 'e' and data[-5] != 'E':
                    data = data[:-4] + 'e' + data[-4:]
                result[column-first_column].append(float(data.replace("D","E")))
            line = file.readline()
    else:
        for i in range(number_records):
            line = file.readline()
            line = re.split(separator, re.sub(separator_end,'', re.sub(separator_begin,'',line)))
            # Fill in empty columns with 0.
            for column in range(len(line),first_column+number_columns):
                line.append('0.')
            for column in range(first_column, first_column+number_columns):
                data = line[column]
                if len(data) > 4 and (data[-4] == '+' or data[-4] == '-') \
                   and data[-5] != 'e' and data[-5] != 'E':
                    data = data[:-4] + 'e' + data[-4:]
                result[column-first_column].append(float(data.replace("D","E")))
    file.close()
    return numpy.array(result)

def indexylimits(zdefined):
    nx,ny = zdefined.shape
    indexymin = numpy.zeros(nx, int)
    indexymax = numpy.zeros(nx, int)
    for i in range(nx):
        j = 0
        while j < ny and zdefined[i][j] == 0:
            j += 1
        #First occurrence of defined region
        indexymin[i] = j
        while j < ny and zdefined[i][j] != 0:
            j += 1
        #First occurrence of undefined region after first defined region.
        indexymax[i] = j
    return indexymin, indexymax

# Mimic useful yplot function of the same name.
def plstick(xnum, ynum, currentx, currenty, top, right, bot, left):
    # Sets up a viewport such that xnum X ynum of them fit onto a
    # page.  Make the active viewport the one at column currentx and row
    # currenty, starting at the top left. The "space" parameters (top,
    # right, bot, and left) specify how much space is to be left open at
    # the relevant side for annotations etc.

    # N.B. the yplot developer who implemented this extra PLplot
    # functionality used the xspace, yspace, and tsize arrays and four
    # other arbitray factors (below) to interpret top, right, bot, and
    # left as well as symbol and character size.  So we follow his
    # decisions in that regard but have no idea how he derived these
    # numbers.

    xspace = (0.38,0.35,0.33,0.28,0.25,0.22,0.2)
    yspace = (0.48,0.45,0.42,0.35,0.3,0.28,0.25)
    tsize = (0.82,0.75,0.7,0.6,0.5,0.45,0.4)

    sx = 1./xnum
    sy = 1./ynum

    xminp = (currentx-1)*sx
    xmaxp = (currentx)*sx
    yminp = 1-(currenty)*sy
    ymaxp = 1-(currenty-1)*sy
    x1s = 0.28*xspace[xnum-1]*left
    x2s = 0.07*xspace[xnum-1]*right
    y1s = 0.15*yspace[ynum-1]*bot
    y2s = 0.05*yspace[ynum-1]*top
    plplot.plvpor(xminp+x1s,xmaxp-x2s,yminp+y1s,ymaxp-y2s)
    if (ynum>xnum):
        maxwind = ynum
    else:
        maxwind = xnum
    cscale = 4.0*tsize[maxwind-1]
    plplot.plschr(cscale,1)
    plplot.plssym(cscale,1)
