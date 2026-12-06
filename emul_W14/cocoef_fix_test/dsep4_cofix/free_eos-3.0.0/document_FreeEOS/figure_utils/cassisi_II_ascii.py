#!/usr/bin/env python
# Programme to filter cassisi model data (the format he has been using
# as of 2005) rather than the older format into reasonably standard form.
# Trick to restore normal Unix behavior when using HEAD on output, etc.
# from http://mail.python.org/pipermail/python-list/2004-June/227039.html
import signal
signal.signal(signal.SIGPIPE, signal.SIG_DFL)
import sys

#Cassisi format II file divided into 5 parts.
# 0 = Preamble terminated by MASSA line
# 1 = Outer data terminated by empty line (i.e., one nl)
# 2 = Interregnum terminated by M/MTOT
# 3 = Skip one (white space) line
# 4 = Data terminated by mass shell = last mass shell of outer data.
# 5 = Rest which is ignored.
ifpart = 0
z = None
# list of lines that must be output in reverse order
output_outer = []
output = []
output_abundance = []
for line in sys.stdin.readlines():
    if ifpart == 0 :
        # Preamble terminated by MASSA line
        # Determine z (abundance by weight of metals) from preamble value.
        if line[:3] == " M=":
            index = line.find("Z=")
            index_blank = line[index:].find(" ")
            if index <0 or index_blank < 4:
                raise "Could not find Z in header"
            # Keep z in string float form without trailing zeros to help mimic prior results.
            z = str(float(line[index+2:index+index_blank].replace("D","e")))
        if line[:7] == "  MASSA":
            ifpart = 1
    elif ifpart == 1:
        # Outer data terminated by empty line (i.e., one nl)
        if line[0] == "\n":
            ifpart = 2
        else:
            line = line.replace("D","e").split()
            # Each line of output_outer consists of log P, log rho, log T, r/R
            output_outer.append(" ".join([line[2], line[4], line[3], line[1]]))
            # line[0] is m/M so mass_join is the last value of m/M in the outer part.
            mass_join = float(line[0])
    elif ifpart == 2:
        # Interregnum terminated by M/MTOT
        if line[:9] == "   M/MTOT":
            ifpart = 3
            # Determine if Fe56 is included in abundances.
            if line.find("Fe56") >= 0:
                nabundance = 14
            else:
                nabundance = 13
    elif ifpart == 3:
        # Skip one (white space) line.
        ifpart = 4
    elif ifpart == 4:
        # Data terminated by mass shell = last mass shell of outer data.
        line = line.replace("D","e").split()
        if float(line[0]) >= mass_join:
            ifpart = 5
        else:
            # Each line of outputconsists of log P, log rho, log T, r/R
            output.append(" ".join([line[2], line[4], line[3], line[1]]))
            if nabundance == 13:
                line[5+13] = "0.0"
            iso = 0
            xsum = 0.
            ysum = 0.
            zsum = 0.
            # Must trim off extraneous bits for rest of logic to work.
            line = line[:5+14]
            for abundance in line[5:]:
                # With the above fixup for missing Fe56, abundances are in the following order:
                # H, D, HE3, HE4, Li7, Be7, C12, C13, N14, N15, O16, O17, O18, Fe56
                abund = float(abundance)
                if iso <= 1:
                    xsum += abund
                elif iso <= 3:
                    ysum += abund
                else:
                    zsum += abund
                iso = iso + 1
            line.append("%e" % xsum)
            line.append("%e" % ysum)
            line.append("%e" % zsum)
            line.append("%e" % (xsum + ysum + zsum))
            line.append("%s" % z)
            # output_abundance now contains the following:
            # H, D, HE3, HE4, Li7, Be7, C12, C13, N14, N15, O16, O17, O18, Fe56,
            # xsum, ysum, zsum, xsum+ysum+zsum, and z
            # where z is a constant value taken from the header.
            output_abundance.append(" ".join(line[5:]))
output.reverse()
output_abundance.reverse()

index = 0
abund_index = 0
for line in output_outer:
    index = index + 1
    print("%i %s %s" % (index, line, output_abundance[abund_index]))

abund_index = 0
for line in output:
    index = index + 1
    print("%i %s %s" % (index, line, output_abundance[abund_index]))
    abund_index += 1
