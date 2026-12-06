#!/usr/bin/env python
# Programme to transform NIST_ionization.sed output (which is a bunch
# of lines of text where each line contains a comma-separated list of
# iatomic,ion,ip where iatomic is the atomic number, ion (starting at
# zero for neutrals) is the degree of ionization, and ip is the
# ionization potential of the species) into the ionization.h form.

def print_ip(ip):
    # print out ip (a list of ionization potentials) in Fortran form.
    len_ip = len(ip)
    low = 0
    increment = 5
    while low < len_ip:
        high = min(low + increment, len_ip)
        range = high-low
        if range == 5:
            print("     & %s, %s, %s, %s, %s," % (ip[low], ip[low+1], ip[low+2], ip[low+3], ip[low+4]))
        elif range == 4:
            print("     & %s, %s, %s, %s," % (ip[low], ip[low+1], ip[low+2], ip[low+3]))
        elif range == 3:
            print("     & %s, %s, %s," % (ip[low], ip[low+1], ip[low+2]))
        elif range == 2:
            print("     & %s, %s," % (ip[low], ip[low+1]))
        elif range == 1:
            print("     & %s," % (ip[low]))
        low += increment

import sys
atomic_symbols = [
    "H",
    "He",
    "Li",
    "Be",
    "B",
    "C",
    "N",
    "O",
    "F",
    "Ne",
    "Na",
    "Mg",
    "Al",
    "Si",
    "P",
    "S",
    "Cl",
    "Ar",
    "K",
    "Ca",
    "Sc",
    "Ti",
    "V",
    "Cr",
    "Mn",
    "Fe",
    "Co",
    "Ni",
    ]

f = sys.stdin

iatomic_old = 1
ip = []

for line in f.readlines():
    # Get rid of trailing new line from string before splitting.
    line_split = line[:-1].split(",")
    iatomic = int(line_split[0])
    ip_string = line_split[2] + "d0"
    if iatomic == iatomic_old:
        ip.append(ip_string)
    else:
        # Sanity check:
        if len(ip) != iatomic_old:
            message = "%s%i%s%i%s" % ("len(ip) = ", len(ip), " and iatomic_old = ", iatomic_old, " differ")
            raise RuntimeError(message)
        print("%s" % ("C       " + atomic_symbols[iatomic_old-1]))
        print_ip(ip)
        ip = [ip_string]
        iatomic_old += 1
        while iatomic > iatomic_old:
            iatomic_old += 1
            print("%s" % ("C       missing " + atomic_symbols[iatomic_old-2]))

# Take care of printout for last element which should be Nickel.
if iatomic == 28:
    # Sanity check:
    if len(ip) != iatomic_old:
        message = "%s%i%s%i%s" % ("len(ip) = ", len(ip), " and iatomic_old = ", iatomic_old, " differ")
        raise RuntimeError(message)
    print("%s" % ("C       " + atomic_symbols[iatomic_old-1]))
    print_ip(ip)

