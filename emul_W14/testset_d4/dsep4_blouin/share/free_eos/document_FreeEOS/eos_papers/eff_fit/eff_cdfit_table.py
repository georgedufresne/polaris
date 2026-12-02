#!/usr/bin/env python
# Programme to transform src/fermi_dirac_minusnr_coeff.f90 (which should be made
# available as stdin) into latex table form.
# Maintenance: this file needs adjustment for each change in format in the
# above file such as the transform to *.f90 free form, transformation to
# _fp_kind constants, etc.
import sys
import re

order = sys.argv[1]
f = sys.stdin
output = []
re_start_line = re.compile('C     Coefficients for mf, mg, m =     ' + order + '    ' + order)
re_start_line_alt = re.compile(' *! *Coefficients for mf, mg, m =     ' + order + '    ' + order)
re_data = re.compile('     &    ')
re_data_alt = re.compile(' *[0-9]')
# Search for subset of particular order which we want.
# iphase = 0, look for appropriate section comment
# iphase = 1, found it and skip lines until have line containing numerical data
# iphase = 2, processing while looking for end of file or end of section
iphase = 0
max_length = 0
for line in f.readlines():
    if iphase == 0:
        if re_start_line.match(line[:45]) or re_start_line_alt.match(line):
            iphase = iphase + 1
    elif iphase == 1:
        # skip until find first numerical data, i.e., skip comment line and possibly one
        # data line.
        if not (re_data.match(line[:10]) or re_data_alt.match(line)):
            continue
        iphase = iphase + 1

    if iphase == 2:
        if not (re_data.match(line[:10]) or re_data_alt.match(line)):
            break
        else:
            line = line.replace("&","")
            line = line.replace("_fp_kind,","")
            line = line.replace("_fp_kind/","")
            for string in line.split():
                max_length = max(max_length, len(string))
                output.append(string)
f.close()
#print(output)
order = int(order)
index_start = 0
for n in range(order):
    if n == 0:
        output_string = " " + " & "
    else:
        output_string = str(n) + " & "
    for m in range(order):
        if m < order-1:
            delimiter = " & "
        else:
            delimiter = " \\\\"
        if n == 0:
            output_string = output_string + str(m) + delimiter
        else:
            string = output[index_start+m]
            # Put in the correct number of phantom numerals
            length = len(string)
            phantom = ""
            for iphantom in range(max_length - length):
                phantom = phantom + "\phn "
            output_string = output_string + phantom + string + delimiter
    if n > 0:
        print(output_string)
    index_start = index_start + order
