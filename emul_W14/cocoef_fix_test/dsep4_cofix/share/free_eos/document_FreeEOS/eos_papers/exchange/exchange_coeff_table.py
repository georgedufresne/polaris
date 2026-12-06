#!/usr/bin/env python
# Programme to transform src/exchange_coeff.f90 into latex table form.
import sys
import re
search_string = sys.argv[1]
re_start_line = re.compile("  *data " + search_string[:2] + "mf")
re_correct_form = re.compile("  *data " + search_string[:2] + "coeff/")
f = sys.stdin
output = []
# Search for subset of particular order which we want.
# iphase = 0, look for appropriate section
# iphase = 1, read dimensions
# iphase = 2, check next line is correct form
# iphase = 3, read data until all specified dimensions are filled
# iphase = 4, stop reading data
iphase = 0
max_length = 0
for line in f.readlines():
    if iphase == 0:
        if re_start_line.match(line[:15]):
            iphase = iphase + 1
    elif iphase == 1:
        # read dimension information
        line = line.replace("&","")
        line = line.replace("/","")
        line = line.replace(",","")
        dimensions = line.split()
        size = 0
        for i in range(0,len(dimensions),2):
            dimensions[i] = int(dimensions[i])
            dimensions[i+1] = int(dimensions[i+1])
            size = size + dimensions[i]*dimensions[i+1]
        iphase = iphase + 1
    elif iphase == 2:
        if not re_correct_form.match(line[:19]):
            raise RuntimeError("unexpected input file format")
        iphase = iphase + 1
    elif iphase == 3:
        line = line.replace("&","")
        line = line.replace(",","")
        line = line.replace("/","")
        line = line.replace("_fp_kind","")
        for string in line.split():
            length = len(string)
            max_length = max(max_length, length)
            output.append(string)
            if len(output) == size:
                iphase = iphase + 1
    elif iphase == 4:
        break
if iphase != 4:
     raise RuntimeError("search string specified on command line not found")

which_i = int(sys.argv[2])
if (which_i < 0) or (len(dimensions)-2 < which_i):
    print("dimensions = ", dimensions, file=sys.stderr)
    raise RuntimeError("second command-line argument not in range")
if which_i % 2 != 0:
    print("dimensions = ", dimensions, file=sys.stderr)
    raise RuntimeError("second command-line argument not divisable by 2")

#print("dimensions = ", dimensions, file=sys.stderr)
#print("output = ", output, file=sys.stderr)
index_start = 0
for i in range(0,len(dimensions),2):
    for m in range(dimensions[i]):
        output_string = str(m) + " & "
        for n in range(dimensions[i+1]):
            # Special programming to take care of table wraparound
            # when necessary for coefficients from exchange_coeff.f
            if (dimensions[i+1]-1 > 4) and (n == 3):
                delimiter = " \\\\ " + " & "
            elif n < dimensions[i+1]-1:
                delimiter = " & "
            else:
                delimiter = " \\\\"
            index = index_start + m + dimensions[i]*n
            string = output[index]
            # Put in the correct number of phantom numerals
            length = len(string)
            phantom = ""
            for iphantom in range(max_length - length):
                phantom = phantom + "\\phn "
            output_string = output_string + \
            "{\\tt " + phantom + string + "}" + delimiter
        if i == which_i:
            print(output_string)
    index_start = index_start + dimensions[i]*dimensions[i+1]
