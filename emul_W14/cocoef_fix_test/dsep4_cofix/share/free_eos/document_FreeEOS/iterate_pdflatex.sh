#!/bin/bash

basename=$1

if [ -z "$basename" ] ; then
    echo "No basename (i.e., the part of the filename before \".tex\") specified as first argument when invoking the script.  Fix that."
    exit 1
fi

if [ ! -f "$basename.tex" ] ; then
   echo "$basename.tex does not exist.  Fix that or else change the specified basename"
   exit 1
fi

# Execute pdflatex at least once.
pdflatex $basename.tex >| $basename.output 2>&1
pdflatex_rc=$?
if [ "$pdflatex_rc" -ne 0 ] ; then
    echo "initial pdflatex command failed"
    exit $pdflatex_rc
fi

# Iterate calls to pdflatex $basename.tex until "Rerun to get" no longer appears in the
# log file.

grep -q "Rerun to get" $basename.log
grep_rc=$?

# let returns a non-zero error code if the expression evaluates to 0.  So avoid
# that situation (AND below since using post-increment "++" there) by initializing to 1.
let iteration_count=1
until [ "$grep_rc" -ne 0 -o "$iteration_count" -gt 10 ] ; do
    pdflatex $basename.tex >| $basename.output 2>&1
    pdflatex_rc=$?
    if [ "$pdflatex_rc" -ne 0 ] ; then
	echo "iterated pdflatex command failed"
	exit $pdflatex_rc
    fi
    grep -q "Rerun to get" $basename.log
    grep_rc=$?
    let iteration_count++
done
