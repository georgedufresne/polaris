#!/bin/bash

# This script potentially can be quite intrusive since it
# unconditionally removes trailing blanks and tabs from essentially all text files
# in the source tree.  So after running this script you should use
# "git diff" to make sure you agree with the source file changes generated
# by this script before committing these generated changes.

# Copyright (C) 2020-2022 Alan W. Irwin
#
#This file is part of FreeEOS.
#
#This file is free software; you can redistribute it and/or modify
#it under the terms of the GNU General Public License as published by
#the Free Software Foundation; either version 2 of the License, or
#(at your option) any later version.
#
#This file is distributed in the hope that it will be useful,
#but WITHOUT ANY WARRANTY; without even the implied warranty of
#MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#GNU Library General Public License for more details.
#
#You should have received a copy of the GNU General Public License
#along with the file; if not, write to the Free Software
#Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307  USA

# Find absolute PATH of script without using readlink (since readlink is
# not available on all platforms).  Followed advice at
# http://fritzthomas.com/open-source/linux/551-how-to-get-absolute-path-within-shell-script-part2/
ORIGINAL_PATH="$(pwd)"
cd $(dirname "$0")
# Absolute Path of the script
SCRIPT_PATH="$(pwd)"
cd "${ORIGINAL_PATH}"

# Assumption: top-level source tree is parent directory of where script
# is located.
SOURCE_TREE=$(dirname "${SCRIPT_PATH}")
cd "$SOURCE_TREE"

# Remove trailing blanks and tabs for all files in the FreeEOS source
# tree with the following exceptions:

# * Exclude this script (since changes on the fly can potentially
#   screw up the results from bash scripts).
# * Exclude all files in the .git tree (don't want to mess with our repository).
# * Exclude all binary files (*.gif, *.jpg, *.png, *.pdf, and *.eps)
#   recognized as non-text in .gitattributes.
# * Exclude *.pyc binary files recognized in .gitignore.
# * Exclude filenames ending in "~".
# * Exclude ChangeLog, allascii, _standard, gong/, cassisi/
# * Exclude all doxygen-generated files that have been copied back to the source tree

# Also, here are some temporary exclusions that cannot be conveniently tested right now
# * release_figures
# * .html
# * test_directory

filelist=$(find . -type f |grep -E -v 'remove_trailing_whitespace\.sh|\.git|\.gif|\.jpg|\.png|\.pdf|\.eps|\.pyc|*~|ChangeLog|allascii|_standard|gong/|cassisi/|document_FreeEOS/doxygen/doxygen|release_figures|*\.html|test_directory' | xargs grep -l $'[\t ][\t ]*$')
if [ -z "$filelist" ] ; then
    echo "No files found with trailing whitespace"
    exit
fi
echo "The following list of files have trailing white space"
echo $filelist |sed -e $"s? ?\n?g"
ANSWER=
while [ "$ANSWER" != "yes" -a "$ANSWER" != "no" ] ; do
    echo -n "Remove trailing whitespace from all those files (yes/no)? "
    read ANSWER
done
if [ "$ANSWER" = "no" ] ; then
    echo "Immediate exit specified!"
    exit
fi

sed -i -e $'s?[\t ][\t ]*$??' $filelist
