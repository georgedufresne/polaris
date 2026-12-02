# I have tried everything (and so did the OP at
# <https://stackoverflow.com/questions/62592165/doxygen-fails-to-process-header-files-in-fortran-code>)
# to get doxygen to honor Fortran preprocessor #include directives,
# but nothing seems to work.  So this Python script works around the
# issue by recursively replacing #include directives by the contents
# of the file that was included.

# Usage:
# python3 doxygen_include_workaround.py if_depends directory alt_directory filename

# if_depends corresponds to one of the true or false string representations that
# are recognized by distutils.util.strtobool.  "t" or "f" work fine, but some other
# obvious true or false string representations work as well.  If this string value corresponds
# to True, then doxygen_include_workaround.py emits a blank-delimited string to stdout whose
# elements are the input file and the files it recursively includes.  If this string value
# corresponds to False, then doxygen_include_workaround.py emits to stdout the contents of the input
# file with all #includes recursively replaced by the files that are #included.

# Other details:

# directory and alt_directory are the names of the directories where the file (without path)
# called filename and the files it recursively #includes are located.

import sys

from distutils.util import strtobool
def string_to_bool(string):
    return bool(strtobool(string))

def read_write(if_dependencies, directory, alt_directory, filename):
    """If if_dependencies is True, return a blank-delimited list of full
    pathnames of filename and all files that it recursively #includes.
    Otherwise, output to stdout the contents of filename with #include lines
    recursively replaced by the contents of the #included files."""

    try:
        string = directory + "/" + filename
        file = open(string)
    except:
        string = alt_directory + "/" + filename
        file = open(string)

    if if_dependencies:
        depend_string = string

    lines = file.readlines()
    for line in lines:
        # Assumption: the #include directive has no leading whitespace.
        if line.find("#include") == 0:
            # Assumption: included filename surrounded by soft quotes.
            index1 = line.find('"')
            index2 = line.rfind('"')
            if index1 >= 0 and index2 > index1:
               new_filename = line[index1+1:index2]
               # Assumption "included filename in same directory as file that #includes it.
               if if_dependencies:
                   depend_string = depend_string + " " + read_write(if_dependencies, directory, alt_directory, new_filename)
               else:
                   read_write(if_dependencies, directory, alt_directory, new_filename)
            else:
               raise ValueError("Could not parse filename from #include directive")
        elif not if_dependencies:
            # Assumption: Unix platform so line has trailing "\n" that must be excluded.
            print("%s" % line[:-1])

    if if_dependencies:
        return depend_string

if_dependencies = string_to_bool(sys.argv[1])
directory = sys.argv[2]
alt_directory = sys.argv[3]
filename = sys.argv[4]

if if_dependencies:
    print("%s" % read_write(if_dependencies, directory, alt_directory, filename))
else:
    read_write(if_dependencies, directory, alt_directory, filename)


