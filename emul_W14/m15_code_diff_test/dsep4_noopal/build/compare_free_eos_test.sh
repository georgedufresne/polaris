#!
# Configured shell script to run compare_free_eos_test.py in a convenient way
# Three bash commmand-line arguments must be supplied
# $1 should be some string e.g., "t" or "f" that can be converted to a Python logical value
#    by bool(distutils.util.strtobool(string)) within the Python script;
# $2 should be  "1", "2", or "3" corresponding to
#    (1) plotting results from the first file,
#    (2) plotting results from the second file, or
#    (3) plotting the relative differences of results from the two files; and
# $3 and $4 should be the full pathnames of two files corresponding to
#    stdout results from two different free_eos_test runs.
# Derive unique core name for plot file from filename of first file ($3).
filename_core=${3##*/}
env PYTHONPATH=  /dartfs-hpc/scratch/f007058/emul_W14/m15_code_diff_test/dsep4_noopal/build/free_eos-3.0.0/document_FreeEOS/figure_utils/compare_free_eos_test.py $1 $2 $3 $4  -fam -fflen 2 -o compare_$filename_core.
