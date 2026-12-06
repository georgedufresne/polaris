#! /bin/csh
#
 setenv prog  /Users/chaboyer/evolve/prog	
 setenv local /Users/chaboyer/evolve/prog
#
 rm fort.*
 ln -s  $local/ssm.sink  fort.11
 ln -s  $local/ssm.dat   fort.12
 time $prog/sink 
#
