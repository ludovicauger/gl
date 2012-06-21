#!/bin/ksh
#
# usage: merge_sel.sh file selfile
#
# input files

  [[ -s fort.20 ]] && \rm fort.20
  [[ -s fort.21 ]] && \rm fort.21
  
  ln -s $1 fort.21       # input file
  ln -s $2 fort.20       # output file

  $SCRATCH/bin/merge_sel || \rm fort.2? ; exit 1

  \rm -r fort.2?

exit 0
