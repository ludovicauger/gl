#!/bin/ksh
#
# usage: merge_two.sh file1 file2 mergefile
#
# input files

  [[ -s fort.20 ]] && \rm fort.20
  [[ -s fort.21 ]] && \rm fort.21
  [[ -s fort.22 ]] && \rm fort.22
  
  ln -s $1 fort.21       # input file1
  ln -s $2 fort.22       # input file2
  ln -s $3 fort.20       # output file

  $SCRATCH/bin/merge_two || \rm fort.2? ; exit 1

  \rm -r fort.2?

exit 0
