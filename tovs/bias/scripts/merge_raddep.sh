#!/bin/ksh
#
# usage: merge_raddep.sh file1 file2 mergefile
#
# input files

  [[ -s fort.20 ]] && \rm fort.20
  [[ -s fort.21 ]] && \rm fort.21
  [[ -s fort.22 ]] && \rm fort.22
  
  ln -s $1 fort.21
  ln -s $2 fort.22

# output file
  ln -s $3 fort.20
  $SCRATCH/bin/merge_raddep || \rm fort.2? ; exit 1

  \rm -r fort.2?

exit 0
