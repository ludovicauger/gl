#!/bin/ksh
#
 ln -s $1 fort.10
 $SCRATCH/bin/biasdump
 rm fort.10
 exit
