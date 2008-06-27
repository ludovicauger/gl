#!/bin/bash
########################################################################
#
#    Script wrkpack
#    --------------
#
#    Purpose : In the framework of a pack : to create/clean the working
#    -------   directory
#
#    Usage : . wrkpack.sh
#
########################################################################
#
export GMKTMP=${GMKTMP:=/tmp}
export GMKWRKDIR=$GMKTMP/gmktmp.$$
mkdir -p $GMKWRKDIR 2> /dev/null
if [ ! -d $GMKWRKDIR ] ; then
  echo directory $GMKWRKDIR could not be created
  exit 1
else
  echo GMKWRKDIR=$GMKWRKDIR
  for file in $(\ls -1a $GMKWRKDIR | grep -v "^\.*\.$") ; do
    \rm -rf $GMKWRKDIR/$file
  done
fi
