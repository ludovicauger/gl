#!/bin/bash
########################################################################
#
#    Script Pviewpack
#    --------------
#
#    Purpose : In the framework of a pack : distribute elements
#    -------   to make "view" descriptors files
#
#    Usage : Pviewpack $1 $2
#    -----
#            $1 : (input) list of files
#            $2 : (output) file containing the list of descriptors
#
#    Environment variables :
#    ---------------------
#            GMK_THREADS : number of threads
#            GMKWRKDIR   : main working directory
#            GMKROOT     : gmkpack root directory
#
########################################################################
#

export LC_ALL=C

MyTmp=$GMKWRKDIR/Pviewpack
mkdir -p $MyTmp
#
if [ "$GMK_THREADS" ] ; then
  if [ $GMK_THREADS -gt 1 ] ; then
    ICS_NPROC=$GMK_THREADS
  else
    ICS_NPROC=1
  fi
else
  ICS_NPROC=1
fi

if [ $ICS_NPROC -eq 1 ] ; then
  $GMKROOT/aux/viewpack.sh $1 $2
else
  List=$1
  Viewlist=$MyTmp/viewlist
  i=1
  while [ $i -le $ICS_NPROC ] ; do
    touch ${List}.$i ${Viewlist}.$i
    i=$((i+1))
  done
# Circular distribution :
  i=0
  for file in $(cat $1) ; do
    i=$((i+1))
    if [ $i -gt $ICS_NPROC ] ; then
      i=1
    fi
    echo $file >> ${List}.$i
  done
# Submit parallel description :
  $GMKROOT/aux/Psystem.sh $GMKROOT/aux/viewpack.sh $List $Viewlist
  cat ${Viewlist}.* > $2
fi
#
\rm -rf $MyTmp
