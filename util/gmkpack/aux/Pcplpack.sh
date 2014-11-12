#!/bin/bash
########################################################################
#
#    Script Pcplpack
#    --------------
#
#    Purpose : In the framework of a pack : distribute compilation then
#    -------   submit distributed compilation
#
#    Usage : Pcplpack $1
#    -----
#              $1 : global file list of element to compile
#
#    Environment variables :
#    ---------------------
#            GMK_THREADS : number threads
#            GMKWRKDIR   : main working directory
#            GMKROOT     : gmkpack root directory
#
########################################################################

export LC_ALL=C

echo Compile:
if [ ! -s $1 ] ; then
  exit 0
fi
MyTmp=$GMKWRKDIR/Pcplpack
Dirwork=$MyTmp/dirwork
mkdir -p $MyTmp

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
  mkdir -p $Dirwork
  $GMKROOT/aux/cplpack.sh $1 $Dirwork
else
  List=$MyTmp/list
  i=1
  while [ $i -le $ICS_NPROC ] ; do
    touch ${List}.$i
    mkdir -p ${Dirwork}.$i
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
# Submit parallel compilation :
  $GMKROOT/aux/Psystem.sh $GMKROOT/aux/cplpack.sh $List $Dirwork
# NN=$(wc -l $1 | cut -d" " -f1)
# LL=$((((NN-1)/ICS_NPROC)+1))
# split -l $LL $1 
fi
#
\rm -rf $MyTmp
