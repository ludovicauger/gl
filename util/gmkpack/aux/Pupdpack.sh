#!/bin/bash
########################################################################
#
#    Script Pupdpack
#    --------------
#
#    Purpose : In the framework of a pack : distribute throug compilation
#    -------   list then submit update for compilation
#
#    Usage : Pupdpack $1 $2 $3 $4 $5
#    -----
#            $1 : (input) file containing the list of elements to update
#            $2 : (output) restricted list of element to compile
#            $3 : (output) restricted list of object file to get
#            $4 : (input) descriptors for all modules in compilation list
#            $5 : (input) list of all files
#
#    Environment variables :
#    ---------------------
#            GMK_THREADS : number of threads
#            GMKWRKDIR   : main working directory
#            GMKROOT     : gmkpack root directory
#
########################################################################

export LC_ALL=C

echo Recursive update:
\rm -f $2 $3
touch $2 $3
#
MyTmp=$GMKWRKDIR/Pupdpack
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
  $GMKROOT/aux/updpack.sh $4 $5 $1 $2 $3 ${MyTmp}.1 
else
  List=$MyTmp/list
  Outsrc=$MyTmp/outsrc
  Outobj=$MyTmp/outobj
  i=1
  while [ $i -le $ICS_NPROC ] ; do
    \rm -f ${Outsrc}.$i ${Outobj}.$i
    touch ${List}.$i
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
# Copy of input files:
  i=0
  while [ $i -le $ICS_NPROC ] ; do
    i=$((i+1))
    \cp $4 $4.$i
    \cp $5 $5.$i
  done
# Submit parallel update :
  $GMKROOT/aux/Psystem.sh $GMKROOT/aux/updpack.sh $4 $5 $List $Outsrc $Outobj $MyTmp
  cat ${Outsrc}.* 1> $2 2>/dev/null
  cat ${Outobj}.* 1> $3 2>/dev/null
fi
#
\rm -rf $MyTmp
