#!/bin/bash
########################################################################
#
#    Script bl95stuffpack
#    --------------------
#
#    Purpose : In the framework of a pack : to generate blacklist-related 
#    -------   source files
#
#    Usage : bl95stuffpack $1
#    -----
#               $1 : pack content to update (in/out)
#
#    Environment variables :
#    ---------------------
#            MKTOP      : directory of all source files
#            GMKWRKDIR     : main working directory
#            GMKROOT    : gmkpack root directory
#            MKMAIN
#            MODINC
#            AWK
#            CPP
#            MACROS_CC
#
########################################################################
#
packlist=$1
MyTmp=$GMKWRKDIR/bl95stuffpack
mkdir -p $MyTmp
cd $MyTmp
#
# "Shrink" packlist by removing what is not-used
# ----------------------------------------------
#
echo Check bla content ...
\cp $packlist packlist.bak
for dir in \
  compiler \
  ; do
  if [ $(grep ^bla\/${dir}\/ $packlist | wc -l) -ne 0 ] ; then
    echo WARNING : Content of directory bla/$dir is now ignored :
    grep ^bla\/${dir}\/ $packlist
    grep -v ^bla\/${dir}\/ $packlist > mylist
    \mv mylist $packlist
  fi
done
#
cmp -s $packlist packlist.bak
if [ $? -ne 0 ] ; then
  echo
  echo bla final content :
  echo =================
  grep ^bla\/ $packlist
  echo
fi

grep -v "\.b$" $packlist > mylist
\mv mylist $packlist

export BL95NAME=$TARGET_PACK/$GMKSYS/bl95.x
#
# Build precompiler if source code has been detected and binary is absent :
# -----------------------------------------------------------------------
echo
if [ $(grep -c ^bla\/compiler\/ packlist.bak) -ne 0 ] ; then
  if [ ! -f $BL95NAME ] ; then
    echo Build precompiler ...
    $GMKROOT/aux/syspack.sh bl95
    if [ $? -ne 0 ] || [ ! -f $BL95NAME ] ; then
      cd $GMKWRKDIR
      \rm -rf bl95stuffpack
      exit 1
    fi
  fi
fi
\rm packlist.bak

cd $GMKWRKDIR
\rm -rf bl95stuffpack
