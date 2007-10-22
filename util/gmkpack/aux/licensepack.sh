#!/bin/bash
########################################################################
#
#    Script licensepack
#    ----------------
#
#    Purpose : In the framework of a pack : to control the use of interactive 
#    -------   mode and the match of the compilation script with the current
#              gmkpack version.
#
#    Usage : licensepack
#    -----
#
#    Environment variables :
#    ---------------------
#            GMKROOT        : gmkpack root directory
#            GMKFILE        : architecture file name
#            LOGNAME        : user logname
#            ENVIRONMENT    : environment mode
#
########################################################################

if [ "$ENVIRONMENT" = "INTERACTIVE" ] || [ "$ENVIRONMENT" != "BATCH" ] ; then
  if [ -f $GMKROOT/licensed/$GMKFILE ] ; then
    if [ $(grep -c "^$LOGNAME$" $GMKROOT/licensed/$GMKFILE) -eq 0 ] ; then
      echo
      echo " INTERACTIVE MODE IS NOW CURRENTLY OFF."
      echo " To enable it, apply for it to your gmkpack administrator."
      echo " Your environment : $ENVIRONMENT"
      exit 1
    fi
  fi
fi
if [ -f $TARGET_PACK/.gmkfile/$GMKFILE ] ; then
  GMKFILEPATH=$TARGET_PACK/.gmkfile
elif [ -f $HOME/.gmkpack/arch/$GMKFILE ] ; then
  GMKFILEPATH=$HOME/.gmkpack/arch
else
  GMKFILEPATH=$GMKROOT/arch
fi
if [ $(grep -c LD_SYS05 $GMKFILEPATH/$GMKFILE) -eq 0 ] ; then
  echo
  echo " This script does not match the version of gmkpack you are using."
  echo " You should remake your script."
  exit 1
fi
if [ ! "$GMKWRKDIR" ] ; then
  echo
  echo " This script does not match the version of gmkpack you are using."
  echo " You should remake your script."
  exit 1
fi
