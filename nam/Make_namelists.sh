#!/bin/sh

if [ "$#" -ne "1" ]; then
  echo "Usage: $0 full-path-to-sms/config_exp.h"
  exit 1
else
  smsconf=$1
  if [ ! -f $smsconf ]; then
    echo "ERROR: $smsconf does not exist!"
    exit 1
  fi
  if [ ! -f Makefile ]; then
    echo "ERROR. No Makefile makefile exists in $PWD!"
    exit 1
  fi
fi

DTG=`date +"%Y%m%d"`
export MAKEUP=yes
source $smsconf
if [ "$?" -ne "0" ]; then
  echo "Could not source $smsconf"
  exit 1
fi

if [ "$EZONE" == "" ]; then 
  EZONE=11
fi

if [ "$NLON" == "" -o "$NLAT" == "" ]; then
  echo "NLON or NLAT not set: $NLON $NLAT"
  exit 1
fi
echo $NLON $NLAT $EZONE

NDLUXG=$(( $NLON - $EZONE ))
NDGUXG=$(( $NLAT - $EZONE ))
SINLAT0=`perl -e "print sin($LAT0 * 3.14159265358979/180.)";`
if [ "$LMPOFF" == "" ]; then 
  LMPOFF=.FALSE.
fi
if [ "$LNOEXTZ" == "" ]; then
  LNOEXTZ=.FALSE.
fi

export NDLUXG NDGUXG SINLAT0 LMPOFF
make clean
if [ "$?" -ne "0" ]; then
  echo "Could not clean"
  exit 1
fi
make
if [ "$?" -ne "0" ]; then
  echo "Could not make"
  exit 1
fi

