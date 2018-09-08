#!/bin/bash

export LOC_INTFBDIR=.intfb
export INTFBDIR=.intfb

if [ ! -d $LOC_INTFBDIR ]; then 
  mkdir $LOC_INTFBDIR
fi
if [ -f .Makefile.intfb ]; then
  cp -p .Makefile.intfb $LOC_INTFBDIR/Makefile
else
  echo "Missing Makefile for interface blocks"
  exit 1
fi
[ -d $INTFBDIR ] || mkdir $INTFBDIR

files=""
for f in `ls -1 FORC/*`; do
  fortran=0
  echo $f | grep '.F90$' > /dev/null 2>&1 && fortran=1
  echo $f | grep '.f90$' > /dev/null 2>&1 && fortran=1
  echo $f | grep '.F$'   > /dev/null 2>&1 && fortran=1
  echo $f | grep '.f$'   > /dev/null 2>&1 && fortran=1
  if [ "$fortran" == "1" ]; then
    [ "$f" == "FORC/write_netcdf.F90" ] && cp -p $f $LOC_INTFBDIR
    [ "$f" != "FORC/write_netcdf.F90" ] && files="$files $f"
  fi
done

if [ "$files" != "" ]; then
  perl -I. ./surfex_make_intfbl.pl $files
else
  echo "$files empty"
  exit 1
fi
