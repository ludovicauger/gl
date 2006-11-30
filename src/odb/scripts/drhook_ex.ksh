#!/bin/ksh
trap 'set +x; echo "Received signal, aborting ..."; exit 1' 1 2 3 15 
#
# Run the 3 test examples provided in the Dr.Hook distribution
#
# These examples have been tested on ibm_power4 platform
# where memory profiling and Mflop-counters are definitely available.
#
# Change the FC and LIBS first if you want to run it on your platform.
#
# Usage : drhook_ex.ksh [$ARCH]
# 

set -veu

if [[ $# -eq 1 ]] ; then
  export ARCH=$1
else
  export ARCH=${ARCH:=ibm_power4}
fi

if [[ "$ARCH" = ibm_power4 ]] ; then
#-- IBM Power4
  FC="xlf90_r -g -qsmp=omp -qextname -qsuffix=cpp=F90 -qfree=F90 -I."
  LIBS="-L. -ldrhook -L/usr/pmapi/lib -lpmapi"
elif [[ "$ARCH" = rs6000 ]] ; then
#-- IBM Power3 (at ECMWF)
  FC="xlf90_r -g -qsmp=omp -qextname -qsuffix=cpp=F90 -qfree=F90 -I."
  LIBS="-L. -ldrhook"
elif [[ "$ARCH" = linux ]] ; then
#-- Linux with Potrland Group F90
  FC="pgf90 -mp -I. -g -Ktrap=fp -O1 -fPIC"
  LIBS="-L. -ldrhook -Wl,-export-dynamic"
elif [[ "$ARCH" = linuxg95 ]] ; then
#-- Linux with Potrland Group F90
  FC="g95 -mp -I. -g -fno-second-underscore"
  LIBS="-L. -ldrhook"
elif [[ "$ARCH" = ia64 ]] ; then
#-- Linux with Intel F90
  FC="ifort -openmp -cpp -I. -g -fpe0 -O1 -assume byterecl -assume cc_omp -traceback \
            -assume cc_omp -assume underscore -lowercase -nomixed_str_len_arg -fPIC"
  LIBS="-L. -ldrhook -Wl,-export-dynamic"
else
  echo "***Error: Unrecognized ARCH=$ARCH"
  echo "          Please edit this file $0"
  exit 1
fi

#-- In case of shareable linkage ...

LD_LIBRARY_PATH=${LD_LIBRARY_PATH:=.}
if [[ "$LD_LIBRARY_PATH" != "." ]] ; then
  LD_LIBRARY_PATH=".:${LD_LIBRARY_PATH}"
fi
export LD_LIBRARY_PATH

#-- Initialize (outside this script) the following to 0/1 to prevent/allow running GNU-debugger
export GNUDEBUGGER=${GNUDEBUGGER:=0}

set -xv

#-------------------------------------------------------------------------
# Example#1 : Generate Dr.Hook, run and fail in divide by zero
#-------------------------------------------------------------------------

./insert_drhook drhook_ex1.F90
$FC -I. _drhook_ex1.F90 -o drhook_ex1.x $LIBS
env DR_HOOK=1 ./drhook_ex1.x || :

#-------------------------------------------------------------------------
# Example#2 : With the previous case fixed experience with watch point
#-------------------------------------------------------------------------

./insert_drhook drhook_ex2.F90
$FC -I. _drhook_ex2.F90 -o drhook_ex2.x $LIBS
env DR_HOOK=1 ./drhook_ex2.x || :

#-------------------------------------------------------------------------
# Example#3 : Experience with different profilings. Also silence Dr.Hook!
#-------------------------------------------------------------------------

./insert_drhook drhook_ex3.F90
$FC -I. _drhook_ex3.F90 -o drhook_ex3.x $LIBS
export DR_HOOK=1

export DR_HOOK_SILENT=1
export DR_HOOK_SHOW_PROCESS_OPTIONS=0

#-- Wall clock profile
env DR_HOOK_OPT=wallprof ./drhook_ex3.x
cat drhook.prof.0

#-- CPU-time profile
env DR_HOOK_OPT=cpuprof ./drhook_ex3.x
cat drhook.prof.0

#-- Mflop-counter profile
env DR_HOOK_OPT=hpmprof ./drhook_ex3.x
cat drhook.prof.0

#-- Memory profile (only)
env DR_HOOK_OPT=memprof ./drhook_ex3.x
cat drhook.prof.0-mem
