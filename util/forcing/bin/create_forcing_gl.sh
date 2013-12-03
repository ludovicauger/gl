#!/bin/bash

igd=".FALSE."
exp=
model=
naminterp=
options=
grib=1
tstep=3600
npoints=1
forc_format="ASCII"

if [ "$#" -eq "0" ]; then
  echo "Usage: $0 -m model [ -o OPTIONS.nam ] [ -n gl-namelist ] [-t forc_tstep] [-d dimension] [ -e experiment ] [-i] [-c] [-f] [ -b BINDIR ] file0 file 1 file2 .... fileN"
  echo
  echo "-f: fa file (default grib)"
  echo "-c: netCDF forcing (default ASCII)"
  echo
  exit 1
fi

set -- $(getopt ifct:e:b:m:n:d:o: "$@")
while [ $# -gt 0 ]; do
  case "$1" in
    (-b) bindir=$2; shift;;
    (-t) tstep=$2; shift;;
    (-m) model=$2; shift;;
    (-d) npoints=$2; shift;;
    (-n) naminterp=$2; shift;;
    (-o) options=$2; shift;;
    (-e) exp=$2; shift;;
    (-f) grib=0;;
    (-i) igd=".TRUE.";;
    (-c) forc_format="NETCDF";;
    (--) shift; break;;
    (-*) echo "$0: error - unrecognized option $1" 1>&2; exit 1;;
    (*)  break;;
  esac
  shift
done

nfiles=$#
if [ "$nfiles" -lt "1" ]; then
  echo "You need at least one input file"
  exit 1
fi
if [ "$model" == "" ]; then
  echo "You need to specify model"
  exit 1
fi
if [ "$naminterp" == "namelist" ]; then
  echo "GL-namelist can not be called namelist! It conflicts with figl namelist"
  exit 1
fi
files=$@

echo options=$options
echo grib=$grib
echo namelist=$naminterp
echo model=$model
echo files=$files

# Move to EXP if needed
if [ "$exp" != "" ]; then
  [ -d $exp ] || mkdir -p $exp
  cd $exp || exit 1
fi

export SRC_SURFEX=$PWD
[ -d MY_RUN/DATA/figl ] || mkdir -p MY_RUN/DATA/figl
i=0
for f in $files; do
  if [ -f $f ]; then
    ii=`perl -e "printf('%8.8i', '$i')"`
    if [ "$grib" -eq 1 ]; then
      ln -sf $f $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_${ii}_grib
    else
      ln -sf $f $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_${ii}_fa
    fi
  else
    echo "File: $f not found!"
    exit 1
  fi
  i=$(( $i + 1 ))
done

# Create FIGL namelist
FORMAT="GRIB"
[ "$grib" -ne "1" ] && FORMAT="FA"

# GL namelist
if [ "$naminterp" != "" ]; then
  [ "$naminterp" != "naminterp" ] && ln -sf $naminterp naminterp
  grep -i INPUT_FORMAT naminterp | grep $FORMAT
  if [ "$?" -ne "0" ]; then
    echo "You have a mismatch in wanted format in script and provided namelist $naminterp"
    exit 1
  fi
else
  cat > naminterp << EOF
&NAMINTERP
  LIGNORE_DUPLICATES=$igd,
/
EOF
fi

# If OPTIONS.nam is provided
if [ "$options" != "" ]; then
  if [ "$options" != "OPTIONS.nam" ]; then
    ln -sf $options OPTIONS.nam
  fi
else
   touch OPTIONS.nam
fi

# Create FIGL namelist
format="grib"
[ "$grib" -ne "1" ] && format="fa"
# Create figl namelist
cat > namelist << EOF
&FORCING
  NAM_MODE="GL",
  NAM_FORMAT="$format",
  FORC_INTERV=$tstep,
/
EOF

# Create MY_PARAM
cat > MY_PARAM.nam << EOF
&NAM_MY_PARAM  YEXPERIMENT_NAME   = 'FIGL        '     ,
               NUMBER_GRID_CELLS  = $npoints           ,
               NUMBER_OF_TIME_STEPS_INPUT  = $nfiles   ,
               NUMBER_OF_TIME_STEPS_FINAL  = $nfiles   ,
               ZATM_FORC_STEP     = $tstep             ,
               YFORCING_FILETYPE  = "$forc_format"     ,
/
EOF

# Run program
if [ "$BINDIR" != "" ]; then
  $BINDIR/PRE_INPUT_EXPERIMENT || exit 1
else
  if [ "$bindir" != "" ]; then
    $bindir/PRE_INPUT_EXPERIMENT || exit 1
  else
    PRE_INPUT_EXPERIMENT || exit 1
  fi
fi
