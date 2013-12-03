#!/bin/bash

function usage(){
  echo "Usage: $0 exp startDTG endDTG stationlist [-f fstep ] [-l lstep ] [-s stepint ] [-i fcint ] [-o OPTIONS.nam ] [-t forc_tstep] [-s stationfile] [-a ] [-b BINDIR ] [-z input-format] [-c config] [-h] [-d clim-data to be linked ]"
  echo
  echo "-a: ASCII forcing (default netCDF)"
  exit 1
}

exp=
stationfile=
options=
model="arome_norway25"
fstep=3
lstep=8
fcint=6
stepint=1
tstep=3600
npoints=0
inp_format="netcdf"
forc_format="NETCDF"
config="AromeFeltReaderConfig.xml"
header=1

if [ "$#" -eq "0" ]; then
  usage
fi

fstep_in=
lstep_in=
stepint_in=
fcint_in=
set -- $(getopt at:b:d:o:m:f:l:s:i:z:c: "$@")
while [ $# -gt 0 ]; do
  case "$1" in
    (-b) bindir=$2; shift;;
    (-t) tstep=$2; shift;;
    (-o) options=$2; shift;;
    (-a) forc_format="ASCII";;
    (-f) fstep_in=$2;  shift;;
    (-m) model=$2; shift;;
    (-l) lstep_in=$2;  shift;;
    (-s) stepint_in=$2;  shift;;
    (-i) fcint_in=$2;  shift;;
    (-z) inp_format=$2; shift;;
    (-c) config=$2; shift;;
    (-h) header=0; shift;;
    (-d) CLIM_PGD_DATA=$2; shift;;
    (--) shift; break;;
    (-*) echo "$0: error - unrecognized option $1" 1>&2; exit 1;;
    (*)  break;;
  esac
  shift
done

if [ "$#" -ne "4" ]; then
  usage
else
  case $model in
    "arome_norway25")
      MODEL="AROME_NORWAY25"
      model2="AROME_Norway25"
    ;;
    *)
      echo "Invalid model $model"
    ;;
  esac
  exp=$1
  startDTG=$2
  if [ "$startDTG" -lt "1900010100" -o "$startDTG" -gt "2100010100" ]; then
    echo "Please provide a valid startDTG (10 digits): $startDTG"
    exit 1
  fi
  endDTG=$3
  if [ "$endDTG" -lt "1900010100" -o "$endDTG" -gt "2100010100" ]; then
    echo "Please provide a valid endDTG (10 digits): $endDTG"
    exit 1
  fi

  stationlist=$4
  [ "$fstep_in"   != "" ] && fstep=$fstep_in
  [ "$lstep_in"   != "" ] && lstep=$lstep_in
  [ "$stepint_in" != "" ] && stepint=$stepint_in
  [ "$fcint_in"   != "" ] && fcint=$fcint_in

  # If OPTIONS.nam is provided
  if [ "$options" != "" ]; then
    if [ "$options" == "OPTIONS.nam" ]; then
      echo
      echo "The file containing input offline SURFEX settings should not be called OPTIONS.nam as this file will"
      echo "be generated depending on domain/time settings"
      exit 1
    fi
  fi
  case $inp_format in
    "felt"|"netcdf"|"grib")
    ;;
    *)
      echo "Invalid input format: $inp_format"
      exit 1
    ;;
  esac
  case $forc_format in
    "ASCII"|"NETCDF"|"BINARY")
    ;;
    *)
      echo "Invalid forcing format: $forc_format"
      exit 1
    ;;
  esac
fi

lons=""
lats=""
pzs=""
dxdy=""
npoints=0
[ -f TOPO ] && rm TOPO
if [ -f $stationlist ]; then
  echo "Reading station list:"
  while read line; do
    if [ "$line" != "" -a $header -eq 0 ]; then
      echo $line | grep '^#' > /dev/null 2>&1
      if [ "$?" -ne "0" ]; then
        npoints=$(($npoints+1));
        wmo=`echo $line | awk {'print $1'}`
        sno=`echo $line | awk {'print $2'}`
        lat=`echo $line | awk {'print $3'}`,
        lon=`echo $line | awk {'print $4'}`,
        pzs=`echo $line | awk {'print $5'}`,
        nam=`echo $line | awk {'print $6" "$7" "$8" "$9'}`
        echo "Station ${npoints}: $lon $lat $pzs $nam"
        lons="$lons $lon"
        lats="$lats $lat"
        pzss="$pzss $pzs"
        dxdy="$dxdy 0.01,"
        #echo $lat $lon $pzs >> TOPO
      fi
    fi
    header=0
  done < "$stationlist"
else
  echo "You must provide a file for stationlist. $stationlist does not exists!"
  exit 1
fi

if [ "$npoints" -eq "0" ]; then
  echo "ERROR: No points found in $stationlist!"
  exit 1
fi

# Set SURFEX path
if [ "$SRC_SURFEX" != "" ]; then
  exp=$SRC_SURFEX/MY_RUN/KTEST/$exp
  offline=1
else
  SRC_SURFEX=$PWD/$exp
  exp=$SRC_SURFEX
  offline=0
fi
export SRC_SURFEX

# Move to EXP
[ -d $exp ] || mkdir -p $exp
cd $exp || exit 1

export SRC_SURFEX
[ -d $SRC_SURFEX/MY_RUN/DATA/figl ] && rm -r $SRC_SURFEX/MY_RUN/DATA/figl
mkdir -p $SRC_SURFEX/MY_RUN/DATA/figl

dtg=$startDTG
nyear=`echo $dtg | cut -c1-4`
nmonth=`echo $dtg | cut -c5-6`
nday=`echo $dtg | cut -c7-8`
xtime=`echo $dtg | cut -c9-10`
xtime=`perl -e "print($xtime * 3600.);"`
filedtg=$dtg
dtgtmp=`echo $dtg | cut -c1-4`"-"`echo $dtg | cut -c5-6`"-"`echo $dtg | cut -c7-8`" "`echo $dtg | cut -c9-10`":00"
nextdtgcycle=`date --date "$dtgtmp $fcint hours" +%Y%m%d%H`
hh_first=`echo $filedtg | cut -c9-10`
#fstep0=`perl -e "print $hh_first % $fcint"`
#fstep0=$( perl -e "print($hh_first % $fcint)" )
fstep0=$(( $hh_first % $fcint ))
ll=$fstep0
ifile=0
print=1
inpts=0
while [ "$dtg" -le "$endDTG" ]; do
   [ "$dtg" -gt "$endDTG" ] && exit

   today=`date +%Y%m%d%H`
   
   case $inp_format in
     "netcdf")
       if [ "$filedtg" -gt "2013101212" -a "$filedtg" -le "$today" ]; then
         filepattern="/starc/DNMI_${MODEL}/@YYYY@/@MM@/@DD@/${model2}_@HH@.nc_@YYYY@@MM@@DD@"
       else
         echo "No file pattern defined for netCDF files for $filedtg"
         echo "Archiving on STARC started 2013101212"
         exit 1
       fi
     ;;
     "felt")
       if [ "$filedtg" -gt "2013110100" -a "$filedtg" -le "$today" ]; then
         filepattern="/vol/fou/atmos5/${model}/@YYYY@/@MM@/@DD@/${model2}_@HH@.dat_@YYYY@@MM@@DD@"
       elif  [ "$filedtg" -ge "2013042100" -a "$filedtg" -le "2013112006" ]; then
         filepattern="/vol/fou/atmos4/${model}/@YYYY@/@MM@/@DD@/${model2}_@HH@.dat_@YYYY@@MM@@DD@"
       elif  [ "$filedtg" -ge "2013021818" -a "$filedtg" -le "2013041506" ]; then
         filepattern="/vol/fou/atmos3/${model}/@YYYY@/@MM@/@DD@/${model2}_@HH@.dat_@YYYY@@MM@@DD@"
       else
         [ "$print" -eq "1" ] && echo "WARNING: No file pattern defined for felt files for $filedtg"
       fi
       [ "$config" != "AromeFeltReaderConfig.xml" ] && ln -sf $config .
     ;;
     "grib")
       echo "File pattern for $inp_format not defined!"
       exit 1

       [ "$config" != "AromeGribReaderConfig.xml" ] && ln -sf $config .
     ;;
     *)
       echo "File pattern for $inp_format not defined!"
       echo "Allowed formats: netcdf/felt/grib"
       exit 1
     ;;
   esac
   yy=`echo $filedtg | cut -c1-4`
   mm=`echo $filedtg | cut -c5-6`
   dd=`echo $filedtg | cut -c7-8`
   hh=`echo $filedtg | cut -c9-10`
   LL=$( perl -e "printf('%2.2i', '$ll')" )
   LLL=$( perl -e "printf('%3.3i', '$ll')" )
   LLLL=$( perl -e "printf('%4.4i', '$ll')" )
   filepattern_mod=$filepattern
   filepattern_mod=`echo $filepattern_mod | sed "s/@YYYY@/$yy/g"`
   filepattern_mod=`echo $filepattern_mod | sed "s/@MM@/$mm/g"`
   filepattern_mod=`echo $filepattern_mod | sed "s/@DD@/$dd/g"`
   filepattern_mod=`echo $filepattern_mod | sed "s/@HH@/$hh/g"`
   filepattern_mod=`echo $filepattern_mod | sed "s/@LL@/$LL/g"`
   filepattern_mod=`echo $filepattern_mod | sed "s/@LLL@/$LLL/g"`
   filepattern_mod=`echo $filepattern_mod | sed "s/@LLLL@/$LLLL/g"`

   # Sym-link file
   cstep=$( perl -e "printf('%8.8i', '$ifile')" )
   if [ -f $filepattern_mod ]; then
     ln -sf $filepattern_mod $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_${cstep}_${inp_format} || exit 1
     [ "$print" -eq "1" ] && echo "Using input file: $filepattern_mod as file number $ifile ifile"
     print=0
   else
     [ "$print" -eq "1" ] && echo "WARNING: $filepattern_mod not found"
     print=0
     ll=$(( $ll + $stepint ))
   fi

  if [ "$dtg" -eq "$nextdtgcycle" ]; then
    dtgtmp=`echo $dtg | cut -c1-4`"-"`echo $dtg | cut -c5-6`"-"`echo $dtg | cut -c7-8`" "`echo $dtg | cut -c9-10`":00"
    dtgcycle=$dtg
    nextdtgcycle=`date --date "$dtgtmp $fcint hours" +%Y%m%d%H`
    ll=$fstep
  fi
  if [ "$ll" -ge "$lstep" ]; then
    ll=$fstep
    filedtg=$dtgcycle
    ifile=$(( $ifile + 1 ))
    print=1
  else
    ll=$(( $ll + $stepint ))
  fi
  inpts=$(( $inpts + 1 ))
  dtgtmp=`echo $dtg | cut -c1-4`"-"`echo $dtg | cut -c5-6`"-"`echo $dtg | cut -c7-8`" "`echo $dtg | cut -c9-10`":00"
  seconds=`perl -e "print($stepint * $tstep);"`
  dtg=`date --date "$dtgtmp $seconds seconds" +%Y%m%d%H`

   # Exit
   [ "$dtg" -eq "$endDTG" ] && dtg=`date --date "$dtgtmp $seconds seconds" +%Y%m%d%H`
done

# If OPTIONS.nam is provided
if [ "$options" != "" ]; then
  [ -f OPTIONS.nam ] && rm OPTIONS.nam
  cp $options OPTIONS.nam
else
   [ -f OPTIONS.nam ] && rm OPTIONS.nam
   touch OPTIONS.nam
fi
cat >> OPTIONS.nam <<EOF
&NAM_PGD_GRID
  CGRID="LONLATVAL",
/
&NAM_LONLATVAL
  NPOINTS=$npoints,
  XX=$lons
  XY=$lats
  XDX=$dxdy
  XDY=$dxdy
/
&NAM_PREP_SURF_ATM
  NYEAR=$nyear,
  NMONTH=$nmonth,
  NDAY=$nday,
  XTIME=$xtime,
/
EOF

# Create FIGL namelist
cat > namelist << EOF
&FORCING
  NAM_MODE="FIMEX",
  NAM_FORMAT="$inp_format",
  FORC_INTERV=$tstep,
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  NPOINTS=$npoints,
  NAM_LATS=$lats,
  NAM_LONS=$lons,
  LCONTINUE_ON_ERROR=.TRUE.,
  MYPRINTLEV=0,
/
&NAM_PUREF
/
&NAM_PZREF
/
&NAM_PZS
/
&NAM_PLON
/
&NAM_PLAT
/
&NAM_PPS
/
&NAM_PTA
/
&NAM_PQA
/
&NAM_PLW
/
&NAM_PDIR_SW
/
&NAM_PSCA_SW
/
&NAM_PLW
/
&NAM_PRAIN
/
&NAM_PSNOW
/
&NAM_PWINDDIR
/
&NAM_PWINDSPEED
/
&NAM_PCO2
/
EOF

# Create MY_PARAM
if [ "$param" != "" ]; then
  ln -sf $param MY_PARAM.nam
else
  cat > MY_PARAM.nam << EOF
&NAM_MY_PARAM  YEXPERIMENT_NAME   = 'FIGL        '     ,
               NUMBER_GRID_CELLS  = $npoints           ,
               NUMBER_OF_TIME_STEPS_INPUT  = $inpts   ,
               NUMBER_OF_TIME_STEPS_FINAL  = $inpts   ,
               ZATM_FORC_STEP     = $tstep             ,
               YFORCING_FILETYPE  = "$forc_format"     ,
/
EOF
fi

if [ "$forc_format" == "ASCII" ]; then
  rm -f Params_config.txt
  rm -f Forc_*.txt
fi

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

# Link surfex thingys
if [ "$offline" -eq "1" ]; then
  [ -d $SRC_SURFEX/MY_RUN/ECOCLIMAP ] && ln -sf $SRC_SURFEX/MY_RUN/ECOCLIMAP/*.bin .
  ln -s $SRC_SURFEX/exe/PGD$XYZ ./pgd.exe
  ln -s $SRC_SURFEX/exe/PREP$XYZ ./prep.exe
  ln -s $SRC_SURFEX/exe/OFFLINE$XYZ ./offline.exe
fi

# Make links to physiography data
if [ "$CLIM_PGD_DATA" != "" ]; then
  ln -s $CLIM_PGD_DATA/* .
fi
