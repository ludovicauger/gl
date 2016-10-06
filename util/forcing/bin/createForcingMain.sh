#!/bin/bash

function usage(){
  opts=""
  case $geoMode in
    "points")
      args="stationlist [config-file]"
      opts="[-c config] -[k]"
      formats="Fileformats:\n  grib/fa\n  FIMEX = netcdf/felt/grib\n  ASCII = KDVH\n"
    ;;
    "domain")
      args="domain-definition [config-file]"
      opts="[-c config]"
      formats="Fileformats:\n  grib/fa\n  FIMEX = netcdf/felt/grib\n"
    ;;
    *)
      echo "Not a valid mode $geoMode"
      exit 1
    ;;
  esac
  echo "Usage: $0 exp startDTG endDTG $args [-o OPTIONS nam] [-t forc_tstep] [-a] [-b BINDIR ] [-p prepfile] [-g] [-f default-file-format] [-F first-timstep] [-L last-time-step] [-S step-intervall] [-P file-pattern] [-I forecast-intervall] [-H level] [-d] [-s] [-r value] [-G] [-O] [-A] [-u] [-R] [-M] [-U] $opts"
  echo
  
  echo "-a: ASCII forcing (default netCDF)"
  if [ "$geoMode" == "points" ]; then
    echo "-k: Default mode is observations from KDVH (ASCII)"
  fi
  echo "-g: Mode=GL"
  echo "-o: Offline OPTIONS.nam"
  echo "-d: \"semi-dry\" run. No creation of namelists and linking of PGD files etc."
  echo "-s: screenlevel parameter"
  echo "-r: \"rel\" or \"spes\" humidity"
  echo "-G: Orography in geopotential"
  echo "-O: Single variable where default is multiple"
  echo "-A: Turn off default accumulated values"
  echo "-u: Not read units (make sure content is what you expect)"
  echo "-U: Not read units for radiation"
  echo "-R: Rainfall has units mm (default kg/m^2)"
  echo "-M: Snowfall has units mm (default kg/m^2)"
  echo ""
  echo " All file depending options are default values and used for values "
  echo " not defined in the config file or if no config file is provided"
  echo ""
  printf "$formats"
  exit 1
}

#set -x
opts=""
geoMode=""
echo $0 | grep "createForcingPoints" > /dev/null
[ "$?" -eq "0" ] && geoMode="points"
echo $0 | grep "createForcingDomain" > /dev/null
[ "$?" -eq "0" ] && geoMode="domain"
if [ "$geoMode" == "" ]; then
  echo "This script ($0) should not be called directly!"
  exit 1
fi

bindir=""
forc_format="NETCDF"
header=1
options=""
prepfile=""
if [ "$#" -eq "0" ]; then
  usage
fi

prepare=1
copy=0
set -- $(getopt ap:t:b:o:f:c:r:sgCrdkGOAuURMF:L:S:P:I:H: "$@")
while [ $# -gt 0 ]; do
  case "$1" in
    (-b) bindir=$2; shift;;
    (-t) opts="$opts $1 $2"; shift;;
    (-f) opts="$opts $1 $2"; shift;;
    (-c) opts="$opts $1 $2"; shift;;
    (-o) options=$2; shift;;
    (-C) copy=1;;
    (-r) opts="$opts $1 $2"; shift;;
    (-s) opts="$opts $1";;
    (-k) opts="$opts -o";;
    (-a) forc_format="ASCII";opts="$opts $1";;
    (-p) prepfile=$2; shift;;
    (-g) opts="$opts $1";;
    (-d) prepare=0; opts="$opts $1";;
    (-F) opts="$opts $1 $2"; shift;;
    (-L) opts="$opts $1 $2"; shift;;
    (-S) opts="$opts $1 $2"; shift;;
    (-P) opts="$opts $1 $2"; shift;;
    (-I) opts="$opts $1 $2"; shift;;
    (-H) opts="$opts $1 $2"; shift;;
    (-G) opts="$opts $1";;
    (-O) opts="$opts $1";;
    (-A) opts="$opts $1";;
    (-u) opts="$opts $1";;
    (-U) opts="$opts $1";;
    (-R) opts="$opts $1";;
    (-M) opts="$opts $1";;
    (--) shift; break;;
    (-*) echo "$0: error - unrecognized option $1" 1>&2; exit 1;;
    (*)  break;;
  esac
  shift
done

if [ "$#" -ne "4" -a "$#" -ne "5" ]; then
  usage
else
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
  geoFile=$4
  [ `dirname $geoFile` == "." ] && geoFile=$PWD/$geoFile
  if [ ! -f $geoFile ]; then
    echo "No geoFile $geoFile found!"
    exit 1
  fi
  configFile=""
  if [ "$#" -eq "5" ]; then
    configFile=$5
    if [ ! -f $configFile ]; then
      echo "Config file is specified but no config file $configFile found!"
      exit 1
    fi
    [ `dirname $configFile` == "." ] && configFile=$PWD/$configFile
  fi

  case $forc_format in
    "ASCII"|"NETCDF"|"BINARY")
    ;;
    *)
      echo "Invalid forcing format: $forc_format"
      exit 1
    ;;
  esac

  if [ "$options" != "" ]; then
    if [ "$options" == "OPTIONS.nam" -o "$options" == "OPTIONS.nam_pgd" -o "$options" == "OPTIONS.nam_prep" -o "$options" == "OPTIONS.nam_offline" ]; then
      echo "The provide OPTIONS.nam can not be called OPTIONS.nam, OPTIONS.nam_pgd, OPTIONS.nam_prep or OPTIONS.nam_offline"
      echo "These files wil be generated!"
      exit 1
    fi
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
  export DR_HOOK_NOT_MPI=1

  # Move to EXP
  [ -d $exp ] || mkdir -p $exp
  cd $exp || exit 1
  export SRC_SURFEX

  echo "Link and create input files for forcing and OPTIONS.nam_pgd"
  echo MakeLinksAndFiglNamelist.sh $startDTG $endDTG $geoMode $geoFile $configFile $opts
  MakeLinksAndFiglNamelist.sh $startDTG $endDTG $geoMode $geoFile $configFile $opts || exit 1

  if [ "$forc_format" == "ASCII" ]; then
    rm -f Params_config.txt
    rm -f Forc_*.txt
  fi
  echo "Create forcing"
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

  if [ "$prepare" -eq "1" ]; then
    echo "Create OPTIONS.nam_prep"
    dtg=$startDTG
    nyear=`echo $dtg | cut -c1-4`
    nmonth=`echo $dtg | cut -c5-6`
    nday=`echo $dtg | cut -c7-8`
    xtime=`echo $dtg | cut -c9-10`
    xtime=`perl -e "print($xtime * 3600.);"`
    if [ "$prepfile" != "" ]; then
      if [ -f $prepfile -a $prepfile != "INFILE.lfi" ]; then
        ln -sf $prepfile INFILE.lfi
      fi
      ln -sf $pgd INFILE_PGD.lfi
      cat > OPTIONS.nam_prep.pm <<EOF
%prep=(
 NAM_PREP_SURF_ATM=>{
  NYEAR        => '$nyear,',
  NMONTH       => '$nmonth,',
  NDAY         => '$nday,',
  XTIME        => '$xtime,',
  CFILE        => '"INFILE",',
  CFILETYPE    => '"LFI",',
  CFILEPGD     => '"INFILE_PGD",',
  CFILEPGDTYPE => '"LFI",',
 },
);
EOF
    else
      cat > OPTIONS.nam_prep.pm <<EOF
%prep=(
 NAM_PREP_SURF_ATM=>{
  NYEAR  => '$nyear,',
  NMONTH => '$nmonth,',
  NDAY   => '$nday,',
  XTIME  => '$xtime,',
 },
 NAM_PREP_ISBA=>{
  XHUG_SURF => '0.2,',
  XHUG_ROOT => '0.2,',
  XHUG_DEEP => '0.2,',
  XTG_SURF  => '285.,',
  XTG_ROOT  => '288.,',
  XTG_DEEP  => '292.,',
 },
 NAM_PREP_TEB=>{
  XTI_ROAD => '285.,',
  XTI_BLD  => '285.,',
  XTS_ROAD => '285.,',
  XTS_ROOF => '285.,',
  XTS_WALL => '285.,',
  XWS_ROAD => '0.,',
  XWS_ROOF => '0.,',
 },
 NAM_PREP_SEAFLUX=>{
  XSST_UNIF => '285.,',
 },
 NAM_PREP_WATFLUX=>{
  XTS_WATER_UNIF => '285.,',
 },
);
EOF
    fi

    # If OPTIONS.nam is provided for offline
    if [ "$options" != "" ]; then
      cp $options OPTIONS.nam_offline
      grep -i cforcing_filetype OPTIONS.nam_offline > /dev/null 2>&1
      # If forcing filetype is set
      if [ "$?" -eq "0" ]; then
        # Check if it is a mismatch
        grep -i cforcing_filetype OPTIONS.nam_offline | grep -v $forc_format > /dev/null 2>&1
        if [ "$?" -eq "0" ]; then
          line=`grep -i cforcing_filetype OPTIONS.nam_offline`
          echo "WARNING: Mismatch in forcing format in generation and OPTIONS.nam"
          echo "Changing to $forc_format in OPTIONS.nam"
          cp OPTIONS.nam_offline OPTIONS.nam.tmp
          sed -e "s/$line/  CFORCING_FILETYPE=\"$forc_format\",/" OPTIONS.nam.tmp > OPTIONS.nam_offline
          rm OPTIONS.nam.tmp
        fi
      fi
    fi

    # Link surfex thingys
    if [ "$offline" -eq "1" ]; then
      [ -d $SRC_SURFEX/MY_RUN/ECOCLIMAP ] && ln -sf $SRC_SURFEX/MY_RUN/ECOCLIMAP/*.bin .
      ln -sf $SRC_SURFEX/exe/PGD$XYZ ./pgd.exe
      ln -sf $SRC_SURFEX/exe/PREP$XYZ ./prep.exe
      ln -sf $SRC_SURFEX/exe/OFFLINE$XYZ ./offline.exe
    else
      if [ "$BASE_SFX" != "" ]; then
        export SRC_SURFEX=""
        source $BASE_SFX/conf/profile_surfex-LXgfortran-SFX-V7-3-0-NOMPI-DEBUG
        [ -d $SRC_SURFEX/MY_RUN/ECOCLIMAP ] && ln -sf $SRC_SURFEX/MY_RUN/ECOCLIMAP/*.bin .
        if [ "$copy" -eq "0" ]; then
          ln -sf $SRC_SURFEX/exe/PGD$XYZ ./pgd.exe
          ln -sf $SRC_SURFEX/exe/PREP$XYZ ./prep.exe
          ln -sf $SRC_SURFEX/exe/OFFLINE$XYZ ./offline.exe
        else
          cp $SRC_SURFEX/exe/PGD$XYZ ./pgd.exe
          cp $SRC_SURFEX/exe/PREP$XYZ ./prep.exe
          cp $SRC_SURFEX/exe/OFFLINE$XYZ ./offline.exe
        fi
      fi
    fi

    # Make links to physiography data
    if [ "$CLIM_PGD_DATA" != "" ]; then
      for f in `ls -1 $CLIM_PGD_DATA/*`; do
        ln -sf $CLIM_PGD_DATA/* . > /dev/null 2>&1
      done
    fi
  fi
  echo "==== Forcing created for $startDTG -> $endDTG ===="
fi
