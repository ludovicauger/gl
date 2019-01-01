#!/bin/bash


if [ "$#" -ne 2 ]; then
  echo "Usage: $0 system-file task"
  exit 1
else
  # Make sure EXP and DTG is set
  [ "$EXP" == "" ] && echo "EXP not set" && exit 1
  [ "$DTG" == "" ] && echo "DTG not set" && exit 1

  system=$1
[ ! -f $system ] && echo "System file $system not found!" && exit 1
  source  $system  || exit 1
  task=$2

  case $task in
    pgd)
      do="PGD"
    ;;
    prep)
      do="PREP"
    ;;
    forc)
      do="FORC"
    ;;
    ref)
      do="REF"
    ;;
    pert)
      do="PERT"
    ;;
    ana)
      do="ANA"
    ;;
    fg)
      do="FG"
    ;;
    gridpp)
      do="GridPP"
    ;;
  esac
fi



### USER SETTINGS ###

export FCINT=${FCINT:-3}

# DOMAIN
SUBDOMAIN=${SUBDOMAIN:-"yes"}
export DOMAIN="NoName"

export GSIZE=${GSIZE:-2500}
export NLON=${NLON:-50}
export NLAT=${NLAT:-50}

# PROJECTION
export LONC=${LONC:-10}
export LATC=${LATC:-60}
export LON0=${LON0:-10}
export LAT0=${LAT0:-60}
export EZON=${EZON:-0}
export NDLUXG=$NLON
export NDGUXG=$NLAT

pi=`echo "4*a(1)" | bc -l`
rad=`echo "$LATC*($pi/180)" | bc -l`
export SINLAT0=`echo "s($rad)" | bc -l`

source functions.ksh

export CSURF_FILETYPE=${CSURF_FILETYPE:-"NC"}
export CTIMESERIES_FILETYPE=${CTIMESERIES_FILETYPE:-"NC"}
fmt=`echo "$CSURF_FILETYPE" | awk '{print tolower($0)}'`

export CFILE_FORMAT_FG=${CFILE_FORMAT_FG:-ASCII}
export CFILE_FORMAT_LSM=${CFILE_FORMAT_LSM:-ASCII}
export CFILE_FORMAT_OBS=${CFILE_FORMAT_OBS:-ASCII}
export CFILE_FORMAT_CLIM=${CFILE_FORMAT_CLIM:-ASCII}
export CFILE_FORMAT_SST=${CFILE_FORMAT_SST:-ASCII}

export SOIL_TEXTURE_VERSION=${SOIL_TEXTURE_VERSION:-FAO}
export ANASURF=${ANASURF:-"EKF"}
export NPATCH=${NPATCH:-2}
export LISBA_CANOPY=${LISBA_CANOPY:-".FALSE."}
export CISBA=${CISBA:-"3-L"}
export SURFEX_LAKES=${SURFEX_LAKES:-"WATFLX"}
export ECOCLIMAP_VERSION=${ECOCLIMAP_VERSION:-"2.5_plus"}
export LDB_VERSION=${LDB_VERSION:-"3.0"}
export TOPO_SOURCE=${TOPO_SOURCE:-gmted2010}
export GRID_TYPE=${GRID_TYPE:-LINEAR}
export CSNOW=${CSNOW:-D95}
export CROUGH=${CROUGH:-NONE}
export H_TREE_FILE${H_TREE_FILE:-""}
export NNCV=${NNCV:-"1,1,1,1"}
export NNCO=${NNCO:-"1,1,0,0,1"}
export SURFEX_INPUT_FORMAT=${SURFEX_INPUT_FORMAT:-"FA"}
export HOST_MODEL=${HOST_MODEL:-"aro"}
export LSET_FORC_ZS=${LSET_FORC_ZS:-".FALSE."}
NETATMO_OBS_T2M=${NETATMO_OBS_T2M:-0}
NETATMO_OBS_RH2M=${NETATMO_OBS_RH2M:-0}

# Fixed values
export DYNAMICS=nh
export SURFACE=surfex
export SURFEX_LSELECT=yes
export PHYSICS=arome
export SIMULATION_TYPE=research
export JB_INTERPOL=no
export ANAATMO=none
export MKDIR="mkdir -p"
export MAKEUP=yes
export RUNNING_MODE="research"
export FORGIVE_ME=0
export TSTEP=60
export SURFEX_PREP="yes"
export HOST_SURFEX="yes"

# Sanity checks
[ "$HM_LIB" == "" ] && echo "Needed variable HM_LIB missing!" && exit 1
[ "$HM_DATA" == "" ] && echo "Needed variable HM_DATA missing!" && exit 1
[ "$HM_CLDATA" == "" ] && echo "Needed variable HM_CLDATA missing!" && exit 1
[ "$E923_DATA_PATH" == "" ] && echo "Needed variable E923_DATA_PATH missing!" && exit 1
[ "$PGD_DATA_PATH" == "" ] && echo "Needed variable PGD_DATA_PATH missing!" && exit 1
[ "$GMTED2010_DATA_PATH" == "" ] && echo "Needed variable GMTED2010_DATA_PATH missing!" && exit 1
[ "$GMTED2010_INPUT_PATH" == "" ] && echo "Needed variable GMTED2010_INPUT_PATH missing!" && exit 1
[ "$ECCODES_DEFINITION_PATH" == "" -a "$GRIB_DEFINITION_PATH" == "" ] && echo "Needed variable ECCODES_DEFINITION_PATH missing!" && exit 1
[ "$ORIGINAL_ECCODES_TABLES" == "" ] && echo "Needed variable ORIGINAL_ECCODES_TABLES missing!" && exit 1
[ "$OBDIR" == "" ] && echo "Needed variable OBDIR missing!" && exit 1
[ "$TITANPATH" == "" ] && echo "Needed variable TITANPATH missing!" && exit 1
[ "$INPUT_CLIMDIR" == "" ] &&  echo "Needed variable INPUT_CLIMDIR missing!" && exit 1
[ "$BDDIR" == "" -a "$HOST_MODEL" == "aro" ] && echo "Needed variable BDDIR missing!" && exit 1
[ "$ECCODES_DEFINITION_PATH" == "" -a "$GRIB_DEFINITION_PATH" == "" ] && echo "Needed variable GRIB_DEFINITION_PATH  missing!" && exit 1
[ "$ECCODES_DEFINITION_PATH" != "" ] && unset GRIB_DEFINITION_PATH 

mkdir -p $HM_DATA

type functions.ksh || exit 1
source functions.ksh
YY=$( mandtg -year  $DTG )
MM=$( mandtg -month $DTG )
DD=$( mandtg -day   $DTG )

export YMD=$YY$MM$DD
export HH=$( mandtg -hour  $DTG )
yy=`echo $YY | cut -c3-4`

export ARCHIVE_ROOT=$HM_DATA/archive
export ARCHIVE=$( ArchDir $ARCHIVE_ROOT $YY $MM $DD $HH )

[ "$XYZ" == "" ] && echo "Source surfex config!" && exit 1
[ "$SRC_SURFEX" == "" ] && echo "Source surfex config!" && exit 1
export BINDIR=$SRC_SURFEX/exe
tools="PGD PREP OFFLINE SODA"
[ "$XYZ" == "" ] && echo "Source surfex config!" && exit 1
for t in $tools; do
  ln -sf ${t}${XYZ} $BINDIR/$t
done
ln -sf OFFLINE${XYZ} $BINDIR/SURFEX

set -x
export WRK=$HM_DATA/${YY}${MM}${DD}_${HH}
export CLIMDIR=$HM_DATA/climate
mkdir -p $WRK
mkdir -p $ARCHIVE
mkdir -p $CLIMDIR

export OMP_NUM_THREADS=1
############ PGD STEP ##########################

if [ "$do" == "PGD" ]; then

  ln -sf $HM_LIB/util/offline/MY_RUN/ECOCLIMAP/* $HM_DATA/climate/.
  ln -sf $INPUT_CLIMDIR/${TOPO_SOURCE}* $HM_DATA/climate/.
  
  Prepare_pgd $NDLUXG $NDGUXG $GSIZE $CLIMDIR || exit 1

  ln -sf $INPUT_CLIMDIR/Const.Clim.sfx.grib $CLIMDIR/.


################################################

############ PREP STEP #########################

elif [ "$do" == "PREP" ]; then

  [ "$INFILE" == "" ] && echo "INFILE for PREP $INFILE is missing!" && exit 1
  if [ ! -f $WRK/PREP.$fmt ]; then
    Prep_ini_surfex $INFILE $WRK/PREP.$fmt || exit 1
  else
    echo "PREP file $WRK/PREP.$fmt exists"
  fi
  mv $WRK/PREP.$fmt  $ARCHIVE/PREP.$fmt
  ln -sf $ARCHIVE/PREP.$fmt $ARCHIVE/ICMSHHARM+0000.sfx


################################################


########### #FORCING STEP ######################
elif [ "$do" == "FORC" ]; then

  area=
  if [ "$SUBDOMAIN" == "yes" ]; then
    two=2
    x=$(( GSIZE* (NLON + 1) ))
    x0=$(( x / two ))
    y=$(( GSIZE * (NLAT + 1) ))
    y0=$(( y / two ))

    cat > $WRK/area.yml << EOF
domain:
  proj4: +proj=lcc +lat_0=$LATC +lon_0=$LONC +lat_1=$LATC +lat_2=$LATC +no_defs +R=6.371e+06"
  x: -$x0,$GSIZE,$NLON
  y: -$y0,$GSIZE,$NLAT
  degrees: False
EOF
    area="$WRK/area.yml"
  fi
  OFFLINE_SURFEX_forcing $FCINT $FCINT $area || exit 1


################################################


############ OFFLINE REF #######################
elif [ "$do" == "REF" ]; then
  EKF_SURFEX_ref  || exit 1

################################################

############ OFFLINE PERTURBATIONS #############

elif [ "$do" == "PERT" ]; then

  CVS=${NNCV//,/ }                               
                                               
  EKF_NPERT=0                                    
                                               
  for i in ${NNCV//,/ }; do                      
    EKF_NPERT=$(( EKF_NPERT + $i ))            
  done                                           
                                                
  echo $EKF_NPERT                                
                                               
  EKF_PERT=1                                     
  while [ $EKF_PERT -le $EKF_NPERT ]; do         
    echo $EKF_PERT "/" $EKF_NPERT                
    EKF_SURFEX_perturbed $EKF_PERT $EKF_NPERT || exit 1
    EKF_PERT=$(( EKF_PERT + 1 ))                 
  done
                                          
                                               
################################################

elif [ "$do" == "FG" ]; then
  [ "$SUBDOMAIN" == "yes" ] && subdomain=$CLIMDIR/PGD.$fmt
  FirstGuess4gridpp $subdomain || exit 1
  cp $WRK/raw.nc $ARCHIVE/raw.nc || exit 1


elif [ "$do" == "GridPP" ]; then
  subdomain=
  [ "$SUBDOMAIN" == "yes" ] && subdomain=$CLIMDIR/PGD.$fmt
  if [ "$HH" == "06" ]; then
    observations="sd t2m rh2m"
  else
    observations="t2m rh2m"
  fi
  for obs in $observations; do
    bufr2titan $obs $subdomain || exit 1
    NETATMO_OBS=0
    if [ "$obs" == "t2m"  -a "$NETATMO_OBS_T2M" -eq 1 ]; then
      netatmo2titan $obs $subdomain || exit 1
      NETATMO_OBS=1
    elif [ "$obs" == "rh2m" -a "$NETATMO_OBS_RH2M" -eq 1 ]; then 
      netatmo2titan $obs $subdomain || exit 1
      NETATMO_OBS=1
    else
      echo "No netatmo observations used for $obs"
    fi
    TITAN $obs 1 $NETATMO_OBS || exit 1

    gridPP $obs || exit 1
    set -x
    ncdiff -O $ARCHIVE/an_${obs}.nc $ARCHIVE/raw.nc $ARCHIVE/diff_${obs}.nc
    set +x
  done

############# SODA #############################
elif [ "$do" == "ANA" ]; then

  subdomain=
  [ "$SUBDOMAIN" == "yes" ] && subdomain="--sdf $CLIMDIR/PGD.$fmt"

  # SST
  if [ "$CFILE_FORMAT_SST" == "ASCII" ]; then
    [ ! -f $ARCHIVE/ECMWF_SST_SIC.grib ] && echo "WARNING: grib file for SST not found"
  elif [ "$CFILE_FORMAT_SST" == "FA" ]; then
    [ ! -f $ARCHIVE/ECMWF_SST_SIC ] && echo "WARNING: FA file for SST not found"
  fi

  # Always do LSM. Needed for extrapolations
  cd $CLIMDIR || exit 1
  if [ "$CFILE_FORMAT_LSM" == "ASCII" -a ! -f LSM.DAT ]; then
    grib2soda.py $CLIMDIR/m$MM.grib --type lsm $subdomain --format ascii || exit 1
  fi

  if [ "$ANASURF" == "OI" ]; then
    cd $CLIMDIR || exit 1
    if [ "$CFILE_FORMAT_CLIM" == "ASCII" -a ! -f CLIMATE$MM.DAT ]; then
      grib2soda.py $CLIMDIR/m$MM.grib --type clim $subdomain --format ascii || exit 1
      mv CLIMATE.DAT CLIMATE$MM.DAT
    fi
    [ "$UA_FG" == "" ] && echo "You need a upper air first guess for OI. Set UA_FG!" && exit 1
    ln -sf $UA_FG $WRK/first_guess_grib
  fi

  ln -sf $ARCHIVE/PREP_EKF_PERT0.$fmt $WRK/first_guess_sfx
  Soda $subdomain || exit 1

  if [ "$fmt" == "nc" ]; then
    set -x
    ncdiff -O $ARCHIVE/ICMSHANAL+0000.sfx $ARCHIVE/PREP_EKF_PERT0.nc $ARCHIVE/an_inc.nc
    set +x
  fi
###############################################
else
  echo "Option not defined!"
  exit 1
fi
