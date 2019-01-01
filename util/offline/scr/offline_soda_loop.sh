#!/bin/bash
  
if [ "$#" -ne "4" -a "$#" -ne "5" ]; then
  echo "Usage: $0 DTGSTART/prod DTGEND env config [NPROC]"
  exit 1
else
  DTG_START=$1
  DTG_END=$2
  system=$3
  config=$4
  if [ $# -eq 5 ]; then
    export MPPGL="mpiexec -np $5"
    export MPPEXEC="mpiexec -np $5"
  fi
  export FCINT=3
fi

if [ -f $config ]; then
  source $config || exit 1
else
  echo "You are missing a config file"
  exit 1
fi
[ "$EXP" == "" ] && echo "You must set an experiment name in your config file" && exit 1
[ "$DOMAIN" == "" ] && echo "You must set DOMAIN" && exit 1

export INPUT_DOMAIN=$DOMAIN
case $DOMAIN in
  'TEST_11')
    export INPUT_DOMAIN=$DOMAIN
    export SUBDOMAIN=no
    export NLON=39
    export NLAT=39
    export LONC=14.0
    export LATC=59.2
    export LON0=-10.0
    export LAT0=59.2
    export GSIZE=11000
    export VLEV=HIRLAM_60
  ;;
  'METCOOP25C')
    export INPUT_DOMAIN=$DOMAIN
    export SUBDOMAIN=no
    export NLON=889
    export NLAT=949
    export LONC=16.763011639
    export LATC=63.489212956
    export LON0=15.0
    export LAT0=63.0
    export GSIZE=2500
    export VLEV=65
  ;;
  'SENORWAY')
    export INPUT_DOMAIN='METCOOP25C'
    export SUBDOMAIN=yes
    export GSIZE=2500
    export NLON=50
    export NLAT=50
    export LONC=10
    export LATC=60
    export LON0=10
    export LAT0=60
    export GSIZE=2500
    export VLEV=65
  ;;
  'SVALBARD')
    export INPUT_DOMAIN='AROME_ARCTIC'
    export SUBDOMAIN=yes
    export GSIZE=2500
    export NLON=50
    export NLAT=80
    export LONC=16
    export LATC=78.2
    export LON0=16
    export LAT0=78.2
    export GSIZE=2500
    export VLEV=65
  ;;
  *)
    echo "DOMAIN not defined!"
    exit 1
  ;;
esac

if [ -f $system ]; then
  echo "Sourcing $system"
  source $system || exit 1
else
  echo "System file is misisng $system"
  exit 1
fi
[ "$INPUT_CLIMDIR" == "" ] && echo "You must set INPUT_CLIMDIR" && exit 1
[ "$UA_ARCHIVE_ROOT" == "" ] && echo "You must set UA_ARCHIVE_ROOT" && exit 1
[ "$ARCHIVE_ROOT" == "" ] && echo "You must set ARCHIVE_ROOT" && exit 1
[ "$CLIMDIR" == "" ] && echo "You must set CLIMDIR" && exit 1

export HOST_MODEL=${HOST_MODEL:-"ifs"}
[ "$INFILE" == "" ] && echo "You are running HOST_MODEL=$HOST_MODEL but has set no INFILE" && exit 1
export CSURF_FILETYPE=${CSURF_FILETYPE:-"NC"}
export LSET_FORC_ZS=${LSET_FORC_ZS:-".TRUE."}

progress=$PWD/$EXP.progress
if [ -f $progress ]; then
  if [ "$DTG_START" == "prod" ]; then
    source $progress
    echo "Found $progress. Mode is prod. Continuing run..."
    echo "DTG=$DTG"
    echo "DTGBEG=$DTGBEG"
  else
    export DTG=$DTG_START
    export DTGBEG=$DTG
    # Update progress
    echo "export DTG=$DTG" > $progress
    echo "export DTGBEG=$DTGBEG" >> $progress
  fi
else
  [ "$DTG_START" == "prod" ] && echo "You can not do a prod run without a progress file. Do a cold start first." && exit 1
  export DTG=$DTG_START
  export DTGBEG=$DTG
  # Update progress
  echo "export DTG=$DTG" > $progress
  echo "export DTGBEG=$DTGBEG" >> $progress
fi

[ "$DTG" == "" ] && echo "DTG is not set!" && exit 1
while [ $DTG -le $DTG_END ]; do
  source $progress  || exit 1
  [ "$DTG" == "$DTGBEG" ] && echo "DTG=$DTG == DTGBEG=$DTGBEG PGD and PREP will be called."
  echo
  echo "#######################################################"
  echo "                      $DTG                             "
  echo "#######################################################"
  echo 
  YYYY=`echo $DTG | cut -c1-4`
  MM=`echo $DTG | cut -c5-6`
  DD=`echo $DTG | cut -c7-8`
  HH=`echo $DTG | cut -c9-10`
  ARCHIVE=$ARCHIVE_ROOT/$YYYY/$MM/$DD/$HH/

  if [ "$DTG" == "$DTGBEG" ]; then
    ./main.sh $system pgd || exit 1
  fi
  if [ "$DTG" == "$DTGBEG" ]; then
    ./main.sh $system prep || exit 1
   fi

  # Prepare atmospheric data for this cycle
  mkdir -p $ARCHIVE
  ln -sf $UA_ARCHIVE_ROOT/$YYYY/$MM/$DD/$HH/fc$DTG+0* $ARCHIVE/.

  if [ "$DTG" -gt "$DTGBEG" ]; then

    ./main.sh $system forc || exit  1
    ./main.sh $system ref || exit 1
    # Perturbed runs only needed for EKF
    if [ "$ANA_SURF" == "EKF" ]; then
      ./main.sh $system pert || exit 1
    fi

    ./main.sh $system fg || exit 1
    ./main.sh $system gridpp || exit 1

    ln -sf $INPUT_CLIMDIR/m$MM.grib $CLIMDIR/m$MM.grib
    ARCHIVE=$ARCHIVE_ROOT/$YYYY/$MM/$DD/$HH/
    mkdir -p $ARCHIVE
    ln -sf $UA_ARCHIVE_ROOT/$YYYY/$MM/$DD/$HH/ECMWF_SST_SIC.grib $ARCHIVE/ECMWF_SST_SIC.grib

    ./main.sh $system ana || exit 1
  fi

  DTG_FG=$DTG
  # Increase DTG
  dtgtmp=$DTG
  dtgtmp=`echo $dtgtmp | cut -c1-4`"-"`echo $dtgtmp | cut -c5-6`"-"`echo $dtgtmp | cut -c7-8`" "`echo $dtgtmp | cut -c9-10`":00"
  DTG=`date -u --date "$dtgtmp $FCINT hours" +%Y%m%d%H`

  # Update progress
  echo "export DTG=$DTG" > $progress
  echo "export DTGBEG=$DTGBEG" >> $progress
  echo "export UA_FG=$ARCHIVE_ROOT/${YYYY}/${MM}/${DD}/${HH}/fc${DTG_FG}+00${FCINT}grib_fp" >> $progress

done
