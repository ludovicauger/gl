#!/bin/bash

system=env/pc4384.env

export EXP=EKF_2P_DIF
export ANASURF=EKF
export NPATCH=2
export CISBA=ISBA-DIF
export CSNOW=3-L

INPUT_ROOT=/home/trygveasp/scratch/surfex/input/
ARCHIVE_ROOT=/home/trygveasp/scratch/surfex/$EXP/archive
#export INFILE=/home/trygveasp/scratch/surfex/input/ICMSHFULL+0000.sfx
#export HOST_MODEL="aro"
export CSURF_FILETYPE="NC"
export INFILE=/home/trygveasp/scratch/surfex/input/fc20181120_00+006
export HOST_MODEL="ifs"
CLIMDIR=/home/trygveasp/scratch/surfex/$EXP/climate/
export LSET_FORC_ZS=".TRUE."

DTG_START=2018112003
DTG_END=2018112006
export FCINT=3
do_pgd=1
do_prep=1

export DTG=$DTG_START
while [ $DTG -le $DTG_END ]; do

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

  if [ "$do_pgd" -eq "1" -a "$DTG" == "$DTG_START" ]; then
    ./main.sh $system pgd || exit 1
  fi
  if [ "$do_prep" -eq "1" -a "$DTG" == "$DTG_START" ]; then
    ./main.sh $system prep || exit 1
   fi

  # Prepare atmospheric data for this cycle
  mkdir -p $ARCHIVE
  ln -sf $INPUT_ROOT/archive/$YYYY/$MM/$DD/$HH/fc$DTG+0* $ARCHIVE/.

  # First guess
  dtgtmp=$DTG
  dtgtmp=`echo $dtgtmp | cut -c1-4`"-"`echo $dtgtmp | cut -c5-6`"-"`echo $dtgtmp | cut -c7-8`" "`echo $dtgtmp | cut -c9-10`":00"
  DTG_FG=`date -u --date "$dtgtmp $FCINT hours ago" +%Y%m%d%H`
  YYYY_FG=`echo $DTG_FG | cut -c1-4`
  MM_FG=`echo $DTG_FG | cut -c5-6`
  DD_FG=`echo $DTG_FG | cut -c7-8`
  HH_FG=`echo $DTG_FG | cut -c9-10`

  # Boundaries
  BDINC=$FCINT
  [ $HH == 00 -o $HH == 06 -o $HH == 12 -o $HH == 18 ] && BDINC=6
  dtgtmp=$DTG
  dtgtmp=`echo $dtgtmp | cut -c1-4`"-"`echo $dtgtmp | cut -c5-6`"-"`echo $dtgtmp | cut -c7-8`" "`echo $dtgtmp | cut -c9-10`":00"
  DTG_BD=`date -u --date "$dtgtmp $BDINC hours ago" +%Y%m%d%H`
  YYYY_BD=`echo $DTG_BD | cut -c1-4`
  MM_BD=`echo $DTG_BD | cut -c5-6`
  DD_BD=`echo $DTG_BD | cut -c7-8`
  HH_BD=`echo $DTG_BD | cut -c9-10`

  if [ "$DTG" -gt "$DTG_START" ]; then

    ./main.sh $system forc || exit  1
    ./main.sh $system ref || exit 1
    ./main.sh $system pert || exit 1

    mkdir -p $CLIMDIR
    ln -sf $INPUT_ROOT/Const.Clim.sfx.grib $CLIMDIR/.

    ./main.sh $system fg || exit 1
    ./main.sh $system gridpp || exit 1

    ln -sf $INPUT_ROOT/m$MM.grib $CLIMDIR/m$MM.grib
    ARCHIVE=$ARCHIVE_ROOT/$YYYY/$MM/$DD/$HH/
    mkdir -p $ARCHIVE
    ln -sf $INPUT_ROOT/ECMWF_SST_SIC.grib $ARCHIVE/ECMWF_SST_SIC.grib

    # UA grib file needed for OI
    export UA_FG=$ARCHIVE_ROOT/${YYYY_FG}/${MM_FG}/${DD_FG}/${HH_FG}/fc${DTG_FG}+00${FCINT}grib_fp
    # Boundary grib file needed for SST
    export BDFILE=$INPUT_ROOT/fc${YYYY_BD}${MM_BD}${DD_BD}_${HH_BD}+00$BDINC
    ./main.sh $system ana || exit 1
  fi

  # Increase DTG
  dtgtmp=$DTG
  dtgtmp=`echo $dtgtmp | cut -c1-4`"-"`echo $dtgtmp | cut -c5-6`"-"`echo $dtgtmp | cut -c7-8`" "`echo $dtgtmp | cut -c9-10`":00"
  DTG=`date -u --date "$dtgtmp $FCINT hours" +%Y%m%d%H`
done
