#!/bin/ksh
#
#   Job to retrieve archived near-surface meteorological forcing
#
#  Author: original: G. Balsamo and A. Beljaars (ECMWF) September 2006 (ERA-40)
#           G. Balsamo and N. Wedi (ECMWF)  July 2011 SMS porting
#           N. Wedi and G. Balsamo (ECMWF) July 2011 SCIN/MARS Interpolation
#
#  The near-surface meteorological forcing at 3-hourly frequency
#  from re-analysis (e.g. ERA-Interim) or operational model (e.g OD Exp 1)
#  are extracted and interpolated onto target resolution 
#
# set -e
#
# Setup for extraction
#-----------------
#  Set up default values 
# Script to perform monthly run
set -xe 

if [ $ARCH == 'ibm_power6' ];then
  module load netcdf
  module load cdo
else
  use netcdf
  use cdo 
fi

##=================================================
## default
resol=${RESOL}                                            # resolution of output fields (gaussian reduced)
iniresol=${FCRESOL}                                      # resolution of the input fields (gaussian reduced)
datelabel=%YMD%%FAMILY1%                                  # date label to create files
datadir=${DATA}/osm/inidata/%YMD%/%FAMILY1%               # output folder (permanent files)
climdir=${DATA}/osm/inidata/fix                           # location clim init file 
grib_loc="/fws1/lb/user/need/ERAI_SFC/GRIB/"              # location of ERA-Interim pre-extracted forcing files
out_dir=$datadir                                          # location to copy output files 
class=$FCCLASSVER                                        # CLASS from which extracting templates
expver=$FCEXPVER                                         # EXPVER from which extracting templates
version=$LSMVER                                           # land surface model version
forcinglev=$FCML                                          # forcing level for extraction
#INTERPOLATION=MARS                                        # interpolation method (SCIN or MARS)
if [[ "${XDATA_CLIM}" == "climate" ]] ; then
  xdata_dir=/home/rd/rdx/data/37r2/climate                # ancillary repository
fi
if [[ "${XDATA_CLIM}" == "climate_new" ]] ; then
   xdata_dir=/home/rd/rdx/data/37r2/$CLIMVERSION          # ancillary repository
fi
#exp_name="GLOBAL_LAND"                                   # experiment name 
exp_name=$AREATEST                                        # experiment name 


  case $exp_name in
  GLOBAL_LANDWATER) 
    LLAND=.TRUE.
    LLAKE=.TRUE.
    LOCEAN=.FALSE.
    RLATMIN=-95
    RLATMAX=95
    RLONMIN=0
    RLONMAX=365
   ;;
   GLOBAL_LAND) 
    LLAND=.TRUE.
    LLAKE=.FALSE.
    LOCEAN=.FALSE.
    RLATMIN=-95
    RLATMAX=95
    RLONMIN=0
    RLONMAX=365
   ;;
   EU)
    LLAND=.TRUE.
    LLAKE=.TRUE.
    LOCEAN=.FALSE.
    RLATMIN=35
    RLATMAX=75
    RLONMIN=350
    RLONMAX=40
   ;;
   SCA)
    LLAND=.TRUE.
    LLAKE=.TRUE.
    LOCEAN=.FALSE.
    RLATMIN=53
    RLATMAX=62
    RLONMIN=3
    RLONMAX=21
   ;;
   CONUS) 
    LLAND=.TRUE.
    LLAKE=.TRUE.
    LOCEAN=.FALSE.
    RLATMIN=30.58
    RLATMAX=50.58
    RLONMIN=235.42
    RLONMAX=284.42
   ;;
   IHOP2002)
    LLAND=.TRUE.
    LLAKE=.TRUE.
    LOCEAN=.FALSE.
    RLATMIN=32
    RLATMAX=42
    RLONMIN=255.
    RLONMAX=270.
   ;;
      PILDAS)
    LLAND=.TRUE.
    LLAKE=.FALSE.
    LOCEAN=.FALSE.
    RLATMIN=34.50
    RLATMAX=37.00
    RLONMIN=260.00
    RLONMAX=265.50
   ;;
   NIGER)
    LLAND=.TRUE.
    LLAKE=.FALSE.
    LOCEAN=.FALSE.
    RLATMIN=12.85
    RLATMAX=14.15
    RLONMIN=1.55
    RLONMAX=3.55
   ;;
   BENIN_OUEME)
    LLAND=.TRUE.
    LLAKE=.FALSE.
    LOCEAN=.FALSE.
    RLATMIN=8.95
    RLATMAX=10.20
    RLONMIN=1.45
    RLONMAX=2.85
   ;;
   MALI)
    LLAND=.TRUE.
    LLAKE=.FALSE.
    LOCEAN=.FALSE.
    RLATMIN=15.00
    RLATMAX=15.70
    RLONMIN=358.10
    RLONMAX=358.80
   ;;
   BENIN_DONGA)
    LLAND=.TRUE.
    LLAKE=.FALSE.
    LOCEAN=.FALSE.
    RLATMIN=9.65
    RLATMAX=9.91
    RLONMIN=358.03
    RLONMAX=358.44
   ;;   
  \?) 
   echo "Unknown exp_name $exp_name in create_init_clim !"
   exit -1 
   ;;
esac
#PILDAS          lat 34.5 , 37.0 ; lon 260.0 , 265.5 ; 44x20 (0.125)

#ALMIP2:
#NIGER           lat 12.85 , 14.15 ; lon  1.55 , 3.55 ; 32x26 (0.05)
#BENIN_OUEME     lat  8.95 , 10.20 ; lon  1.45 , 2.85 ; 32x26 (0.05)
#MALI            lat 15.00 , 15.70 ; lon -1.90 ,-1.20 ; 14x14 (0.05)
#BENIN_DONGA     lat  9.65 ,  9.91 ; lon -1.56 ,-1.97 ; 32x26 (0.01) 


## check and create DATADIR
if [ -d $datadir ] ; then rm -rf $datadir ; fi
mkdir -p $datadir
#go to DATA dir
cd $datadir



##=====================================
## get grib files
if [[ $LERA == "true" ]] ; then
  if [[ -f $grib_loc/FORCING_${class}${datelabel}.tar.gz ]] ; then
    cp $grib_loc/FORCING_${class}${datelabel}.tar.gz forcing.tar.gz
    gunzip forcing.tar.gz
    tar -xvf forcing.tar
    rm -f forcing.tar
  else
    if [[ $INTERPOLATION == MARS ]] ; then
      extract_forcing.ksh -e "${datelabel}00" -c "${class}" -i "1" -r "${iniresol}" -o "${resol}" -d "." -l "60" 
    fi
    if [[ $INTERPOLATION == SCIN ]] ; then
      extract_forcing.ksh -e "${datelabel}00" -c "${class}" -i "1" -r "${iniresol}" -o "${iniresol}" -d "." -l "60" 
    fi 
  fi
else
  if [[ $INTERPOLATION == MARS ]] ; then
    #Extract from MARS at resol (ask MARS to interpolate on target resolution)
    extract_forcing.ksh -e "${datelabel}" -c "${class}" -i "1" -r "${iniresol}" -o "${resol}" -d "." -l "${forcinglev}"
  fi
  if [[ $INTERPOLATION == SCIN ]] ; then
    #Extract from MARS at iniresol (no MARS interpolation
    extract_forcing.ksh -e "${datelabel}" -c "${class}" -i "1" -r "${iniresol}" -o "${iniresol}" -d "." -l "${forcinglev}"

    #SCIN interpolation to output resolution

    case $resol in
    95) ogrid=48;;
    159) ogrid=80;;
    255) ogrid=128;;
    319) ogrid=160;;
    399) ogrid=200;;
    511) ogrid=256;;
    639) ogrid=320;;
    799) ogrid=400;;
    1023) ogrid=512;;
    1279) ogrid=640;;
    2047) ogrid=1024;;
    3999) ogrid=2000;;
    1) ogrid=0.0083333/0.0083333;;
    esac
  
    export SCIN_LSM=/fws1/lb/user/nag/lsm/
    export SCIN_DEBUG=1
    export SCIN_NEW_AREA_FIX=1
    export SCIN_DISABLE_LSM=1
    unset SCIN_DISABLE_LSM

#    if [[ "$exp_name" == "SCA" ]] ; then 
#      for name in Wind_E Wind_N Tair Qair PSurf SWdown LWdown Rainf Snowf ; do
#    /fws1/lb/user/nag/bin/scin -i ${name}_${class}${datelabel}.grb -o scin_out.grb -q 24 -m nearest -v predefined -y -g $ogrid
#       /fws1/lb/user/nag/bin/scin -i ${name}_${class}${datelabel}.grb -o scin_out.grb -o scin_out.grb -m nearest -l $ogrid -a $RLATMAX/$RLONMIN/$RLATMIN/$RLONMAX
# /fws1/lb/user/nag/bin/scin -i ${name}_${class}${datelabel}.grb -o scin_out.grb -o scin_out.grb -m nearest -l $ogrid -n 43200/21600
#       grib_set -s editionNumber=1 scin_out.grb ${name}_${class}${datelabel}.grb
#      done 
    for name in Wind_E Wind_N Tair Qair PSurf SWdown LWdown Rainf Snowf ; do
       /fws1/lb/user/nag/bin/scin -i ${name}_${class}${datelabel}.grb \
                                  -o scin_out.grb -q 24 -m nearest -v predefined -y -g $ogrid
       grib_set -s editionNumber=1 scin_out.grb ${name}_${class}${datelabel}.grb
    done
  fi
fi

if [[ $version == "GPCPCHTESSEL" || $version == "GPCPCATESSEL" ]] ;then # get GPCP corrected precipitation 
  rm -f Rainf_${class}${datelabel}.grb
  rm -f Snowf_${class}${datelabel}.grb
  cp $grib_loc/FORCING_${class}GPCP${datelabel}.tar.gz forcing.tar.gz
  gunzip forcing.tar.gz
  tar -xvf forcing.tar
  mv Rainf_${class}GPCP${datelabel}.grb Rainf_${class}${datelabel}.grb
  mv Snowf_${class}GPCP${datelabel}.grb Snowf_${class}${datelabel}.grb
  rm -f forcing.tar
fi 

##========================================
## create netcdf files 
function create_cdl {

var=$1
long_name=$2
units=$3
ddate=$4

yyyy=`echo $ddate | cut -c1-4`
mm=`echo $ddate | cut -c5-6`
dd=`echo $ddate | cut -c7-8`

grib_copy -w shortName=lsm ${xdata_dir}/${resol}l_2/lsmoro lsm_T$resol.grib
npoints_tot=`grib_ls -x -p numberOfValues lsm_T$resol.grib | head -n3 | tail -n1`

cat > ${var}_$ddate.cdl << EOF

netcdf ${var}_$ddate {
dimensions:
	x=    $npoints_tot ; // only to avoid erro when reading in HTESSEL driver 
        tstep = UNLIMITED ; 
        land  = $npoints;
variables:
	int    land(land);
                land:long_name ="grid points ";
                land:units="-";
        float  lat(land) ;
                lat:long_name = "latitude" ;
                lat:units = "degrees_north" ;
        float  lon(land) ;
                lon:long_name = "longidude" ;
                lon:units = "degrees_east" ;
        int    timestp(tstep) ;
                timestp:units = "timesteps since $yyyy-$mm-$dd 00:00:00" ;
                timestp:title = "Time steps" ;
                timestp:tstep_sec = 10800.f ;
                timestp:long_name = "Time step axis" ;
                timestp:time_origin = " $yyyy-$mm-$dd 00:00:00" ;
        double time(tstep) ;
                time:long_name = "time " ;
                time:units = "seconds since $yyyy-$mm-$dd 00:00:00" ;
        float ${var}(tstep,land) ;
                ${var}:long_name = "${long_name}" ;
                ${var}:units = "${units}" ;

// global attributes:
                :SOURCE = "ECMWF" ;
                :GRID_POINTS = "gaussian grid " ;
                :CONVERTED = " from grib files with grib_api"; 
}
EOF


rm -f ${var}_$ddate.nc
ncgen -b ${var}_$ddate.cdl
rm ${var}_$ddate.cdl
}


##=================================================
## create empty nc forcing files 
npoints=`ncdump -h $climdir/surfclim.nc | grep "x = " | awk '{print $3}' `
create_cdl 'Wind_E' 'Wind speed u' 'u m/s' $datelabel
create_cdl 'Wind_N' 'Wind speed v' 'u m/s' $datelabel
create_cdl 'Tair' 'Temperature' 'K' $datelabel
create_cdl 'Qair' 'Specific humidity' 'kg/kg' $datelabel
create_cdl 'PSurf' 'Pressure' 'Pa' $datelabel
create_cdl 'SWdown' 'Downward shortwave radiation' 'W/m2' $datelabel
create_cdl 'LWdown' 'Downward longwave radiation' 'W/m2' $datelabel
create_cdl 'Rainf' 'Rainfall rate (convective + stratiform)' 'kg/m2s' $datelabel
create_cdl 'Snowf' 'Snowfall (convective + stratiform)' 'kg/m2s' $datelabel

##=================================================
## --- 3 --- convert grib to netcdf ! 
##===================================

vars="Wind_E Wind_N Tair Qair PSurf SWdown LWdown Rainf Snowf" 
for var in $vars 
do
  echo $var 
  ## 3.2 create input namelist 
cat > input.nam <<EOF
&INPUT
  GRIB_FILE='${var}_${class}${datelabel}.grb'
  NETCDF_FILE='${var}_${datelabel}.nc'
  VAR_NAME='${var}'
  INFO_FILE='$climdir/surfclim.nc'
  YYYYMM=$datelabel
/
EOF
  ## 3.3 run conv_forcing 
  ${BINS}/conv_forcing 
  if [ $? -ne 0 ]; then
    echo "some probelm in conv_forcing"
    exit -1
  fi 
  rm -f input.nam
  rm -f ${var}_${class}${datelabel}.grb
done 


