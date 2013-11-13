#!/bin/ksh
#
#   Job to archive the land surface model driven simulations (FC)
#
#  Author: original: G. Balsamo (ECMWF) April 2011
#     modified by:
#
# script to convert OSM netcdf files into GRIB format, merge with a GRIB template
# and then archive prognostic variables on MARS

if [ $ARCH == 'ibm_power6' ];then
  module load netcdf
  module load cdo
  module load nco
else
  use netcdf
  use cdo 
  export PATH="$PATH:/home/rd/need/bin/nco/bin/"
  export LD_LIBRARY_PATH="$LD_LIBRARY_PATH:/home/rd/need/bin/nco/lib/"
fi

#deactivate for saving MARS archive
if [[ $LARCHFC == "false" ]] ; then
 exit 0
else

set -exv
##=================================================
## 1. default
OFREQ=${FREQ_PP_OSM}                             # output frequency hours
SFREQ=${FREQ_MARS}                               # storage frequency houres
expver=${INIEXPVER}                              # EXPVER from which extracting templates
class=${INICLASSVER}                             # CLASS from which extracting templates
datelabel=%YMD%%FAMILY1%                         # date label to create files 
datadir=${DATA}/osm/inidata/%YMD%/%FAMILY1%      # output folder (permanent files)
rundir=${DATA}/osm/outdata/%YMD%/%FAMILY1%       # output folder (permanent files)
climdir=${DATA}/osm/inidata/fix                  # location clim init file 
infile="o_fc"
##=================================================
if [[ $LERA == "true" ]] ; then
  yyyymmdd=%YMD%%FAMILY1%01
  pastcycle=`newdate -D ${yyyymmdd} -27 | cut -c1-6`01
  pastcyclemm=`newdate -D ${yyyymmdd} -27 | cut -c5-6`
  pastcycleyyyy=`newdate -D ${yyyymmdd} -27 | cut -c1-4`
  futurecycle=`newdate -D ${yyyymmdd} +33 | cut -c1-6`01
  lastday=`newdate -D ${futurecycle} -1`
  ndays=$(( ${lastday} - ${yyyymmdd} +1 ))
  resdir=${DATA}/osm/outdata/${pastcycleyyyy}/${pastcyclemm} #location of restart file
  climdir=${DATA}/osm/inidata/fix                # location clim init file 
else
  yyyymmdd=`echo %YMD%%FAMILY1% | cut -c1-8`
  pastcycle=`newdate -D ${yyyymmdd} -1`
  pastcyclehh=`echo %YMD%%FAMILY1% | cut -c9-10`
  pastcycledd=`newdate -D ${yyyymmdd} -1 | cut -c1-8`
  futurecycle=`newdate -D ${yyyymmdd} +1 | cut -c1-8`
  lastday=$yyyymmdd
  ndays=1
  resdir=${DATA}/osm/outdata/${pastcycledd}/${pastcyclehh} #location of restart file
  climdir=${DATA}/osm/inidata/fix                # location clim init file 
fi
ddate=${yyyymmdd}/to/${lastday}
ncstepADD=$(( $SFREQ / $OFREQ ))
##=================================================

set -A indicatorOfParameter  167     243     168    
set -A Table                 128     128     128  
set -A Netcdf_var            T2m     Albedo  RH2m
set -A Netcdf_fil            o_sus  o_sus    o_sus 
set -A nlev                  1       1        1     
set -A dfactor               1       1       1      
set -A minvalue              200     0       0    
set -A maxvalue              350     1      100    
set -A zmiss                1e10   1e10    1e10    

nparam=${#maxvalue[*]}


if [ $SFREQ -ne $OFREQ ];then
  echo "SFREQ should be equal to OFREQ : $SFREQ -lt $OFREQ" 
  echo " ERROR"
  exit -1
fi

case $SFREQ in
  1) sstep="1/2/3/4/5/6/7/8/9/10/11/12/13/14/15/16/17/18/19/20/21/22/23/24"
     s3tep="3/6/9/12/15/18/21/24"
     sstep1="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24";;
  3)  sstep="3/6/9/12/15/18/21/24";sstep1="3 6 9 12 15 18 21 24";;
  6)  sstep="6/12/18/24";sstep1="6 12 18 24";;
  24) sstep="24";sstep1="24";;
  \?) echo "bad storage frequency --> $SFREQ <--  exit"
      echo "Allowed values: 3 or 24"
      exit 1;;
esac
ncstepADD=1

CWD=`pwd`
TMP=$TMPDIR/nc2grib_fc_$datelabel
if [ -d $TMP ] ; then rm -rf $TMP ; fi
mkdir -p $TMP
cd $TMP

ip=1
pparam="${indicatorOfParameter[0]}.${Table[$ip]}"
while [ $ip -le $(( $nparam -1 )) ]; # loop on parameters
do
  pparam=${pparam}/${indicatorOfParameter[$ip]}.${Table[$ip]}
  ip=$(( $ip +1 ))
done
echo $pparam

#-----------
dateloop=${yyyymmdd}
while [ $dateloop -le $lastday ]; do # loop on days
for stp in $sstep1 ; do # loop on hours #
  $MARS_CMD <<EOF
   READ,
    SOURCE     = "${rundir}/${infile}.grb",
    expver     = %EXPVER%, class=rd,type=fc,levtype=sfc,repres=gg,
    param      = ${pparam}, 
    date       = ${dateloop},
    time  = 0, step = ${sstep},
    target     = "${infile}_${datelabel}_${stp}.grb"
EOF
  $MARS_CMD <<EOF
   ARCHIVE,
    SOURCE     = "${infile}_${datelabel}_${stp}.grb",
    expver     = %EXPVER%, class=rd,type=fc,levtype=sfc,repres=gg,
    param      = ${pparam},    
    date       = ${dateloop},
    time  = 0, step = ${sstep},
    disp       = old, pass       = "rdxxxx"
EOF
done
dateloop=`newdate -D ${dateloop} +1` 
done
#------------

fi
