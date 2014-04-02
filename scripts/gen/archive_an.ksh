#!/bin/ksh
#
#   Job to archive the land surface model driven simulations (AN)
#
#  Author: original: G. Balsamo (ECMWF) April 2011
#     modified by:
#
# script to convert OSM netcdf files into GRIB format, merge with a GRIB template
# and then archive prognostic variables on MARS 
set -x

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

set -eu
##=================================================
## 1. default
OFREQ=${FREQ_PP_OSM}                             # output frequency hours
SFREQ=${FREQ_MARS}                              # storage frequency houres
expver=${INIEXPVER}                              # EXPVER from which extracting templates
class=${INICLASSVER}                             # CLASS from which extracting templates
datelabel=%YMD%%FAMILY1%                         # date label to create files 
datadir=${DATA}/osm/inidata/%YMD%/%FAMILY1%      # output folder (permanent files)
rundir=${DATA}/osm/outdata/%YMD%/%FAMILY1%       # output folder (permanent files)
climdir=${DATA}/osm/inidata/fix                  # location clim init file 
infile="o_gg"                                    # output file for prognostic variables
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

if [[ $LARCHLAKE == "true" ]] ; then
#Include lake prognostics
 set -A indicatorOfParameter   39  40  41  42  139 170 183 236 235 238 141 33  32  8   9   10  11  12  13  14
 set -A Table                  128 128 128 128 128 128 128 128 128 128 128 128 128 228 228 228 228 228 228 228
 set -A Netcdf_var SoilMoist SoilMoist SoilMoist SoilMoist SoilTemp SoilTemp SoilTemp SoilTemp AvgSurfT SnowT SWE snowdens SAlbedo TLWML HLML TLBOT TLMNW TLSF TLICE HLICE
 set -A nlev                   1   2   3   0   1   2   3   1   1   1   1   1 1 1 1 1 1 1 1 1
 set -A dfactor                0.014286 0.004762 0.001389 0.000529 1 1 1 1 1 1 0.001 1 1 1 1 1 1 1 1 1
 set -A minvalue               0.0 0.0 0.0 0.0 200. 200. 200. 200. 200. 200. 0.  0.   0.5 200. 0.  200. 200. 0.5  200.    0.
 set -A maxvalue               0.8 0.8 0.8 0.8 350. 350. 350. 350. 350. 350. 10. 500. 0.9 350. 50. 350. 350. 0.9  273.15  10.
else
 set -A indicatorOfParameter 39  40  41  42  139 170 183 236 235 238 141 33  32
 set -A Table            128 128 128 128 128 128 128 128 128 128 128 128 128
 set -A Netcdf_var SoilMoist SoilMoist   SoilMoist   SoilMoist   SoilTemp    SoilTemp    SoilTemp    SoilTemp    AvgSurfT    SnowT   SWE snowdens    SAlbedo
 set -A nlev 0   1   2   3   0   1   2   3   1   1   1   1   1
 set -A dfactor  0.014286    0.004762    0.001389    0.000529    1   1   1   1   1   1   0.001   1   1
 set -A minvalue 0.0     0.0     0.0     0.0 200.    200.    200.    200.    200.    200.    0.  0.  0.5
 set -A maxvalue 0.8     0.8 0.8     0.8 350.    350.    350.    350.    350.    350.    10. 500.    0.9
fi

nparam=${#maxvalue[*]}

CWD=`pwd`
TMP=$TMPDIR/nc2grib_an_$datelabel
if [ -d $TMP ] ; then rm -rf $TMP ; fi
mkdir -p $TMP
cd $TMP

if [ $SFREQ -lt $OFREQ ];then
  echo "SFREQ lower then OFREQ : $SFREQ -lt $OFREQ" 
  echo " ERROR"
  exit -1
fi
case $SFREQ in
  6)  ttime="00/06/12/18"; ttime1="0 600 1200 1800";;
  12) ttime="00/12"; ttime1="0 1200 ";;
  24) ttime="00"; ttime1="0";;
  \?) echo "bad storage frequency --> $SFREQ <--  exit"
      echo "Allowed values: 6, 12, 24"
      exit 1;;
esac

ip=1
if [[ $LARCHLAKE == "true" ]] ; then
 pp=8
else
 pp=1
fi

pparam="${indicatorOfParameter[0]}.${Table[$ip]}"
while [ $ip -le $(( $nparam -1 )) ]; # loop on parameters
do
  if [ $ip -le $(( $nparam -$pp )) ] ; then
    pparam=${pparam}/${indicatorOfParameter[$ip]}.${Table[$ip]}
    oparam=$pparam
  else
    oparam=${oparam}/${indicatorOfParameter[$ip]}.${Table[$ip]}
  fi
  ip=$(( $ip +1 ))
done
echo $pparam
echo $oparam

#----------------
for hh in $ttime1  # loop on hours #
do
if [ -f ${infile}_${datelabel}_${hh}.grb ] ; then rm -f ${infile}_${datelabel}_${hh}.grb ; fi
$MARS_CMD <<EOF
READ,
    SOURCE     = "${rundir}/${infile}.grb",
    param      = ${oparam},
    time       = ${hh},
    step       = 0,
    date       = ${yyyymmdd}/TO/${lastday},
    target     = "${infile}_${datelabel}_${hh}.grb"
EOF

$MARS_CMD <<EOF
ARCHIVE,
    expver     = %EXPVER%, class=rd,type=an,levtype=sfc,repres=gg,
    param      = ${oparam},
    time       = ${hh},
    step       = 0,
    date       = ${yyyymmdd}/TO/${lastday},
    disp       = old, pass       = "rdxxxx",
    SOURCE     = "${infile}_${datelabel}_${hh}.grb"
EOF
done
#----------------
