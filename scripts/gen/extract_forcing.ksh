#!/bin/ksh
#
#   Job to retrieve archived near-surface meteorological forcing
#
#  Authors: Gianpaolo Balsamo and Anton Beljaars, ECMWF, November 2006
#           G. Balsamo (ECMWF) 30 Jun 2011 modularisation for sms
#
#  Forcing time-series are obtained concatenating the 3-hourly fields
#  from the 12-24-hour forecasts provided by the 12/00 UTC runs. 
#  This is done to obtain a forcing less affected by spinup problem (precip.)
#
#  Extraction can be for 12-hour, 24-hour or 1-month (for different
#  applications)
#
# set -e
#
# Setup for extraction
#-----------------
#  Set up default values 

EXTDATE="20010200"
GAUSS="reduced"
TGRIDINI="255"
TGRIDOUT="255"
DATADIR="."
ECFSDIR="/pad/ERAI_SFC/GRIB"
STREAM="oper"
CLASS="ei"
EXPVER="1510"
#EXPVER="1"
FREQUENCY="3" 
FORCINGLEV=60


while getopts e:c:i:r:o:d:l: option
do
  case $option in
    e) EXTDATE=$OPTARG;;
    c) CLASS=$OPTARG;;
    i) EXPVER=$OPTARG;;
    r) TGRIDINI=$OPTARG;;
    o) TGRIDOUT=$OPTARG;;
    d) DATADIR=$OPTARG;;
    l) FORCINGLEV=$OPTARG;;
    \?) exit 1;;
  esac
done

echo '============================='
echo '        OPTIONS              '
echo "-e EXTDATE=$EXTDATE" 
echo "-c CLASS=$CLASS" 
echo "-i EXPVER=$EXPVER" 
echo "-r TGRIDINI=$TGRIDINI" 
echo "-o TGRIDOUT=$TGRIDOUT" 
echo "-d DATADIR=$DATADIR "
echo "-l FORCINGLEV=$FORCINGLEV" 
echo '============================='

ECOCLIMAP="no"
MODISLAI="yes"
MODISALB="yes"
RESOL="AV"
set -x

LWST_LEV=$FORCINGLEV

case $TGRIDINI in
 95) GGRID=48;;
 159) GGRID=80;;
 255) GGRID=128;;
 319) GGRID=160;;
 399) GGRID=200;;
 511) GGRID=256;;
 639) GGRID=320;;
 799) GGRID=400;;
 1023) GGRID=512;;
 1279) GGRID=640;;
 2047) GGRID=1024;;
 3999) GGRID=2000;;
esac

case $TGRIDOUT in
 95) GRID=48;;
 159) GRID=80;;
 255) GRID=128;;
 319) GRID=160;;
 399) GRID=200;;
 511) GRID=256;;
 639) GRID=320;;
 799) GRID=400;;
 1023) GRID=512;;
 1279) GRID=640;;
 2047) GRID=1024;;
 3999) GRID=2000;;
esac

#User defined areas
#if [ ${AREA} -eq 0 ] ; then
#Globe
# latlon="-1"
#fi
#if [ ${AREA} -eq 1 ] ; then
##SMOSREX
# latlon="43.383/1.28300/43.383/1.28300"
#fi

YYYY=`echo ${EXTDATE} | cut -c1-4`
MM=`echo ${EXTDATE} | cut -c5-6`
DD=`echo ${EXTDATE} | cut -c7-8`
HH=`echo ${EXTDATE} | cut -c9-10`
#-----------------

mkdir -p $DATADIR 
TMPFILEDIR=${DATADIR}/tmp
mkdir -p $TMPFILEDIR
#
if [ ${MM} == "00" ] ; then
# Yearly extraction
 YE=1
 MM="01"
else
 YE=0
fi
#
#   Generate first/last of the month
#
if [ ${DD} == "00" ] ; then
# Monthly extraction
if [ $FREQUENCY == "6" ] ; then
#  STEPS_VAR="12/18"
  STEPS_VAR="06/12"
  STEPS_VAR0="12"
  STEPS_FLX="06/12/18"
  STEPS_INI="06/12"
  STEPS_ACC="12/18"
fi
if [ $FREQUENCY == "3" ] ; then
  STEPS_VAR="3/6/9/12"
  STEPS_VAR0="12"
# STEPS_VAR="12/15/18/21"
  STEPS_FLX="09/12/15/18/21"
  STEPS_INI="09/12/15/18"
  STEPS_ACC="12/15/18/21"
fi
  FILEDATE="${YYYY}${MM}"
  FDATE=${YYYY}${MM}01
  MMI=$MM
  DY="01"
#
  while [ $MMI -eq $MM ] ; do 
    LASTDATE=`newdate ${FDATE}12 -24 | cut -c1-8`
    MMI=`newdate ${LASTDATE}12 +24 | cut -c5-6`
    FDATE=`newdate ${FDATE}12 +24 | cut -c1-8`
  done
# LASTDATE=`newdate ${LASTDATE}12 -24 | cut -c1-8`
else
# Daily extraction
if [ $FREQUENCY == "6" ] ; then
# STEPS_VAR="12/18"
  STEPS_VAR="06/12"
  STEPS_VAR0="12"
  STEPS_FLX="06/12/18"
  STEPS_INI="06/12"
  STEPS_ACC="12/18"
fi
if [ $FREQUENCY == "3" ] ; then
  STEPS_VAR="3/6/9/12"
  STEPS_VAR0="12"
# STEPS_VAR="12/15/18/21"
  STEPS_FLX="09/12/15/18/21"
  STEPS_INI="09/12/15/18"
  STEPS_ACC="12/15/18/21"
fi
  FILEDATE="${YYYY}${MM}${DD}${HH}"
  FDATE=${YYYY}${MM}${DD}
# LASTDATE=`newdate ${FDATE}12 -24 | cut -c1-8`
  LASTDATE=`newdate ${FDATE}12 -0 | cut -c1-8`
  DY=$DD
fi
if [ $YE == 1 ] ; then
  FILEDATE="${YYYY}"
  FDATE=${YYYY}0101
  YN=`expr ${YYYY} + 1`
  LASTDATE=`newdate ${YN}010112 -24 | cut -c1-8`
fi
#
#   Start 1 day before for verification time to match the request 
#
DATE1=${YYYY}${MM}${DY}
DATE0=`newdate ${DATE1}12 -24 | cut -c1-8`
DATE2=${LASTDATE}
echo $DATE0
echo $DATE1
echo $DATE2
#
#
#
#  retrieve SH fields first on model reduced gaussian grid
#
#
#  Latest model layer fields
#
$MARS_CMD << EOF

retrieve,
stream=$STREAM,
class=$CLASS,
expver=$EXPVER,
date=$DATE0,
time=12,
step=$STEPS_VAR0,
type=fc,
repres=sh,
levtype=ml,
levelist=$LWST_LEV,
resol=$RESOL,
grid=$GGRID,
gaussian=$GAUSS,
param=U/V/T,
target="${TMPFILEDIR}/uvt_aux.grb"

retrieve,
stream=$STREAM,
class=$CLASS,
expver=$EXPVER,
date=$DATE1/TO/$DATE2,
time=00/12,
step=$STEPS_VAR,
type=fc,
repres=sh,
levtype=ml,
levelist=$LWST_LEV,
resol=$RESOL,
grid=$GGRID,
gaussian=$GAUSS,
param=U/V/T,
target="${TMPFILEDIR}/uvt_aux.grb"

retrieve,
date=$DATE0,
time=12,
levelist=1,
param=lnsp,
step=$STEPS_VAR0,
target="${TMPFILEDIR}/lnsp_aux.grb"

retrieve,
date=$DATE1/TO/$DATE2,
time=00/12,
step=$STEPS_VAR,
levelist=1,
param=lnsp,
target="${TMPFILEDIR}/lnsp_aux.grb"

EOF

#
#  retrieve GG fields and interpolate to target grid
#
#

$MARS_CMD << EOF
read, 
source="${TMPFILEDIR}/uvt_aux.grb",
grid=$GRID,
gaussian=$GAUSS,
param=U,
target="${DATADIR}/Wind_E_${CLASS}${FILEDATE}.grb"

read, 
source="${TMPFILEDIR}/uvt_aux.grb",
grid=$GRID,
gaussian=$GAUSS,
param=V,
target="${DATADIR}/Wind_N_${CLASS}${FILEDATE}.grb"

read, 
source="${TMPFILEDIR}/uvt_aux.grb",
grid=$GRID,
gaussian=$GAUSS,
param=T,
target="${DATADIR}/Tair_${CLASS}${FILEDATE}.grb"

read, 
source="${TMPFILEDIR}/lnsp_aux.grb",
grid=$GRID,
gaussian=$GAUSS,
param=lnsp,
target="${DATADIR}/PSurf_${CLASS}${FILEDATE}.grb"

retrieve, 
stream=$STREAM,
class=$CLASS,
expver=$EXPVER,
date=$DATE0,
time=12, 
step=$STEPS_VAR0,
type=fc,
repres=gg,
levtype=ml,
levelist=$LWST_LEV,
resol=$RESOL,
grid=$GRID,
gaussian=$GAUSS,
param=q,
target="${DATADIR}/Qair_${CLASS}${FILEDATE}.grb"

retrieve,
stream=$STREAM,
class=$CLASS,
expver=$EXPVER,
date=$DATE1/TO/$DATE2,
time=00/12,
step=$STEPS_VAR,
type=fc,
repres=gg,
levtype=ml,
levelist=$LWST_LEV,
resol=$RESOL,
grid=$GRID,
gaussian=$GAUSS,
param=q,
target="${DATADIR}/Qair_${CLASS}${FILEDATE}.grb"
EOF
#
#  Surface model layer fields
#
#
#  retrieve GG fields of fluxes for forcing
#
#
$MARS_CMD << EOF

retrieve,
stream=$STREAM,
class=$CLASS,
expver=$EXPVER,
date=$DATE0,
time=12,
step=$STEPS_FLX,
type=fc,
repres=gg,
levtype=sfc,
resol=$RESOL,
grid=$GRID,
gaussian=$GAUSS,
param=SSRD/STRD/CP/LSP/SF,
target="${TMPFILEDIR}/forcingflux_aux.grb"

retrieve, 
stream=$STREAM,
class=$CLASS,
expver=$EXPVER,
date=$DATE1/TO/$DATE2,
time=00/12, 
step=$STEPS_FLX,
type=fc,
repres=gg,
levtype=sfc,
resol=$RESOL,
grid=$GRID,
gaussian=$GAUSS,
param=SSRD/STRD/CP/LSP/SF,
target="${TMPFILEDIR}/forcingflux_aux.grb"
read, 
source="${TMPFILEDIR}/forcingflux_aux.grb",
param=SSRD,
step=$STEPS_INI,
fieldset=ssrd1
read, 
source="${TMPFILEDIR}/forcingflux_aux.grb",
param=SSRD,
step=$STEPS_ACC,
fieldset=ssrd2
compute,
fieldset=ssrdi,
formula="(ssrd2-ssrd1)/(${FREQUENCY}*3600)"
write,
fieldset=ssrdi,
target="${DATADIR}/SWdown_${CLASS}${FILEDATE}.grb"


read, 
source="${TMPFILEDIR}/forcingflux_aux.grb",
param=STRD,
step=$STEPS_INI,
fieldset=strd1
read, 
source="${TMPFILEDIR}/forcingflux_aux.grb",
param=STRD,
step=$STEPS_ACC,
fieldset=strd2
compute,
fieldset=strdi,
formula="(strd2-strd1)/(${FREQUENCY}*3600)"
write,
fieldset=strdi,
target="${DATADIR}/LWdown_${CLASS}${FILEDATE}.grb"


read, 
source="${TMPFILEDIR}/forcingflux_aux.grb",
param=CP,
step=$STEPS_INI,
fieldset=cp1
read, 
source="${TMPFILEDIR}/forcingflux_aux.grb",
param=CP,
step=$STEPS_ACC,
fieldset=cp2
read, 
source="${TMPFILEDIR}/forcingflux_aux.grb",
param=LSP,
step=$STEPS_INI,
fieldset=lsp1
read, 
source="${TMPFILEDIR}/forcingflux_aux.grb",
param=LSP,
step=$STEPS_ACC,
fieldset=lsp2
read, 
source="${TMPFILEDIR}/forcingflux_aux.grb",
param=SF,
step=$STEPS_INI,
fieldset=sf1
read,
source="${TMPFILEDIR}/forcingflux_aux.grb",
param=SF,
step=$STEPS_ACC,
fieldset=sf2

compute,
fieldset=rainl,
formula="(lsp2-lsp1)/(${FREQUENCY}*3600)"
compute,
fieldset=rainc,
formula="(cp2-cp1)/(${FREQUENCY}*3600)"
compute,
fieldset=snowt,
formula="(sf2-sf1)/(${FREQUENCY}*3600)"
compute,
fieldset=raint,
formula="rainl+rainc-snowt"
compute,
fieldset=snowt_0_mm,
formula="(snowt>0)*snowt*1000 + (snowt<0)*0"
compute,
fieldset=raint_0_mm,
formula="(raint>0)*raint*1000 + (raint<0)*0"

write,
fieldset=raint_0_mm,
target="${DATADIR}/Rainf_${CLASS}${FILEDATE}.grb"
write,
fieldset=snowt_0_mm,
target="${DATADIR}/Snowf_${CLASS}${FILEDATE}.grb"
EOF

tcount=`grib_count ${DATADIR}/Tair_${CLASS}${FILEDATE}.grb`
echo $tcount
cat >filter.rules << EOF
if (count<=$tcount){write;}
EOF

for flux in Rainf Snowf LWdown SWdown
do
  grib_filter -o ${TMPFILEDIR}/trim_flux.grb filter.rules ${DATADIR}/${flux}_${CLASS}${FILEDATE}.grb
  mv ${TMPFILEDIR}/trim_flux.grb ${DATADIR}/${flux}_${CLASS}${FILEDATE}.grb
done

rm -rf ${TMPFILEDIR}
#if [ $DOSTORE == "true" ] ; then
# for grib in `ls ${DATADIR}/*grb`
# do
#  $ECFS_SYS_PATH/ecp.p -o ${grib} ec:${ECFSDIR}/.
#  rm -rf ${grib}
# done
#fi
#
# End of extraction script
#
