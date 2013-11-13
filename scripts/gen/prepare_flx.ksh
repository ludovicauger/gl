#!/bin/ksh
#
#   Job to archive the land surface model driven simulations (FC)
#
#  Author: original: G. Balsamo (ECMWF) April 2011
#     modified by:
#
# script to convert OSM netcdf files into GRIB format, merge with a GRIB template
# and then archive fluxes on MARS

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
if [[ $LARCHFLUX == "false" ]] ; then
 exit 0
else

set -eux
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
infile="o_flx"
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


case $SFREQ in
  1) xfacEN=3600; xfacWA=3.6;;
  3) xfacEN=10800; xfacWA=10.8;;
  6) xfacEN=21600; xfacWA=21.6;;
  12) xfacEN=43200; xfacWA=43.2;;
  24) xfacEN=86400; xfacWA=86.4;;
  \?) echo "bad storage frequency --> $SFREQ <--  exit"
      echo "Allowed values: 3, 6, 12,24"
      exit 1;;
esac

set -A indicatorOfParameter   176     177     147     146    144     182      45      228     8      9          205        83        84        85 
set -A Table                  128     128     128     128    128     128      128     128     128    128        128       228       228       228 
set -A Netcdf_var            SWnet    LWnet    Qle      Qh   Snowf   Evap     Qsm     Rainf   Qs     Qsb        Qs       CO2flux     Ag       Reco 
set -A Netcdf_fil           o_efl    o_efl    o_efl   o_efl  o_wat   o_wat    o_wat   o_wat   o_wat  o_wat      o_wat     o_co2     o_co2     o_co2
set -A nlev                    1      1       1         1      1       1        1       1       1      1         1         1         1         1 
set -A dfactor             $xfacEN  $xfacEN $xfacEN $xfacEN $xfacWA $xfacWA $xfacWA  $xfacWA -$xfacWA -$xfacWA -$xfacWA  $xfacEN   $xfacEN   $xfacEN
set -A minvalue              0     -1e10    -1e10    -1e10    0      -1e10     0       0       0       0         0       -1e10     -1e10     -1e10
set -A maxvalue             1e10    1e10     1e10     1e10  1e10      1e10    1e10    1e10    1e10    1e10      1e10      1e10      1e10      1e10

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
TMP=$TMPDIR/nc2grib_flx_$datelabel
if [ -d $TMP ] ; then rm -rf $TMP ; fi
mkdir -p $TMP
cd $TMP

ip=1
eparam="${indicatorOfParameter[0]}.${Table[$ip]}"
pparam="${indicatorOfParameter[0]}.${Table[$ip]}"
while [ $ip -le $(( $nparam -1 )) ]; # loop on parameters
do
  eparam=${eparam}/${indicatorOfParameter[$ip]}.${Table[$ip]}
  if [ ${indicatorOfParameter[$ip]} -eq 8 -o ${indicatorOfParameter[$ip]} -eq 9 \
       -o ${indicatorOfParameter[$ip]} -eq 83 -o ${indicatorOfParameter[$ip]} -eq 84 \
       -o ${indicatorOfParameter[$ip]} -eq 85 ]; then ip=$(( $ip +1 )) ; continue ; fi
  pparam=${pparam}/${indicatorOfParameter[$ip]}.${Table[$ip]}
  ip=$(( $ip +1 ))
done

if [[ $SFREQ -ge 3 ]] ; then
##===============================
##==get template data 
cat > bar << EOF
retrieve,
time=00,
date=$ddate,
stream=oper,
step=$sstep,
levtype=sfc,
expver=$expver,
type=fc,
class=${class},
param=${pparam},
target="${class}.[date].grb"
EOF
$MARS_CMD < bar
fi

if [[ $SFREQ -eq 1 ]] ; then
 touch ${class}.[date].grb
 for hour in $sstep1 ; do
  case $hour in
  3|6|9|12|15|18|21|24) hh1=$hour ; hh2=$hour ;;
  1|2) hh1=0 ; hh2=3 ;;
  4|5) hh1=3 ; hh2=6 ;; 
  7|8) hh1=6 ; hh2=9 ;;
  10|11) hh1=9 ; hh2=12 ;;
  13|14) hh1=12 ; hh2=15 ;;
  16|17) hh1=15 ; hh2=18 ;;
  19|20) hh1=18 ; hh2=21 ;;       
  22|23) hh1=21 ; hh2=24 ;;   
  \?) echo "bad hour"
      exit
   esac
  w1=$(( $hour %% 3 ))
  w2=$(( 3 - $w1 ))
      
  cat > bar << EOF
  retrieve,
  time=00,
  date=$ddate,
  stream=oper,
  step=$hh1,
  levtype=sfc,
  expver=$expver,
  type=fc,
  class=${class},
  param=${pparam},
  fieldset=field1
  
  retrieve,
  time=00,
  date=$ddate,
  stream=oper,
  step=$hh2,
  levtype=sfc,
  expver=$expver,
  type=fc,
  class=${class},
  param=${pparam},
  fieldset=field2
  
  compute, fieldset=timeint, formula="(field1*$w1 + field2*$w2)/3."  
  write, fieldset=timeint, target="${class}.[date].${hour}.grb"
EOF
  $MARS_CMD < bar
  grib_set -s hour=$hour ${class}.[date].${hour}.grb tmp.grb ; cat tmp.grb >> ${class}.[date].grb
  rm -rf {class}.[date].${hour}.grb tmp.grb 
 done
fi
##=========================
ls -l

dateloop=${yyyymmdd}
ncstep=0

rm -f o_flx_DD.grb o_flx.grb tmp.grb_OUT tmp.grb o_*
while [ $dateloop -le $lastday ]; # loop on days
do
  mmdd=`echo $dateloop | cut -c5-8`
  grib_copy ${class}.${dateloop}.grb ${class}.tmp.[param].[step].grb
  for stp in $sstep1  # loop on hours #
  do
    ip=0
    while [ $ip -le $(( $nparam -1 )) ]; # loop on parameters
    do
      echo "$ncstep ${dateloop}-$stp ${indicatorOfParameter[$ip]} ${Netcdf_var[$ip]} ${Netcdf_fil[$ip]} "
      #get era_i grid file
      xparam=${indicatorOfParameter[$ip]}
      xparam1=$xparam
      table1=${Table[$ip]}
      ncstep1=$(( $ncstep + 1))
      case $xparam in
        8|9)  xparam1=205;;
      esac
#CO2 fluxes starts at step 2 => ncstep+2
      case $xparam in
        83|84|85)  xparam1=205; table1=128; ncstep1=$(( $ncstep + 1))
      esac
#       grib_copy -w  indicatorOfParameter=$xparam1,step=$stp, ${class}.${dateloop}.grb tmp.grb
      ${BINS}/convNetcdf2Grib ${rundir}/${Netcdf_fil[$ip]}.nc ${Netcdf_var[$ip]} $(( ${nlev[$ip]} + 1)) ${ncstep1}  \
                         ${class}.tmp.$xparam1.${table1}.$stp.grb ${dfactor[$ip]} $climdir/surfclim.nc -100000 ${minvalue[$ip]} ${maxvalue[$ip]} >out.conv
      mv ${class}.tmp.$xparam1.${table1}.$stp.grb_OUT tmp.grb_OUT
      case $xparam in
        8|9) grib_set -s indicatorOfParameter=$xparam tmp.grb_OUT tmp.grb_OUT1; mv tmp.grb_OUT1 tmp.grb_OUT ;;
      esac
      case $xparam in
        83|84|85) grib_set -s indicatorOfParameter=$xparam tmp.grb_OUT tmp.grb_OUT1; mv tmp.grb_OUT1 tmp.grb_OUT 
		  grib_set -s table2Version=${Table[$ip]} tmp.grb_OUT tmp.grb_OUT1; mv tmp.grb_OUT1 tmp.grb_OUT;;	
      esac

      cat tmp.grb_OUT >> o_flx_DD.grb
      rm -f tmp.grb_OUT tmp.grb 
      ip=$(( $ip +1 ))
    done
    ncstep=$(( $ncstep +$ncstepADD ))
  done
  rm -f ${class}.tmp.*.grb
  if [ $SFREQ -eq 3 ];then
  echo "de-accumulate"
  ## treat fluxes - accumulate
  $MARS_CMD << EOF > out.mars.acc
  read, source="o_flx_DD.grb", step=3, fieldset=stp3
  read, source="o_flx_DD.grb", step=6, fieldset=stp6
  read, source="o_flx_DD.grb", step=9, fieldset=stp9
  read, source="o_flx_DD.grb", step=12, fieldset=stp12
  read, source="o_flx_DD.grb", step=15, fieldset=stp15
  read, source="o_flx_DD.grb", step=18, fieldset=stp18
  read, source="o_flx_DD.grb", step=21, fieldset=stp21
  read, source="o_flx_DD.grb", step=24, fieldset=stp24
  write, fieldset=stp3, target="o_flx_DD1.grb"
  compute, formula="stp6+stp3",fieldset=stpX
  write, fieldset=stpX, target="o_flx_DD1.grb"
  compute, formula="stp9+stpX",fieldset=stpX
  write, fieldset=stpX, target="o_flx_DD1.grb"
  compute, formula="stp12+stpX",fieldset=stpX
  write, fieldset=stpX, target="o_flx_DD1.grb"
  compute, formula="stp15+stpX",fieldset=stpX
  write, fieldset=stpX, target="o_flx_DD1.grb"
  compute, formula="stp18+stpX",fieldset=stpX
  write, fieldset=stpX, target="o_flx_DD1.grb"
  compute, formula="stp21+stpX",fieldset=stpX
  write, fieldset=stpX, target="o_flx_DD1.grb"
  compute, formula="stp24+stpX",fieldset=stpX
  write, fieldset=stpX, target="o_flx_DD1.grb"
EOF
  else
    mv o_flx_DD.grb o_flx_DD1.grb
  fi
  #add rainf and snowf to TP and Qs and Qsb to RO
  $MARS_CMD << EOF > out.mars.tp_ro
  read, source="o_flx_DD1.grb",param=228,fieldset=rainf
  read, source="o_flx_DD1.grb",param=144,fieldset=snowf
  compute, formula="rainf+snowf",fieldset=tp
  write, fieldset=tp, target="o_flx_DD_tp.grb"
  read, source="o_flx_DD1.grb",param=205,fieldset=qs
  read, source="o_flx_DD1.grb",param=9,fieldset=qsb
  compute, formula="qs+qsb",fieldset=ro
  write, fieldset=ro, target="o_flx_DD_ro.grb"
EOF

  grib_copy -w indicatorOfParameter!=228,indicatorOfParameter!=205 o_flx_DD1.grb o_flx_DD2.grb
  cat o_flx_DD_ro.grb >> o_flx_DD2.grb 
  cat o_flx_DD_tp.grb >> o_flx_DD2.grb  
  rm -f o_flx_DD.grb o_flx_DD1.grb o_flx_DD_ro.grb o_flx_DD_tp.grb
  echo "Re-Merge with ERA-I"
# re-merge with ERA-I since ERA-I was already accumulated
  rcp c1a:/home/rd/rdx/data/36/climate/255l_2/lsmoro tmp.grb
  grib_copy -w shortName=lsm tmp.grb lsm.grb; rm -f tmp.grb
  
  cat > bar << EOF
  read, source="lsm.grb",param=172,fieldset=lsm
EOF
  for stp in $sstep1  # loop on hours #
  do
    ip=0
    while [ $ip -le $(( $nparam -1 )) ]; # loop on parameters
    do
      xparam=${indicatorOfParameter[$ip]}; xparam1=$xparam
      case $xparam in
        8|9)  xparam1=205;;
      esac
      case $xparam in
        83|84|85)  xparam1=205;;
      esac
      cat >> bar << EOF
      read, source="${class}.${dateloop}.grb",param=$xparam1,step=$stp,fieldset=sea_val
      read, source="o_flx_DD2.grb",param=$xparam,step=$stp,fieldset=land_val
      compute, fieldset=new, formula="land_val*(lsm > 0.5 ) + sea_val*(lsm <= 0.5 )"
      write,fieldset=new,target="o_flx_DD.grb"
EOF
      ip=$(( $ip +1 ))
    done
  done
  $MARS_CMD < bar > out.mars.merge
  #put the accumulated CO2 fluxes in the corresponding grib_code
grib_set -s paramId=228080 -w paramId=228083 o_flx_DD.grb test1.grb
mv test1.grb o_flx_DD.grb
grib_set -s paramId=228081 -w paramId=228084 o_flx_DD.grb test1.grb
mv test1.grb o_flx_DD.grb
grib_set -s paramId=228082 -w paramId=228085 o_flx_DD.grb test1.grb
mv test1.grb o_flx_DD.grb
grib_set -s experimentVersionNumber=%EXPVER%,class=rd o_flx_DD.grb test1.grb
mv test1.grb o_flx_DD.grb
  # add day data to montlhy files 
  cat o_flx_DD.grb  >>  ${rundir}/${infile}.grb 
  rm -f ${infile}_${dateloop}.grb
  rm -f o_flx_DD.grb out.* bar lsm.grb o_flx_DD2.grb
  rm -rf ${class}.${dateloop}.grb
  dateloop=`newdate -D ${dateloop} +1`
done

fi
