#!/bin/ksh
#
#   Job to  get and transform to netcdf initial and clim files for osm run
#
#  Author: original: G. Balsamo (ECMWF) September 2006 (GSWP2)
#           E. Dutra (IM/ECMWF) June 2009 CDO and Fortran tools
#           S. Boussetta (ECMWF) June 2011 Add CTESSEL
#           G. Balsamo and N. Wedi (ECMWF)  July 2011 SMS porting
#           N. Wedi and G. Balsamo (ECMWF) July 2011 SCIN/MARS Interpolation
#
#  Surface-only initial conditions are obtained with interpolation from MARS-Archived
#  land surface prognostic fields (form reanalyses or from operations) or
#  from external provider (e.g. GSWP2 project) or from re-analysis (e.g. ERA-Interim)
#
#  The newly produce land surface initial condition is replicating the state of the full-IFS model for
#  all land surface prognostic that can be used in "land-surface-only" model integrations.
#
# set -e
#
# Setup for extraction
#----------------------

set -xe

if [ $ARCH == 'ibm_power6' ];then
  module load netcdf
  module load cdo
  module load nco
else
  use netcdf
  use cdo 
  use nco
fi

##=================================================
## default
resol=${RESOL}                                 # resolution of output fields (gaussian reduced or ll)
iniresol=${INIRESOL}                           # resolution of the input fields (gaussian reduced)
init_date=`echo $INIBEGINDATE | cut -c1-8`     # date to get initial conditions
yyyy=`echo $INIBEGINDATE | cut -c1-4`          # year for climate file common header
climdir=${DATA}/osm/inidata/fix                # output folder (permanent files)
if [[ "${XDATA_CLIM}" == "climate" ]] ; then
  xdata_dir=/home/rd/rdx/data/37r2/climate     # ancillary repository
fi
if [[ "${XDATA_CLIM}" == "climate_new" ]] ; then
  xdata_dir=/home/rd/rdx/data/37r2/$CLIMVERSION   # ancillary repository
fi
exp_name=$AREATEST                             # experiment name 
LDEPTH_IN=30.                                  # lake depth 
RFRACMIN_LAKE=0.0                              # lake fraction min ( to get points)
#INTERPOLATION="MARS"                          # interpolation method (SCIN or MARS)
class=$INICLASSVER                             # CLASS from which extracting templates
expver=$INIEXPVER                              # EXPVER from which extracting templates

case $iniresol in
 95) grid=48;;
 159) grid=80;;
 255) grid=128;;
 319) grid=160;;
 399) grid=200;;
 511) grid=256;;
 639) grid=320;;
 799) grid=400;;
 1023) grid=512;;
 1279) grid=640;;
 2047) grid=1024;;
 3999) grid=2000;;
esac

case $resol in
 1) ogrid=0.02/0.02 ;;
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
esac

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
   GLOBAL_WATER)
    LLAND=.TRUE.
    LLAKE=.TRUE.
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

## default
mkdir -p ${climdir}
# align year of climate files
if [[ $resol == 1 ]] ; then
  #source="/home/rd/rdx/data/climate_new/generated_data/lsm",AREA=$RLATMAX/$RLONMIN/$RLATMIN/$RLONMAX,
$MARS_CMD <<EOF1
read, source="${xdata_dir}/${iniresol}l_2/lsmoro",AREA=$RLATMAX/$RLONMIN/$RLATMIN/$RLONMAX,GRID=${ogrid},target="tmp.grb"
EOF1
grib_copy -w shortName=lsm tmp.grb lsm_T$resol.grib
rm -f tmp.grb
$MARS_CMD <<EOF2
read,source="${xdata_dir}/${iniresol}l_2/clake",AREA=$RLATMAX/$RLONMIN/$RLATMIN/$RLONMAX, GRID=${ogrid},target="tmp.grb"
EOF2
grib_copy -w shortName=cl tmp.grb clake_T$resol.grib
rm -f tmp.grb 
else
grib_set -s dataDate=${init_date} ${xdata_dir}/${resol}l_2/lsmoro tmp.grb
#/fws1/lb/user/nag/bin/scin -i /home/rd/rdx/data/climate_new/generated_data/lsm -o tmp.grb -m nearest -l 0.0083333/0.0083333  -a 48/5/43/10

grib_copy -w shortName=lsm tmp.grb lsm_T$resol.grib
grib_copy -w shortName=z tmp.grb oro_T$resol.grib
rm -f tmp.grb 
grib_set -s dataDate=${init_date} ${xdata_dir}/${resol}l_2/clake tmp.grb
grib_copy -w shortName=cl tmp.grb clake_T$resol.grib
rm -f tmp.grb 
fi

if [[ "$exp_name" != "GLOBAL_LAND" ]] ; then
#Land-sea mask subsetting
 SUBSETFILE="lsm_T$resol.grib"
 NPOINTSET=`grib_ls -p numberOfDataPoints $SUBSETFILE | head -3 | tail -1 | awk '{print $1}'`
 grib_get_data $SUBSETFILE | tail -$NPOINTSET >latlonlsm
 if [[ "$exp_name" == "GLOBAL_WATER" ]] ; then
#Lake-planet setting
  if [ $RLONMIN -gt $RLONMAX ] ; then
    awk '{if ($1>'$RLATMIN' && $1<='$RLATMAX' && ( $2>='$RLONMIN' || $2<='$RLONMAX') ) {printf "%%9.7f\n", 1.} else {printf "%%9.7f\n", 0}}' latlonlsm >lsm_value
  else
    awk '{if ($1>'$RLATMIN' && $1<='$RLATMAX' && $2>='$RLONMIN' && $2<='$RLONMAX') {printf "%%9.7f\n", 1.} else {printf "%%9.7f\n", 0}}' latlonlsm >lsm_value
  fi
 else
  if [ $RLONMIN -gt $RLONMAX ] ; then
    awk '{if ($1>'$RLATMIN' && $1<='$RLATMAX' && ( $2>='$RLONMIN' ||
$2<='$RLONMAX') ) {printf "%%9.7f\n", $3} else {printf "%%9.7f\n", 0}}' latlonlsm >lsm_value
  else
    awk '{if ($1>'$RLATMIN' && $1<='$RLATMAX' && $2>='$RLONMIN' && $2<='$RLONMAX') {printf "%%9.7f\n", $3} else {printf "%%9.7f\n", 0}}' latlonlsm >lsm_value
  fi
 fi
 echo "set values={" >filter_rule
 awk '{print $1,","}' lsm_value>tmp
 sed "$NPOINTSET s/,/}; write ;/" tmp >> filter_rule
 grib_filter -o ${SUBSETFILE}.subset filter_rule ${SUBSETFILE}
 rm -rf filter_rule tmp lsm_value latlonlsm
 mv ${SUBSETFILE}.subset ${SUBSETFILE}
# Lake cover subsetting 
  SUBSETFILE="clake_T$resol.grib"
  if [[ "$exp_name" == "GLOBAL_LANDWATER" ]] ; then
  $MARS_CMD << EOF
   read, source="clake_T$resol.grib", fieldset=cl
   read, source="lsm_T$resol.grib" , fieldset=lsm
   compute, fieldset=newcl, formula="(lsm<0.5)*1+(lsm>=0.5)*cl"
   write, fieldset=newcl, target="clake_new_T$resol.grib"
EOF
  else
  $MARS_CMD << EOF
   read, source="clake_T$resol.grib", fieldset=cl
   read, source="lsm_T$resol.grib" , fieldset=lsm
   compute, fieldset=newcl, formula="lsm*0+cl"
   write, fieldset=newcl, target="clake_new_T$resol.grib"
EOF
  fi
  grib_set -s setBitsPerValue=16,indicatorOfParameter=26,table2Version=128 clake_new_T$resol.grib tmp.grb
  mv tmp.grb clake_T$resol.grib
  NPOINTSET=`grib_ls -p numberOfDataPoints $SUBSETFILE | head -3 | tail -1 | awk '{print $1}'`
  grib_get_data $SUBSETFILE | tail -$NPOINTSET >latlonlsm
  if [[ "$exp_name" == "GLOBAL_WATER" ]] ; then
   if [ $RLONMIN -gt $RLONMAX ] ; then
    awk '{if ($1>'$RLATMIN' && $1<='$RLATMAX' && ( $2>='$RLONMIN' || $2<='$RLONMAX' ) ) {printf "%%9.7f\n", 1.} else {printf "%%9.7f\n", 0}}' latlonlsm >lsm_value
   else
    awk '{if ($1>'$RLATMIN' && $1<='$RLATMAX' && $2>='$RLONMIN' && $2<='$RLONMAX') {printf "%%9.7f\n", 1.} else {printf "%%9.7f\n", 0}}' latlonlsm > lsm_value
   fi
  else
   if [ $RLONMIN -gt $RLONMAX ] ; then
    awk '{if ($1>'$RLATMIN' && $1<='$RLATMAX' && ( $2>='$RLONMIN' || $2<='$RLONMAX' ) ) {printf "%%9.7f\n", $3} else {printf "%%9.7f\n", 0}}' latlonlsm >lsm_value
   else
    awk '{if ($1>'$RLATMIN' && $1<='$RLATMAX' && $2>='$RLONMIN' && $2<='$RLONMAX') {printf "%%9.7f\n", $3} else {printf "%%9.7f\n", 0}}' latlonlsm >lsm_value
   fi
  fi
  echo "set values={" >filter_rule
  awk '{print $1,","}' lsm_value>tmp
  sed "$NPOINTSET s/,/}; write ;/" tmp >> filter_rule
  grib_filter -o ${SUBSETFILE}.subset filter_rule ${SUBSETFILE}
  rm -rf filter_rule tmp lsm_value latlonlsm
  mv ${SUBSETFILE}.subset ${SUBSETFILE}
fi

#grib_set -s dataDate=${init_date} ${xdata_dir}/${resol}l_2/lsmoro tmp.grb
#/fws1/lb/user/nag/bin/scin -i /home/rd/rdx/data/climate_new/generated_data/lsm -o tmp.grb -m nearest -l 0.0083333/0.0083333  -a 48/5/43/10

#grib_copy -w shortName=lsm tmp.grb lsm_T$resol.grib
#rm -f tmp.grb 
#grib_set -s dataDate=${init_date} ${xdata_dir}/${resol}l_2/clake tmp.grb
#grib_copy -w shortName=cl tmp.grb clake_T$resol.grib
#rm -f tmp.grb 


nlats=`grib_ls -x -p Nj lsm_T$resol.grib | head -n3 | tail -n1`
npoints=`grib_ls -x -p numberOfValues lsm_T$resol.grib | head -n3 | tail -n1`

# create netcdf info file (no data inside )
cat > info.cdl << EOF
netcdf info {
dimensions:
        x    = $npoints ;  // all points
        nlat = $nlats   ; 
        corners = 4 ; 
variables:
        float lsm(x) ;
          lsm:long_name = "land sea mask" ;
          lsm:units = "0-1" ;
        float cl(x) ;
          cl:long_name= " lake mask";
          cl:units = "0-1" ;
        float lon(x) ;
          lon:long_name = "longitude" ;
          lon:units = "degrees_east" ;
        float lat(x) ;
          lat:long_name = "latitude" ;
          lat:units = "degrees_north" ;
        float lats(nlat);
          lats:long_name = " latitude points in grid";
          lats:units = " degrees_north";
        int nlons(nlat);
          nlons:long_name = " Number of points along a paralel";
          nlons:units = " - ";
        float xcorners(corners,x);
          xcorners:long_name = " x coord. of each gridbox counterclockside ";
          xcorners:units = "degrees_north" ;
        float ycorners(corners,x);
          ycorners:long_name = " y coord. of each gridbox counterclockside ";
          ycorners:units = "degrees_east" ;
}
EOF

ncgen -o info_N$resol.nc info.cdl
rm -f info.cdl 

# create_grid_info.F90
cat > input.nam << EOF
&INPUT
LSM_FILE='lsm_T$resol.grib'
CLAKE_FILE='clake_T$resol.grib'
NETCDF_FILE='info_N$resol.nc'
/
EOF

${BINS}/create_grid_info
ls -rtl

rm -f input.nam

# move stuff to climdir 
if [ -f ${climdir}/lsm_T$resol.grib ] ; then rm -rf ${climdir}/lsm_T$resol.grib ; fi
if [ -f ${climdir}/clake_T$resol.grib ] ; then rm -rf ${climdir}/clake_T$resol.grib ; fi
if [ -f ${climdir}/info_T$resol.nc ] ; then rm -rf ${climdir}/info_T$resol.nc ; fi
mv info_N$resol.nc ${climdir}/info_T$resol.nc

# create input namelist - define working points and area ! 
cat > input.nam <<EOF
&NAMGP
LLAND=$LLAND
LLAKE=$LLAKE
LOCEAN=$LOCEAN
RFRACMIN_LAKE=$RFRACMIN_LAKE
RLATMIN=$RLATMIN
RLATMAX=$RLATMAX
RLONMIN=$RLONMIN
RLONMAX=$RLONMAX
/
&NAMFP
INFO_FILE='${climdir}/info_T${resol}.nc'
/
EOF
# find number of points in the run 
 npoints=` ${BINS}/find_points `
 echo $npoints

function create_cdl {
 
np=$1

cat > soilinit.cdl <<EOF
netcdf soilinit {
dimensions:
        nlevs = 4 ;
        x = $np ;
variables:
	int x(x);
               x:long_name ="T${resol} grid point";
               x:units="-";
        double lat(x);
               lat:long_name = "latitude";
               lat:units = "-" ;
        double lon(x) ;
               lon:long_name = "longidude" ;
               lon:units = "-" ;
        float  SoilTemp(nlevs,x);
               SoilTemp:long_name = "Soil Temperature";
               SoilTemp:units = "K";
        float  icetemp(nlevs,x);
               icetemp:long_name = "icetemp";
               icetemp:units = "K";
        float  SoilMoist(nlevs,x);
               SoilMoist:long_name = "SoilMoist";
               SoilMoist:units = "m3/m3";
        float  SWE(x);
               SWE:long_name = "SWE";
               SWE:units = "kg/m2";
        float  snowdens(x);
               snowdens:long_name = "snowdens";
               snowdens:units = "kg/m3";
        float  SAlbedo(x);
               SAlbedo:long_name = "SAlbedo";
               SAlbedo:units = "0-1";
        float  SnowT(x);
               SnowT:long_name = "SnowT";
               SnowT:units = "K";
        float  CanopInt(x);
               CanopInt:long_name = "CanopInt";
               CanopInt:units = "kg/m2";
        float  AvgSurfT(x);
               AvgSurfT:long_name = "AvgSurfT";
               AvgSurfT:units = "K";
        float  TLICE(x);
               TLICE:long_name = "lake ice temperature";
               TLICE:units = "K";
        float  TLMNW(x);
               TLMNW:long_name = "lake mean water temperature";
               TLMNW:units = "K";
        float  TLWML(x);
               TLWML:long_name = "lake mixed layer temperature";
               TLWML:units = "K";
        float  TLBOT(x);
               TLBOT:long_name = "lake bottom temperature";
               TLBOT:units = "K";
        float  TLSF(x);
               TLSF:long_name = "lake temperature shape factor";
               TLSF:units = "K";
        float  HLICE(x);
               HLICE:long_name = "lake ice thickness ";
               HLICE:units = "K";
        float  HLML(x);
               HLML:long_name = "lake mixed layer thickness";
               HLML:units = "K";
}
EOF

cat > surfclim.cdl << EOF
netcdf surfclim {
dimensions:
        month = 12 ;
        x = $np ;
variables:
	int x(x);
               x:long_name ="T${resol} grid point ";
               x:units="-";
        double lat(x);
               lat:long_name = "latitude";
               lat:units = "-" ;
        double lon(x) ;
               lon:long_name = "longidude" ;
               lon:units = "-" ;
        float  Mask(x) ;
               Mask:long_name = "Mask" ;
               Mask:units = "-" ;
        float  Malbedo(month,x) ;
               Malbedo:long_name = "Monthly albedo" ;
               Malbedo:units = "-" ;
        float  Mlail(month,x) ;
               Mlail:long_name = "Monthly LAI low vegetation" ;
               Mlail:units = "-" ;
        float  Mlaih(month,x) ;
               Mlaih:long_name = "Monthly LAI high vegetation" ;
               Mlaih:units = "-" ;
        float  z0m(x) ;
               z0m:long_name = "Surface roughness" ;
               z0m:units = "m" ;
        float  lz0h(x) ;
               lz0h:long_name = "log surface roughness length for heat" ;
               lz0h:units = "-" ;
        float  landsea(x) ;
               landsea:long_name = "Land Sea Mask" ;
               landsea:units = "-" ;
        float  geopot(x) ;
               geopot:long_name = "Geopotential (at the surface = orography)" ;
               geopot:units = "m**2 s**-2" ;
        float  cvl(x) ;
               cvl:long_name = "low vegetation cover" ;
               cvl:units = "-" ;
        float  cvh(x) ;
               cvh:long_name = "hight vegetation cover" ;
               cvh:units = "-" ;
        float  tvl(x) ;
               tvl:long_name = "type of low vegetation" ;
               tvl:units = "-" ;
        float  tvh(x) ;
               tvh:long_name = "type of hight vegetation" ;
               tvh:units = "-" ;
        float  sotype(x) ;
               sotype:long_name = "soil type" ;
               sotype:units = "-" ;
        float  sdor(x) ;
               sdor:long_name = "Standard deviation of orography";
               sdor:units = "-";
        float  sst(x) ;
               sst:long_name = "sea surface temperature ";
               sst:units = "-";
        float  seaice(x);
               seaice:long_name = " sea ice mask";
               seaice:units = "-";
        float  LDEPTH(x);
               LDEPTH:long_name ="Lake Depth";
               LDEPTH:units = "m";
        float  CLAKE(x);
               CLAKE:long_name ="LAKE COVER ";
               CLAKE:units = "0-1";
}
EOF
}

create_cdl $npoints 
ncgen -b soilinit.cdl
ncgen -b surfclim.cdl 
mv soilinit.nc surfinit.nc
# mv surfclim.nc surfclim.nc 

rm -f soilinit.cdl surfclim.cdl

#============================================================================
# get and transform the clim files in netcdf 
#rcp c1a:${xdata_dir}/${resol}l_2/lsmoro SURFCLIM.grb; chmod +w SURFCLIM.grb
#rcp c1a:${xdata_dir}/${resol}l_2/clake  clake
#grib_copy -w shortName=cl clake tmp; cat tmp >> SURFCLIM.grb; rm -f clake tmp
cat lsm_T$resol.grib oro_T$resol.grib > SURFCLIM.grb 
cat clake_T$resol.grib >>SURFCLIM.grb

rcp c1a:${xdata_dir}/${resol}l_2/sfc sfc
cat sfc  >> SURFCLIM.grb; rm -f sfc 
rcp c1a:${xdata_dir}/${resol}l_2/slt slt
cat slt  >> SURFCLIM.grb; rm -f slt 
rcp c1a:${xdata_dir}/${resol}l_2/month_alb month_alb 
rcp c1a:${xdata_dir}/${resol}l_2/month_laih month_laih
rcp c1a:${xdata_dir}/${resol}l_2/month_lail month_lail

if [[ "${XDATA_CLIM}" == "climate" ]] ; then
#Align year of climate files (needed only for old climate files
 grib_set -s dataDate=${init_date} SURFCLIM.grb tmp.grb ; mv tmp.grb SURFCLIM.grb
 touch month_alb_dated
 touch month_laih_dated
 touch month_lail_dated
 for mm in 01 02 03 04 05 06 07 08 09 10 11 12 ; do
# 
  grib_copy -w shortName=al,dataDate=1996${mm}01 month_alb tmp.grb
  grib_set -s dataDate=${yyyy}${mm}15 tmp.grb tmp1.grb ; mv tmp1.grb tmp.grb 
  cat month_alb_dated tmp.grb >> tmp2.grb ; mv tmp2.grb month_alb_dated ; rm -f tmp.grb
#
  grib_copy -w shortName=lai_hv,dataDate=9999${mm}15 month_laih tmp.grb 
  grib_set -s dataDate=${yyyy}${mm}15 tmp.grb tmp1.grb ; mv tmp1.grb tmp.grb 
  cat month_laih_dated tmp.grb >> tmp2.grb ; mv tmp2.grb month_laih_dated ; rm -f tmp.grb
#
  grib_copy -w shortName=lai_lv,dataDate=9999${mm}15 month_lail tmp.grb 
  grib_set -s dataDate=${yyyy}${mm}15 tmp.grb tmp1.grb ; mv tmp1.grb tmp.grb 
  cat month_lail_dated tmp.grb >> tmp2.grb ; mv tmp2.grb month_lail_dated ; rm -f tmp.grb
 done
 mv month_alb_dated month_alb
 mv month_laih_dated month_laih
 mv month_lail_dated month_lail
fi

#Convert to GRIB1 for CDO compatibility
grib_set -s editionNumber=1 SURFCLIM.grb tmp.grb ; mv tmp.grb SURFCLIM.grb
grib_set -s editionNumber=1 month_alb tmp.grb ; mv tmp.grb month_alb
grib_set -s editionNumber=1 month_lail tmp.grb ; mv tmp.grb month_lail
grib_set -s editionNumber=1 month_laih tmp.grb ; mv tmp.grb month_laih

cdo -t ecmwf -f nc copy SURFCLIM.grb clim
cdo -t ecmwf -f nc copy month_alb clim_al
cdo -t ecmwf -f nc copy month_lail clim_lail
cdo -t ecmwf -f nc copy month_laih clim_laih

ncrename -O -v var66,LAIL clim_lail
ncrename -O -v var67,LAIH clim_laih
ncwa -a time clim clim2
ncrename -v time,time2 clim2 
ncks -A clim2 clim_al 
ncks -A clim_lail clim_al 
ncks -A clim_laih clim_al 

mv clim_al surfclim_all.nc
rm -f clim clim2 clim_all clim_lail clim_laih SURFCLIM.grb sfc slt month_alb month_laih month_lail 

ncks -A -v lat ${climdir}/info_T${resol}.nc surfclim_all.nc
ncks -A -v lon ${climdir}/info_T${resol}.nc surfclim_all.nc
#============================================================================
# get and transform the init files in netcdf 
if [[ $INTERPOLATION == MARS ]] ; then
# MARS interpolation
 cat > bar << EOF
 retrieve, stream=oper, class=$class, expver=$expver, date=$init_date,
 time=00,  step=00, type=an, repres=gg, levtype=sfc, grid=$ogrid, gaussian=reduced,
 param=SWVL1/SWVL2/SWVL3/SWVL4/ISTL1/ISTL2/ISTL3/ISTL4/STL1/STL2/STL3/STL4/SKT/ASN/RSN/SD/TSN/SRC/CI,
 target="init.grb"
EOF
$MARS_CMD < bar >out_mars

# Add lake initial conditions TLWML HLML TLBOT TLMNW TLSF TLICE HLICE
#grib_copy -w indicatorOfParameter=139 init.grb tmp1.grb
#grib_copy -w indicatorOfParameter=31 init.grb tmp2.grb
#cat > bar << EOF
#read, source="tmp1.grb", fieldset=stl1
#read, source="tmp2.grb", fieldset=ci
#compute, formula="max(stl1,273.15)",fieldset=watertemp
#compute, formula="min(stl1,273.15)",fieldset=icetemp
#compute, formula="ci",fieldset=icedepth
#compute, formula="ci*0+10.",fieldset=mldepth
#compute, formula="ci*0+0.7",fieldset=lsf
#write, fieldset=watertemp, target=watertemp.grb
#write, fieldset=icetemp, target=icetemp.grb
#write, fieldset=icedepth, target=icedepth.grb
#write, fieldset=mldepth, target=mldepth.grb
#write, fieldset=lsf, target=lsf.grb
#EOF
#
# mars < bar >out_mars
# 
# grib_set -s setBitsPerValue=16,indicatorOfParameter=8,table2Version=228 watertemp.grb TLWML.grb
# grib_set -s setBitsPerValue=16,indicatorOfParameter=9,table2Version=228 mldepth.grb HLML.grb
# grib_set -s setBitsPerValue=16,indicatorOfParameter=10,table2Version=228 watertemp.grb TLBOT.grb
# grib_set -s setBitsPerValue=16,indicatorOfParameter=11,table2Version=228 watertemp.grb TLMNW.grb
# grib_set -s setBitsPerValue=16,indicatorOfParameter=12,table2Version=228 lsf.grb TLSF.grb
# grib_set -s setBitsPerValue=16,indicatorOfParameter=13,table2Version=228 icetemp.grb TLICE.grb
# grib_set -s setBitsPerValue=16,indicatorOfParameter=14,table2Version=228 icedepth.grb HLICE.grb
# 
# cat TLWML.grb HLML.grb TLBOT.grb TLMNW.grb TLSF.grb TLICE.grb HLICE.grb >> init.grb
# 
fi

if [[ $INTERPOLATION == SCIN ]] ; then
#SCIN interpolation to output resolution
 cat > bar << EOF
 retrieve, stream=oper, class=$class, expver=$expver, date=$init_date,
 time=00,  step=00, type=an, repres=gg, levtype=sfc, grid=$grid, gaussian=reduced,
 param=SWVL1/SWVL2/SWVL3/SWVL4/ISTL1/ISTL2/ISTL3/ISTL4/STL1/STL2/STL3/STL4/SKT/ASN/RSN/SD/TSN/SRC/CI,
 target="init_iniresol.grb"
EOF
 $MARS_CMD < bar >out_mars
#SCIN interpolation to output resolution

 export SCIN_LSM=/fws1/lb/user/nag/lsm/
 export SCIN_DEBUG=1
 export SCIN_NEW_AREA_FIX=1
 export SCIN_DISABLE_LSM=1
 unset SCIN_DISABLE_LSM

 /fws1/lb/user/nag/bin/scin -i init_iniresol.grb -o scin_out.grb -q 24 -m nearest -v predefined -y -g $ogrid

# /usr/local/lib/metaps/lib/scin/new/bin for ll 1km 
# /fws1/lb/user/nag/bin/scin -i init_iniresol.grb -o scin_out.grb -m nearest -l 0.0083333/0.0083333 -n 43200/21600
# lsm -o scin_out.grb -m nearest -l 0.0083333/0.0083333  -a $RLATMAX/$RLONMIN/$RLATMIN/$RLONMAX

 grib_set -s editionNumber=1 scin_out.grb init.grb
fi

cdo -t ecmwf -f nc copy init.grb init1
ncwa -a time init1 surfinit_all.nc 
ncks -A -v lat ${climdir}/info_T${resol}.nc surfinit_all.nc
ncks -A -v lon ${climdir}/info_T${resol}.nc surfinit_all.nc
rm -f init.grb init1 bar out_mars

## read grib data and write to netcdf files 
cat > input.nam <<EOF 
&NAMGP
LLAND=$LLAND
LLAKE=$LLAKE
LOCEAN=$LOCEAN
RFRACMIN_LAKE=$RFRACMIN_LAKE
RLATMIN=$RLATMIN
RLATMAX=$RLATMAX
RLONMIN=$RLONMIN
RLONMAX=$RLONMAX
/
&NAMFP
INFO_FILE='${climdir}/info_T${resol}.nc'
/
&NAMCC
LDEPTH_IN=$LDEPTH_IN
/
EOF

${BINS}/create_init_clim 

mv surfclim_all.nc $climdir/surfclim_all.nc
mv surfinit_all.nc $climdir/surfinit_all_$init_date.nc
mv input.nam $climdir/input.nam.init_clim.$exp_name
mv surfclim.nc $climdir/surfclim.nc
mv surfinit.nc $climdir/surfinit.nc

