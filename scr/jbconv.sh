#!/bin/bash

. header.sh
. functions.ksh

if [ "$#" -ne "2" ]; then
  echo "Usage: $0 Vertical-levels-type climate-file"
  exit 1
else
  vlev=$1
  climfile=$2
fi

#
# Reference statistics for interpolation
# If you change this remeber to change
# the input parameters below as well
#
cd $WRK
WDIR=`hostname`$$
Workdir $WDIR

# Store the interpolated pointers
f_JBCV_INTERPOL=$f_JBCV
f_JBBAL_INTERPOL=$f_JBBAL

#
# Get source domain files and extract dimensions
#
unset f_JBCV f_JBBAL

DOMAIN=$JB_REF_DOMAIN

. include.ass

Access_lpfs -from $JBDIR/${f_JBCV}.gz  . || exit 1 
Access_lpfs -from $JBDIR/${f_JBBAL}.gz . || exit 1 
cp ${f_JBBAL}.gz stabal96.bal.gz
cp ${f_JBCV}.gz  stabal96.cv.gz
gunzip stabal96.bal.gz
gunzip stabal96.cv.gz 

 NLON_IN=$( get_domain_prop.pl NLON )
 NLAT_IN=$( get_domain_prop.pl NLAT )
EZONE_IN=$( get_domain_prop.pl EZONE )
GSIZE_IN=$( get_domain_prop.pl GSIZE )


#
# Get target domain dimensions
#

if [ ! -f $climfile ]; then
  echo "Climate file: $climfile is not found!"
  exit 1
fi

$BINDIR/domain_prop_grib_api -f -4JB $climfile  > 4jb.txt
NDLON=`grep NDLON 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
NDLAT=`grep NDGL  4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
NDLUX=`grep NDLUX 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
EDELX=`grep EDELX 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
ELONC=`grep ELONC 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
ELATC=`grep ELATC 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
ELON0=`grep ELON0 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
ELAT0=`grep ELAT0 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
ELAT1=`grep ELAT1 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
ELON1=`grep ELON1 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
ELAT2=`grep ELAT2 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
ELON2=`grep ELON2 4jb.txt | cut -d"=" -f2  | sed 's/ //g'`
NEZONE=$(( $NDLON - $NDLUX ))

case $GRID_TYPE in
     "LINEAR" )
       TRUNC=2
   ;;
     "QUADRATIC" )
       TRUNC=3
   ;;
     "CUBIC" )
       TRUNC=4
   ;;
     "CUSTOM" )
       TRUNC=2.4
   ;;
   *)
     echo "Wrong grid type"$GRID_TYPE
     exit 1
   ;;
esac


# Create namelist

cat > nl << *EOINFILE
 &namjbconv
   nlon_in    = $NLON_IN, 
   nlat_in    = $NLAT_IN,
   nezonex_in  = $EZONE_IN,
   nezoney_in  = $EZONE_IN,
   gsize_in   = $GSIZE_IN,
   nlon_out   = $NDLON, 
   nlat_out   = $NDLAT,
   nlev_out   = $vlev,
   trunc_out  = $TRUNC,
   nezonex_out = $NEZONE,
   nezoney_out = $NEZONE,
   lonc_out   = $ELONC,
   latc_out   = $ELATC,
   gsize_out  = $EDELX,
   lon1_out   = $ELON1,
   lat1_out   = $ELAT1,
   lon2_out   = $ELON2,
   lat2_out   = $ELAT2,
   lon0_out   = $ELON0,
   lat0_out   = $ELAT0,
 /
*EOINFILE

echo "jbconv called with this namelist:"
cat nl

$BINDIR/jbconv < nl || exit 1

if [ -f stabal96_out.cv -a -f stabal96_out.bal ]; then
  mv stabal96_out.cv ${HM_LIB}/const/jb_data/$f_JBCV_INTERPOL
  mv stabal96_out.bal ${HM_LIB}/const/jb_data/$f_JBBAL_INTERPOL
else
  echo "ERROR: Output structure functions not produced!"
  exit 1
fi

rm -f stabal96.cv
rm -f stabal96.bal
rm -f nl

# Normal exit
cd ..
rm -fr $WDIR
trap - 0

