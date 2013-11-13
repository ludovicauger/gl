#!/bin/sh 
#
# Script to generate executable for offline model
#

set -x

module load fortran
module load netcdf

if [ -r ${BINS}/osmMASTER ];then
  rm -rf ${BINS}/osmMASTER
fi
all=yes
LIBS="surf/offline/util \
             surf/offline/ifsaux/module \
             surf/module \
             surf/external \
             surf/offline/module \
             surf/offline/phys_ec \
             surf/offline/setup \
             surf/offline/driver" \
	     
if [ $all == "yes" ]; then
  for LIB in $LIBS
  do
    \rm -f $TMPDIR/$LIB/*.o $TMPDIR/$LIB/*.a
  done
  \rm -f $TMPDIR/surf/offline/*.o $TMPDIR/surf/offline/*.a
fi

for LIB in $LIBS
do
  cd $TMPDIR/$LIB
  echo "*************" $LIB
  pwd
  make
  if [ $? != 0 ];then
    exit 1
  fi
done
cd $TMPDIR/surf/offline
make

if [ -r $TMPDIR/surf/offline/a.out ]; then
 echo "Compilation OK!  Executable created: "${BINS}/osmMASTER
 mv $TMPDIR/surf/offline/a.out $BINS/osmMASTER
else
 echo "Problems during Compilation. Executable not created."
fi

echo "Creating auxiliary binaries .... "

FC=xlf90_r

sources=${TMPDIR}/surf/offline/util
for ffile in create_init_clim create_grid_info conv_forcing find_points convNetcdf2Grib
do
  ${FC} -o ${BINS}/${ffile} -O3 ${sources}/${ffile}.F90 $NETCDF_INCLUDE $NETCDF_LIB $GRIB_API_INCLUDE $GRIB_API_LIB
done
