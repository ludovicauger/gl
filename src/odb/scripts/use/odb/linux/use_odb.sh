ODB_F90=pgf90
ODB_CC=gcc
ODB_CXX=g++
ODB_CPPFLAGS="-D$ARCH -D$ODB_ARCH -DLITTLE" 
ODB_F90CPPFLAGS="-D$ARCH -D$ODB_ARCH -DLITTLE" 
ODB_F90FLAGS="-mp -g -O1 -Ktrap=fp -DLINUX -byteswapio -fPIC -Wl,-export-dynamic -Wl,--allow-shlib-undefined"
ODB_CFLAGS="-g -O0 -rdynamic -fPIC"
ODB_CXXFLAGS="-g -O1 -rdynamic -fPIC"
LIBNETCDF="/usr/local/apps/netCDF/3.6.2"

ODB_LD_SHARED="$ODB_CC -shared"
