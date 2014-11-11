ODB_F90=xlf90_r
ODB_CC=xlc_r
ODB_CXX=xlC_r
ODB_CPPFLAGS="-DRS6K -D$ARCH -D$ODB_ARCH" 
ODB_F90CPPFLAGS="-WF,-DRS6K -WF,-D$ARCH -WF,-D$ODB_ARCH  -qsuffix=cpp=F90" 
ODB_F90FLAGS="-g -O -qarch=auto -qextname -qmaxmem=-1  -qsuffix=f=f90"
ODB_CFLAGS="-g -qarch=auto -qmaxmem=-1"
ODB_CXXFLAGS="-g -O1 -rdynamic -fPIC"

LIBNETCDF="/usr/local/apps/netCDF/3.6.2"
