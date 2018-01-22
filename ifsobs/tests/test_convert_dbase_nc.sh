#!/bin/ksh

set -ex

which convert_dbase

rm -f out*nc

$mpiexec convert_dbase -i sample.odb -o sample.nc2 -f1 odb2 -f2 netcdf

# Note: newer netcdf libraries appear to add global attributes describing lib versions; ignore this using grep -v (different behaviour on Cray/Workstation so a pragmatic solution)
ncdump sample.nc2 | grep -v NCProperties | grep -v global > sample_nc2.dump
ncdump sample.nc > sample_nc.dump 
diff --ignore-blank-lines sample_nc.dump sample_nc2.dump                      # Note: --ignore-blank-lines used to deal with different ncdump output format
[[ $? -eq 0 ]] && echo 'Output netcdf file identical to sample :: PASSED.'

$mpiexec convert_dbase -i sample.nc2 -o out.odb -f1 netcdf -f2 odb2

diff sample.odb out.odb
[[ $? -eq 0 ]] && echo 'netcdf file converted back to odb2. Output identical to original input odb2 file :: PASSED.'


