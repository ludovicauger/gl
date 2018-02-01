#!/bin/ksh

set -ex

which map_dbase
which ncgen

rm -f out*odb

# Create the input netcdf file from the cdl
ncgen nc_sample_map_dbase.cdl -o nc_sample_map_dbase.nc

# Run map_dbase
map_dbase -i nc_sample_map_dbase.nc -o out.odb -f1 nc -f2 odb2 -m test_map_dbase_mapping.dat

# Check the output is as expected
odb compare test_map_dbase_output.odb out.odb
[[ $? -eq 0 ]] && echo 'Output odb2 file from map_dbase identical to sample :: PASSED.'

#map_dbase -i /perm/rd/dipl/ocean/gegy_20070801_profb_01_fdbk.nc -o out.odb -f1 nc -f2 odb2 -m ocean_mapping.dat 




