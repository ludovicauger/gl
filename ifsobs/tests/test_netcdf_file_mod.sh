#!/bin/ksh

set -ex

which ncgen

# Generate the sample netcdf file using ncgen and sample cdl ascii file
ncgen nctest.cdl -o nctest.nc

# Run the test program on the 
test_netcdf_file_mod nctest.nc

