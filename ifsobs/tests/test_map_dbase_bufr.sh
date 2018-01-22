#!/bin/ksh

set -ex

which map_dbase

rm -f bufr*odb

# Run map_dbase
map_dbase -i synop_multi.bufr -o bufr.odb -f1 bufr -f2 odb2 -m test_map_dbase_bufr_mapping.dat

# Check the output is as expected
odb compare test_map_dbase_bufr_output.odb bufr.odb
[[ $? -eq 0 ]] && echo 'Output odb2 file from map_dbase bufr identical to sample :: PASSED.'

