#!/bin/ksh

set -ex

which cat_dbase

cp gpsro_sample.odb cat_sample.odb

# Firsy use standard file concatentation (only works for odb2 files)
cat cat_sample.odb gpsro_sample.odb > realcat_sample.odb

# Concatenate gprso_sample.odb onto cat_sample.odb
cat_dbase -i1 gpsro_sample.odb -i2 cat_sample.odb -f1 odb2 -f2 odb2

# Check that the output from cat_dbase matches the output from actual file concatenation
odb compare cat_sample.odb realcat_sample.odb

[[ $? -eq 0 ]] && echo 'cat_dbase gave correct result :: PASSED.'

