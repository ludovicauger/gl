#!/bin/ksh

set -ex

which filter_dbase

# Filter for single seqno
filter_dbase -i gpsro_sample.odb -o filter_out.odb -f1 odb2 -f2 odb2 -w "seqno@hdr == 8973215"

# Use standard odb sql based filtering
odb sql "select * where seqno == 8973215" -i gpsro_sample.odb -o filter_out2.odb -f odb

diff filter_out.odb filter_out2.odb
[[ $? -eq 0 ]] && echo 'filter_dbase gave correct result :: PASSED.'

