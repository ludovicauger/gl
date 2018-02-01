#!/bin/ksh

set -ex

which test_performance

NPOOLS=1
DBNAME=ECMA

# Unzip the sample ECMA.iasi
if [[ ! -d ECMA.iasi ]]; then
    gzip -d < ECMA.iasi.tar.gz | tar xf -
fi

# Set up environment required by odb1
export IOASSIGN=${DBNAME}.iasi/IOASSIGN
export ODB_SRCPATH_ECMA=${DBNAME}.iasi
export ODB_DATAPATH_ECMA=${DBNAME}.iasi
export ODB_IO_METHOD=4
export ODB_IO_GRPSIZE=$NPOOLS
export ODB_PERMANENT_POOLMASK=1

# Run the actual overhead performance test
test_overhead_odb1 -i ${DBNAME} -n 1000

