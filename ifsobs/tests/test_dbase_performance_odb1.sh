#!/bin/ksh

which test_dbase_performance

NPOOLS=1
DBNAME=ECMA

# Create an empty odb1 database
rm -rf ${DBNAME}.obs
mkdir ${DBNAME}.obs
cd ${DBNAME}.obs
create_ioassign -n${NPOOLS} -l ${DBNAME}

pwd
cd ..

# Set up environment required by odb1
export IOASSIGN=${DBNAME}.obs/IOASSIGN
export ODB_SRCPATH_ECMA=${DBNAME}.obs
export ODB_DATAPATH_ECMA=${DBNAME}.obs
export ODB_IO_METHOD=4
export ODB_IO_GRPSIZE=$NPOOLS

# Test odb1_dbase
test_dbase_performance -o ECMA -f odb1


