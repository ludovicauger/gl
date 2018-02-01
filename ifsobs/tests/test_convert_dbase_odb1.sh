#!/bin/ksh

set -ex

which convert_dbase

NPOOLS=1
DBNAME=ECMA

# Create an empty odb1 database
rm -rf ${DBNAME}.obs
mkdir ${DBNAME}.obs
cd ${DBNAME}.obs
create_ioassign -n${NPOOLS} -l ${DBNAME}

pwd
ls -altr
cd ..


# Set up environment required by odb1
export IOASSIGN=${DBNAME}.obs/IOASSIGN
export ODB_SRCPATH_ECMA=${DBNAME}.obs
export ODB_DATAPATH_ECMA=${DBNAME}.obs
export ODB_IO_METHOD=4
export ODB_IO_GRPSIZE=$NPOOLS

# Convert ascii to odb1
$mpiexec convert_dbase -i gpsro_sample.odb -o ${DBNAME} -f1 odb2 -f2 odb1

# Convert odb1 to ascii
$mpiexec convert_dbase -i ${DBNAME} -o out_sample.odb -f1 odb1 -f2 odb2

diff out_sample.odb gpsro_sample.odb
[[ $? -eq 0 ]] && echo 'odb2 file converted back to odb1 and back. Output identical to original input file :: PASSED.'

