#!/bin/ksh

set -ex

which test_cope_demo

NPOOLS=48
DBNAME=ECMA

# Create an empty odb1 database
rm -rf ${DBNAME}.cope
mkdir ${DBNAME}.cope
cd ${DBNAME}.cope
create_ioassign -n${NPOOLS} -l ${DBNAME}

pwd
cd ..

# Set up environment required by odb1
export IOASSIGN=${DBNAME}.cope/IOASSIGN
export ODB_SRCPATH_ECMA=${DBNAME}.cope
export ODB_DATAPATH_ECMA=${DBNAME}.cope
export ODB_IO_METHOD=4
export ODB_IO_GRPSIZE=$NPOOLS

# Populate ODB server with data
odb ecml test_cope_populate_server.ecml

export DHSHOME=dhshome
[[ -d $DHSHOME ]] || mkdir $DHSHOME

# Set up the config file
echo "reportype   groupid" > config.dat
odb sql -T --no_alignment "select distinct reportype, groupid where reportype not in (11001)" -i iasi_sample.odb >> config.dat

# Convert ascii to odb1
$mpiexec test_cope_demo $NPOOLS 20150507 12 config.dat 

