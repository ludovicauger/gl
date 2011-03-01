#!/bin/ksh

#PBS -l memsz_job=2000mb
#PBS -l elapstim_req=15000
#PBS -q vector
#PBS -j o
#PBS -l cpunum_job=1
#PBS -l cputim_job=14000

#PBS -v PYTHONHOME=/usr/local:/usr/local,PYTHONPATH=/usr/local/lib/python2.4

uname -a

# gnutar/gzip patch (temporary?)
DIRTOOL=${HOME}/bin
TARSX=/bin/tar
TARTOOL=${DIRTOOL}/gnutar
ZIPSX=${DIRTOOL}/gzip.SX9
ZIPTOOL=${DIRTOOL}/gzip

# running from /Scripts
BUILD=${PBS_O_WORKDIR}/..
# this directory $BUILD must contain the compiled source code as well as the datapack, the both un-tarred

export AEOLUS2B_RM=/bin/rm
export AEOLUS2B_LN=/bin/ln
export AEOLUS2B_AR=sxar

# RECL length specified in units of bytes
export F_RECLUNIT=BYTE
# message length on the stdout
export F_SYSLEN=1024

# Python's path in PATH
export PATH=/usr/local/bin:${PATH}
echo ${PATH}

[ ! -f ${TARTOOL} ] && ln -s ${TARSX} ${TARTOOL}
[ ! -f ${ZIPTOOL} ] && ln -s ${ZIPSX} ${ZIPTOOL}

cd ${BUILD}

# cleaning
make -f Makefile.aeolus cleantest

# running tests
make -f Makefile.aeolus test

[ -f ${TARTOOL} ] && rm -f ${TARTOOL}
[ -f ${ZIPTOOL} ] && rm -f ${ZIPTOOL}

/usr/local/bin/ja
