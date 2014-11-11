#!/bin/ksh

#PBS -l memsz_job=1024mb
#PBS -l elapstim_req=00:50:00
#PBS -q compile 
#PBS -j o

uname -a

# running from /Scripts
BUILD=${PBS_O_WORKDIR}/..
cd ${BUILD}

# this directory $BUILD must contain the source code, un-tarred, as well as the datapack (tar-gzipped)
export AEOLUS2B_RM=/bin/rm
export AEOLUS2B_LN=/bin/ln
export AEOLUS2B_AR=sxar

# load of the f90 current compiler
export SX_BASE_F90=/SX/opt/sxf90/inst
export PATH=${SX_BASE_F90}/bin:$PATH

# mpi=mpi or mpi=
mpi=
export AEOLUS2B_F90=sx${mpi}f90
export AEOLUS2B_SHLINK=sx${mpi}f90
export AEOLUS2B_F77=sx${mpi}f90
export AEOLUS2B_LINK=sx${mpi}f90
export AEOLUS2B_CC=sx${mpi}c++
export AEOLUS2B_CLINK=sx${mpi}c++

# various cleaning
chmod u+x Scripts/Set_Permissions
./Scripts/Set_Permissions
./Scripts/use_simple_xml.sc
./Set_Makeoptions.sc
make -f Makefile.aeolus cleansystemsettings
./Scripts/use_simple_xml.sc
./Scripts/Set_Systemsettings.sc
./Scripts/install_binary_datapack.sc
make -f Makefile.aeolus clean

# compilation
sxf90 -V
sxc++ -V
make -f Makefile.aeolus

chmod -x Scripts/*.sc.o*
 
/usr/local/bin/ja
