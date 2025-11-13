#!/bin/bash
set -e

export WORKDIR=$(pwd)


#source config/setenv-belenos-MF-intel
source /scratch/work/auger/DEODEIAL/IAL/cmake/config/MF.belenos/setenv.Intel

export arch=MF.belenos.cy49t2.intel

export INSTALL_DIR=$(pwd)/$arch


make ARCH=$arch  gl cluster 

#tar -cvf artifact.tar -C $INSTALL_DIR .
