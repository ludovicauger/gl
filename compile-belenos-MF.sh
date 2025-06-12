#!/bin/bash
set -e

export WORKDIR=$(pwd)


source config/setenv.belenos

export arch=MF.belenos.cy49t2.intel

export INSTALL_DIR=$(pwd)/$arch


make ARCH=$arch  gl cluster FAPATH=/scratch/work/auger/permworkdir/IALlib/cy49/ AUXLIBS_PATH=/home/gmap/mrpa/auger/pkg/auxlibsgl



#tar -cvf artifact.tar -C $INSTALL_DIR .
