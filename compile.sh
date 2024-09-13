#!/bin/bash
set -e

export WORKDIR=$(pwd)

#export arch=ECMWF.atos.cy46h1.intel
export arch=ECMWF.atos.intel

export INSTALL_DIR=$(pwd)/$arch

export FAPATH=/perm/deployde330/github-actions/install/cy48t3-v1.1.1/install

export AUXLIBS_PATH=/perm/deployde330/github-actions/install/auxlibs-v1.0.0 


source ./Setenv ECMWF.atos.intel

make ARCH=$arch FAPATH=$FAPATH AUXLIBS_PATH=$AUXLIBS_PATH gl cluster -j64

tar -cvf artifact.tar -C $INSTALL_DIR .
