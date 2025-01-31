#!/bin/bash
set -e

export WORKDIR=$(pwd)

#export arch=ECMWF.atos.cy46h1.intel
export arch=ECMWF.atos.intel

export INSTALL_DIR=$(pwd)/$arch

export FAPATH=/perm/deployde330/github-actions/install/cy49t2/latest

export AUXLIBS_PATH=/perm/deployde330/github-actions/install/auxlibs/latest


source ./Setenv ECMWF.atos.intel

make ARCH=$arch FAPATH=$FAPATH AUXLIBS_PATH=$AUXLIBS_PATH gl cluster -j64

tar -cvf artifact.tar -C $INSTALL_DIR .
