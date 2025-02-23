#!/bin/bash
set -e

export WORKDIR=$(pwd)


source config/setenv-atos-ECMWF-intel

export arch=ECMWF.atos.cy49t2.intel

export INSTALL_DIR=$(pwd)/$arch


make ARCH=$arch  gl cluster 

#tar -cvf artifact.tar -C $INSTALL_DIR .
