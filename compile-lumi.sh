#!/bin/bash
set -e

export WORKDIR=$(pwd)


source config/setenv-lumi-cray16

export arch=lumi.cy48t3.cray

export INSTALL_DIR=$(pwd)/$arch


make ARCH=$arch  gl cluster  

#tar -cvf artifact.tar -C $INSTALL_DIR .
