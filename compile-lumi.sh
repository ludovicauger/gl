#!/bin/bash
set -e

export WORKDIR=$(pwd)


source config/setenv-lumi-gnu

export arch=lumi.cy49t2.gnu

export INSTALL_DIR=$(pwd)/$arch


make ARCH=$arch  gl cluster  

#tar -cvf artifact.tar -C $INSTALL_DIR .
