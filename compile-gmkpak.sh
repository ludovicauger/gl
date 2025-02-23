#!/bin/bash
set -e

export WORKDIR=$(pwd)

#export arch=ECMWF.atos.cy46h1.intel
export arch=lumi.cray.gmkpack

export INSTALL_DIR=$(pwd)/$arch

export FAPATH=/scratch/project_465000527/ospaniel/pack/48t3_main.87.CRAYFTN1601.x

export AUXLIBS_PATH=/scratch/project_465000527/pardalmi/auxlibs/install/ftn


source ./Setenv lumi.cray.gmkpack

make ARCH=$arch FAPATH=$FAPATH AUXLIBS_PATH=$AUXLIBS_PATH gl cluster 

#tar -cvf artifact.tar -C $INSTALL_DIR .
