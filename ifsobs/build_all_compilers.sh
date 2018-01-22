#!/usr/bin/ksh

# Builds ifsobs for all listed compilers (intended to be run on the Cray)
#
# Should be run from the ifsobs top level directory.

for compiler in gnu cray intel;do
    echo "Attempting to build using : $compiler"

    rm -rf build
    mkdir build
    cd build

    source ../config.sh cray $compiler
    if [[ $? -ne 0 ]]; then
       echo "Problem setting up module environment for $compiler"
       exit 1
    fi

    tch=''
    xtra=''
    [[ $compiler == "gnu" ]]   && tch='--toolchain=ecmwf-XC30-GNU'
    [[ $compiler == "cray" ]]  && xtra='-DCMAKE_Fortran_COMPILER=ftn'
    [[ $compiler == "intel" ]] && tch='--toolchain=ecmwf-XC30-Intel'

    ecbuild $tch .. $xtra
    if [[ $? -ne 0 ]]; then
      echo "Problem running ecbuild command for $compiler"
      exit 1
    fi

    make
    if [[ $? -ne 0 ]]; then
       echo "Problem running make for $compiler"
       exit 1
    fi

    make test
    if [[ $? -ne 0 ]]; then
       echo "Problem running make for $compiler"
       exit 1
    fi

    cd ..
done

