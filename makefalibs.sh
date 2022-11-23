#!/bin/bash
# 
# Name:		makefalibs.sh
# Author:	Conor Daly
# Email:	conor.daly@met.i
#
# Purpose:	Build the harmonie libraries necessary for FA support in the gl software
#
# Date:		29-April-2021
#
# License:	GPL V2.0 or any later version
#

ARCH=redhat7.gfortran.openmpi
PROJLIST="surfex gribex ifsaux algor trans etrans mse biper mpi_serial"

# Default values
HELP=false
DOCONFIGURE=true
DOBUILD=true
DOINSTALL=true

bindir=$(dirname $0)
SRCDIR=${bindir}/../..
TGTDIR=${bindir}/../../../falibs

# Convert relative paths to absolute.
function makeAbsPath() {
	local INCPATH
	local II
	INCPATH=$1
	II=$(echo ${INCPATH} | cut -c1)
	if [ "$II" != "/" ]; then
		INCPATH=$(pwd)/${INCPATH}
	fi
    INCPATH=$(echo ${INCPATH} | sed -e "s@/\./@/@")
	echo ${INCPATH} | grep "/\.\." > /dev/null
	while [ $? -eq 0 ]; do
		INCPATH=$(echo ${INCPATH} | sed -e "s@/[^/]*/\.\.@@")
		echo ${INCPATH} | grep "/\.\." > /dev/null
	done
	echo ${INCPATH}
}

#echo "SRCDIR: $SRCDIR"
SRCDIR=$(makeAbsPath $SRCDIR)
#echo "SRCDIR: $SRCDIR"
#echo "TGTDIR: $TGTDIR"
TGTDIR=$(makeAbsPath $TGTDIR)
#echo "TGTDIR: $TGTDIR"

function usage() {
cat << USAGE

Usage:	$0 [-s <Harmonie/dir>] [-t <falibs/dir>] [-a (<ARCH> | help)] -P ["<lib1> [<lib2>]"] [-bci]
        $0 help [<ARCH>]
        $0 -h

	Builds the libraries and files necessary for FA support in gl and
	installs them in <falibs/dir>.

    -s This specifies the path to the Harmonie sources.
            current: $SRCDIR

    -t Specifies the path to install the libs.
            current: $TGTDIR

    -P Replace the PROJ list with "<lib1> <lib2>..."
            current: ${PROJLIST}

    -a <ARCH> specifies the harmonie build architecture 
            current: $ARCH
            Use 'help' to list available architectures

    -c Just configure, do not build     or install
    -b Just build,     do not configure or install
    -i Just install,   do not configure or build

    -h Show this help

	Once installed, to build gl, you should source the environment
	from ${TGTDIR}/env thus:

		source ${TGTDIR}/env

	You need a suitable eccodes and mpi installation 

USAGE
}

# Display the available architectures
function displayArch() {
    HARMONIE_MAKEUP=${SRCDIR}/util/makeup
	echo 
	if [ $# -eq 1 ]; then
		echo "Architecture for config.$1"
		echo
		ls ${HARMONIE_MAKEUP}/config.$1
		echo
		head ${HARMONIE_MAKEUP}/config.$1 | grep '#'
	else
		echo "Available architectures"
		echo
		basename -a $(ls ${HARMONIE_MAKEUP}/config.* | grep -v ".mk$") | cut -f2- -d.
        echo
        echo "Do '$0 help <ARCH>' for info about a specific architecture"
	fi
	echo
}

CWD=$(pwd)

while [ $# -gt 0 ]; do
    case "$1" in
        -a)
            ARCH=$2
            # ARCH == help
            if [ "$ARCH" == "help" ]; then
                if [ $# -ge 3 ]; then
                    displayArch $3
                else
                    displayArch
                fi
                exit
            fi
            shift;shift
        ;;
        -b)
            BUILD_ONLY=true
            DOCONFIGURE=false
            DOINSTALL=false
            shift
        ;;
        -c)
            CONFIG_ONLY=true
            DOBUILD=false
            DOINSTALL=false
            shift
        ;;
        -i)
            INSTALL_ONLY=true
            DOCONFIGURE=false
            DOBUILD=false
            shift
        ;;
        -h)
            HELP=true
            shift
        ;;
        help)
            if [ $# -ge 2 ]; then
                displayArch $2
            else
                displayArch
            fi
            exit
        ;;
        -P)
            PROJLIST="${2}"
            shift;shift
        ;;
        -s)
            SRCDIR=$(makeAbsPath $2)
            shift;shift
        ;;
        -t)
            TGTDIR=$(makeAbsPath $2)
            shift;shift
        ;;
        *)
            echo "Unrecognised arg: $1"
            echo
            usage
            exit
        ;;
    esac
done

if [ "$HELP" == "true" ]; then
    usage
    exit
fi

# Harmonie environment stuff
HARMONIE_SRC=${SRCDIR}/src
HARMONIE_MAKEUP=${SRCDIR}/util/makeup
CONFIG=config.${ARCH}

cd $HARMONIE_SRC

# Configure step
if [ "$DOCONFIGURE" == "true" ]; then
    pwd
    $HARMONIE_MAKEUP/configure -c -d $HARMONIE_MAKEUP/${CONFIG}
    echo
    echo "Configure complete."
fi

if [ "$DOBUILD" == "true" ]; then
    pwd
    # Build (-i says don't stop on error)  PROJ= builds only PROJLIST
    echo "make PROJ=\"$PROJLIST\" buildlibs"
    make PROJ="$PROJLIST" buildlibs

    # Clean out the 'gl' directory or it won't build standalone later
    find ${bindir} -name '.Makefile*' | xargs rm
    echo
    echo "Build complete."
fi

if [ "$DOINSTALL" == "true" ]; then
    pwd

    mkdir -p ${TGTDIR}/lib
    if [ $? -ne 0 ]; then
        echo
        echo "Error"
        exit 1
    fi
    mkdir -p ${TGTDIR}/.modpath

    # Copy the required header and module files to TGTDIR
    tar cf - \
             biper/interface/etibihie.h biper/interface/fpbipere.h \
             trans/interface/setup_trans0.h \
             etrans/interface/edir_trans.h etrans/interface/einv_trans.h \
             etrans/interface/esetup_trans.h etrans/interface/etrans_end.h \
             etrans/interface/etrans_inq.h \
             ifsaux/module/fa_mod.mod ifsaux/module/lfimod.mod \
             ifsaux/module/lfi_precision.mod ifsaux/module/parkind1.mod \
             ifsaux/module/yomgstats.mod \
             surfex/module/modi_handle_err.mod surfex/SURFEX/modd_surf_par.mod \
             | tar xC ${TGTDIR}

    # Create the required links to module files
    cd ${TGTDIR}/.modpath
    ln -sf ../ifsaux/module/*.mod .
    ln -sf ../surfex/module/*.mod .
    ln -sf ../surfex/SURFEX/*.mod .

    cd ${HARMONIE_SRC}/../install/lib

    # Copy the compiled libraries to TGTDIR/lib
    cp \
       libalgor.a \
       libbiper.a \
       libetrans.a \
       libgribex.a \
       libifsaux.a \
       libmpi_serial.a \
       libmse.a \
       libtrans.a \
       ${TGTDIR}/lib/

    echo "export ALADINFLAG=-DALADIN" > ${TGTDIR}/env
    echo "export FAPATH=${TGTDIR}" >> ${TGTDIR}/env

    cat > ${TGTDIR}/README << READMEE 

	This directory contains the libraries and files necessary for FA support in gl.

	To build gl, you should source the environment thus:

		source ${TGTDIR}/env

READMEE
    echo
    echo "Install complete."
fi

cd ${CWD}
