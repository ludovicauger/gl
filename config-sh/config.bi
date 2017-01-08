#
# HARMONIE system configuration for single machine setup
# For multi host setup see config.ecgate-c1a
#

# Define computer centre. 
export COMPCENTRE=SMHI

# Configuration identifier for gmkpack and util config files
export HARMONIE_CONFIG=bi

# Experiment identifier and directories
# EXP is defined when an experiment is started by "Harmonie start ..."
EXP=${EXP?"Give 'experiment' identifier EXP before running this script"}
export HM_DATA=/nobackup/smhid10/$USER/hm_home/$EXP	          # HM_DATA on main HARMONIE host
export HM_LIB=$HM_DATA/lib		                  # Directory for scripts, compiled objects, executables
export HM_EXP=$HM_DATA/$EXP

# Makeup settings
# Set MAKE_OWN_PRECOMPILED=yes if you want to make your own pre-compiled binaries.
# These will be placed in $PRECOMPILED. If $PRECOMPILED already exists, HARMONIE will be 
# built on top of PRECOMPILED's compiled binaries.
export MAKEUP=${MAKEUP-yes}
export MAKEUP_BUILD_DIR=$HM_LIB         # Directory for Makeup compilation
export MAKEUP_BUILD_GRIB_API_FLAG="-A"
export PRECOMPILED=""
export MAKE_OWN_PRECOMPILED=no

# Load misc modules
source /usr/share/Modules/init/bash
module load buildenv-intel/2015-1  
module load netcdf/4.3.2-i1501-hdf5-1.8.14
module load hdf5/1.8.14-i1501
module load grib_api/1.12.3-i1501
module load python/2.7.9-smhi-mkl-1
module load gdal/2.1.0-i1501-netcdf-4.3.2-hdf5-1.8.14

# Path to auxiliry libraries,. GRIB/BUFR/dummies
if [ "$MAKEUP" == "yes" ] ; then
   # BUFR
   export BUFR_TABLES=$HM_LIB/util/auxlibs/bufr_405/bufrtables/	# directory with BUFR tables
   # GRIBEX
   export LOCAL_DEFINITION_TEMPLATES=$HM_LIB/util/auxlibs/gribex_370/gribtemplates
   export ECMWF_LOCAL_TABLE_PATH=$HM_LIB/util/auxlibs/gribex_370/gribtables/
   # GRIB_API
   export GRIB_API=$HM_LIB/util/grib_api
   export GRIB_TEMPLATES_PATH=$GRIB_API/samples
   export GRIB_SAMPLES_PATH=$GRIB_API/samples
   export GRIB_DEFINITION_PATH=$HM_LIB/util/gl_grib_api/definitions:$GRIB_API/definitions
   export GRIB_API_INCLUDE="-I${GRIB_API}/fortran -I${GRIB_API}/src"
   export GRIB_API_LIB="-L${GRIB_API}/fortran/.libs -lgrib_api_f90 -L${GRIB_API}/src/.libs -lgrib_api"
   export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:${GRIB_API}/fortran/.libs:${GRIB_API}/src/.libs
   #ODB
   export ODB_SCRPATH=$HM_LIB/src/odb/scripts
else
   # BUFR
   export AUXLIBS=/home/harmonie/auxlibs/cy38h1
   export BUFR_TABLES=$AUXLIBS/bufrtables/
   # GRIBEX
   export LOCAL_DEFINITION_TEMPLATES=$AUXLIBS/gribtemplates
   export ECMWF_LOCAL_TABLE_PATH=$AUXLIBS/gribtables/
   # GRIB_API
   module load grib_api/1.10.4-i1214
   export GRIB_API=/software/apps/grib_api/1.10.4/i1214
   export GRIB_API_INCLUDE=-I${GRIB_API}/include
   export GRIB_API_LIB="-L${GRIB_API}/lib64 -lgrib_api_f90 -lgrib_api -ljasper"
   #ODB
   export ODB_SCRPATH=$HM_LIB/rep_src/src/odb/scripts
fi

# HDF5
##export HDF5_DIR=/software/apps/hdf5/1.8.14/i1501-impi-5.0.2.044

# Run time libraries
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$NETCDF_DIR/lib:$HDF5_DIR/lib

# GMKPACK, normally only the location of the ROOTPACK should be changed
export ROOTPACK=/nobackup/smhid9/sm_uandr/rootpack
export GMKROOT=$HM_LIB/util/gmkpack
export GMKFILE=INTEL.$HARMONIE_CONFIG
export GMKTMP=$HM_DATA/gmktmp

export NPROMA=-32

# Extract version of fortran compiler
export LIBFRT=INTEL$(ifort -V 2>&1 | cut -s -d ',' -f 2 | cut -s -d ' ' -f 3 | sed 's/\./_/g')

# Climate and satellite data location
export HM_CLDATA=/nobackup/smhid9/sm_uandr/HARMONIE/data/harmonie_climate/40h1
export JBDIR=/home/harmonie/data
export GMTED2010_INPUT_PATH=/nobackup/smhid9/sm_uandr/HARMONIE/data/harmonie_climate/GMTED
export HM_SAT_CONST=/nobackup/smhid9/sm_uandr/HARMONIE/data/sat_const/38h1

# Perl and location of Perl-Tk toolkit
export PERL_TK=perl
export PERLTKDIR= 

# svn exclude, set this empty if you also would like to syncronize the svn directories
export RSYNC_EXCLUDE='--exclude=.svn'
export SVN=svn

# Turn off DR HOOK FPE trapping on krypton
#export DR_HOOK_IGNORE_SIGNALS=8
#
export DR_HOOK=${DR_HOOK-1}
if [ $DR_HOOK -eq 1 ]; then
##  export DR_HOOK_OPT=prof
  export DR_HOOK_SHOW_PROCESS_OPTIONS=0
##  export DR_HOOK_PROFILE=drhook.prof.%d
else
  export DR_HOOK_INIT_SIGNALS=0
fi

#
#####################################################
# Customization and special settings 
# Normally you don't need to change below this line
#####################################################


# Define hosts and the location of this file on each host,
export HOST0=`hostname`
export HOST_INSTALL=0

SMSHOST=${SMSHOST-$HOST0}	# default is to run on HOST0

export HM_COMDAT=$HM_DATA/..                      # Location for common data

# Add HARMONIE directories to the path
export PATH=.:$HM_LIB/scr:$HM_LIB/msms:$HM_LIB:$GMKROOT/util:$ODB_SCRPATH:$PATH

# Utilities

# For the main unix platform
export MAKE=make
export MKDIR="mkdir -p"
export RSYNC="rsync --no-acls --inplace"
export RSH=ssh
export RCP=scp

# mini-SMS
export FULLSMS=no
export SMSMETER=${SMSMETER-$HM_LIB/msms/smsmeter}
export CDP=${CDP-$HM_LIB/msms/sms_cdp}
export JOBOUTDIR=$HM_DATA
export NPROMA=-30
export BS01PATH=/nobackup/smhid10/sm_uandr/HARMONIE/data/HIROMB
