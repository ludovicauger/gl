#
# HARMONIE system configuration for
#          bi https://www.nsc.liu.se/systems/bi
#

# Identify and describe your system
export COMPCENTRE=SMHI

# Configuration identifier for gmkpack and util config files
export HARMONIE_CONFIG=bi

# Experiment identifier and directories
# EXP is defined when an experiment is started by "Harmonie start ..."
EXP=${EXP?"Give 'experiment' identifier EXP before running this script"}
export HM_DATA=/nobackup/smhid13/$USER/hm_home/$EXP	          # HM_DATA on main HARMONIE host
export HM_LIB=$HM_DATA/lib		                  # Directory for scripts, compiled objects, executables
export HM_EXP=$HM_DATA/$EXP

# Load modules needed
source /usr/share/Modules/init/bash
module load buildenv-intel/2015-1  
module load netcdf/4.3.2-i1501-hdf5-1.8.14
module load hdf5/1.8.14-i1501
module load grib_api/1.23.0-i1501-ecmwf
module load python/2.7.9-smhi-mkl-1
module load gdal/2.1.0-i1501-netcdf-4.3.2-hdf5-1.8.14

# Makeup settings
export MAKEUP=${MAKEUP-yes}

# Derived environment variables depending on build options
if [ "$MAKEUP" = "yes" ]; then
  export MAKEUP_BUILD_DIR=$HM_LIB                  # Build together with source code
  export MAKEUP_BUILD_GRIB_API_FLAG=""
  #export PRECOMPILED="not_used"
  #export MAKE_OWN_PRECOMPILED=no
  # Set MAKE_OWN_PRECOMPILED=yes if you want to make your own pre-compiled binaries.
  # These will be placed in $PRECOMPILED. If $PRECOMPILED already exists, HARMONIE will be 
  # built on top of PRECOMPILED's compiled binaries.
  # BUFR
  export BUFR_TABLES=$HM_LIB/util/auxlibs/bufr_405/bufrtables/                         # Directory with BUFR tables
  # GRIBEX
  export LOCAL_DEFINITION_TEMPLATES=$HM_LIB/util/auxlibs/gribex_370/gribtemplates/  # Grib tables
  export ECMWF_LOCAL_TABLE_PATH=$HM_LIB/util/auxlibs/gribex_370/gribtables/         # Grib definitions
  # GRIB_API
  export GRIB_API=$( which grib_info | xargs dirname | xargs dirname )
  export GRIB_TEMPLATES_PATH=$GRIB_API/share/grib_api/samples
  export GRIB_SAMPLES_PATH=$GRIB_API/share/grib_api/samples
  export GRIB_DEFINITION_PATH=$HM_LIB/util/gl_grib_api/definitions:$GRIB_API/share/grib_api/definitions
  export GRIB_API_INCLUDE="-I${GRIB_API}/include"
  export GRIB_API_LIB="-L${GRIB_API}/lib -lgrib_api_f90 -lgrib_api"
  export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:${GRIB_API}/lib
  # ODB
  export ODB_SCRPATH=$HM_LIB/src/odb/scripts
else
  echo "Build with GMKPACK not tested"
  exit 1 
  # BUFR
  export AUXLIBS=/home/harmonie/auxlibs/cy38h1                             # Pre-installed auxlibs
  export BUFR_TABLES=$AUXLIBS/bufrtables/                                  # Directory with BUFR tables
  # GRIBEX
  export LOCAL_DEFINITION_TEMPLATES=$AUXLIBS/gribtemplates/                # Grib tables
  export ECMWF_LOCAL_TABLE_PATH=$AUXLIBS/gribtables/                       # Grib definitions
  # GRIB_API
  module load grib_api/1.12.3-i1501
  export GRIB_API=/software/apps/grib_api/1.12.3/i1501
  export GRIB_API_INCLUDE="-I${GRIB_API}/fortran -I${GRIB_API}/src"
  export GRIB_API_LIB="-L${GRIB_API}/fortran/.libs -lgrib_api_f90 -L${GRIB_API}/src/.libs -lgrib_api"
  # ODB
  export ODB_SCRPATH=$HM_LIB/rep_src/src/odb/scripts
fi

# Run time libraries
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$NETCDF_DIR/lib:$HDF5_DIR/lib


# Extract version of fortran compiler
export LIBFRT=INTEL$(ifort -V 2>&1 | cut -s -d ',' -f 2 | cut -s -d ' ' -f 3 | sed 's/\./_/g')

# Climate and satellite data location
#
export JBDIR=/home/harmonie/data
export HM_SAT_CONST=/nobackup/smhid13/sm_uandr/HARMONIE/data/sat_const/40h1

export HM_CLDATA=/nobackup/smhid13/sm_uandr/HARMONIE/data/climate/
export E923_DATA_PATH=$HM_CLDATA/E923_DATA/38h1.1
export PGD_DATA_PATH=$HM_CLDATA/PGD
export ECOCLIMAP_DATA_PATH=$HM_CLDATA/ECOCLIMAP/40h1.2
export GMTED2010_DATA_PATH=$HM_CLDATA/GMTED2010


# svn exclude, set this empty if you also would like to syncronize the svn directories
export RSYNC_EXCLUDE='--exclude=.svn'
export SVN=svn

# Platform dependent namelist settings
export NPROMA=-32

# Disk cleaning levels. See SaniDisk.pl for the options and settings
export CLEANING_LEVEL=slow

##export SCHEDULER=ECFLOW
##export ECF_NODE=l1
##export ECF_HOST=$ECF_NODE
##export ECF_PORT=9251
export SCHEDULER=MSMS

# Define hosts and the location of this file on each host
export HOST0=${ECF_NODE-`hostname`}
export HOST_INSTALL=0

export SMSHOST=${SMSHOST-$HOST0}	# default is to run on HOST0

# Obsolescing
export HM_COMDAT=$HM_DATA/..                      # Location for common data

# Add HARMONIE directories to the path
export PATH=.:$HM_LIB/scr:$HM_LIB/msms:$HM_LIB:$ODB_SCRPATH:$PATH

# Utilities

# For the main linux platform
export MAKE=make
export MKDIR="mkdir -p"
export CPP="cpp -w" # Fewer warnings from Makeup_configure
export RSYNC="rsync --no-acls --inplace"

# For (mini-)SMS and mXCDP
export SMSMETER=${SMSMETER-$HM_LIB/msms/smsmeter}
export CDP=${CDP-$HM_LIB/msms/sms_cdp}
export JOBOUTDIR=$HM_DATA                            # directory of job stdout/stderr files
export PERL_TK=perl                                  # Perl with Tk
export PERLTKDIR=                                    # the directory of the Perl-Tk toolkit if not in perl

# GMKPACK, normally only the location of the ROOTPACK should be changed
if [ "$MAKEUP" != "yes" ]; then
  export ROOTPACK=/nobackup/smhid13/sm_uandr/rootpack
  export GMKROOT=$HM_LIB/util/gmkpack
  export HOMEPACK=$HM_DATA
  export HOMEBIN=$HM_DATA/bin
  export GMKFILE=INTEL.$HARMONIE_CONFIG
  export GMKTMP=$HM_DATA/gmktmp
  export PATH=.:$PATH:$GMKROOT/util
fi

# Directories to exclude when rsync the repository
# leave empty to keep svn functionallity
export RSYNC_EXCLUDE='--exclude=.svn'
export SVN=svn


# MAX PIDS for LISTENERS, etc.
export LISTENER_MAXPIDS=${LISTENER_MAXPIDS:-2}

# DrHook stuff
export DR_HOOK=${DR_HOOK-1}
if [ $DR_HOOK -eq 1 ]; then
  export DR_HOOK_SHOW_PROCESS_OPTIONS=0
##  export DR_HOOK_OPT=prof
##  export DR_HOOK_PROFILE=drhook.prof.%d
else
  export DR_HOOK_INIT_SIGNALS=0
fi

# Reduce amount of useless zeros at end
export EC_PROFILE_HEAP=0

# HIROMB data
export BS01PATH=/nobackup/smhid10/sm_uandr/HARMONIE/data/HIROMB
# NEMO data path
export NEMO_DATA_PATH=/nobackup/smhid10/sm_uandr/HARMONIE/data/NEMO_KRILL

# To help trap signals with SLURM
export SCRIPT_RUNNER=BG_and_Wait
