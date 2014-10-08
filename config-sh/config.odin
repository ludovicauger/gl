# HARMONIE system configuration

# 1.  Identify and describe your system

export COMPCENTRE
COMPCENTRE=DMI		# computer centre
export SCRATCH
SCRATCH=/datadirs/data/$USER

# 1.0 define hosts and the location of this file on each host

# lvfs: large volatile file system, should be fast
HOST0=`hostname` export HOST0
HOST_INSTALL=0	    		# : separated list of hosts where the system will be needed
lvfshost0=$SCRATCH		# name of a large, possibly volatile, file system oh HOST 0
export HOST_INSTALL

SMSHOST=${SMSHOST-$HOST0}	# default is to run on HOST0

# 1.1 Set system hard/software

export LSERIAL NHORPH NAMLIS_E MAXFACT235711

LSERIAL=.false.		# .false. for non-vector machines, .true. for vector
NHORPH=			# vectorlength, don't use on non-vector machines
NAMLIS_E='/'			# string to end a namelist
MAXFACT235711="99,99,99,0,0"	# maximum number of factors in FFT factorization

# 1.3 Root directories of HARMONIE experiments

export HM_ARC		# mass storage system. Access by script Access_lpfs
HM_ARC=$SCRATCH/hm_arc	# Archive root, in LPFS
home=$HOME 		# home of experiments runs, in FPFS

# 2.  Set HARMONIE variables, and, if for installation, extract export system

# 2.1 HARMONIE system location

export HM_REF_FS HL_SDOC HL_DOC HL_HTML
export HARMONIE_CONFIG
export HM_CLDATA HM_CLDATA_MODE

HARMONIE_CONFIG=xt4pathscale			# GNU-make (FFLAGS, etc)
HM_REF_FS=$SCRATCH			# location of climate files directories
HL_SDOC=				# directory with (support) information
HL_DOC=https://hirlam.org/UG/HM_Documentation # HARMONIE documentation
HM_CLDATA_MODE=a+rx			# mode of the that directory
HM_CLDATA=/home/xiaohua/clim_database
HL_OPRDAT=/oprdata/hiropr/hirlam/database/tmp/  # location of conventional data
HL_SATDAT=/oprdata/hiropr/SATdata/              # location of satellite data
export HL_OPRDAT HL_SATDAT

##HL_HTML=$hm_home/hirlam-doc	# directory for html documentation

# 2.3 Experiment identifier and directories

export HM_DATA HM_EXP HM_LIB

EXP=${EXP?"Give 'experiment' identifier EXP before running this script"}
HM_DATA=$lvfshost0/hm_home/$EXP	# HM_DATA on main HARMONIE host

HM_LIB=$HM_DATA/lib		# directory for scripts, compiled objects, executables
export BUFRTAB_DIR BUFRTAB_DEV
BUFRTAB_DIR=~hiropr/fm/hirlam/data/20080129/bufrtab36       # directory with BUFR tables
BUFRTAB_DEV=~hiropr/fm/hirlam/data/20080129/bufrtab36       # directory with BUFR tables

HM_EXP=$HM_ARC/$EXP		# experiment archive directory in LPFS
hm_CMODS=$home/hm_common_mods	# user modifications to all experiments, in FPFS

export MAKEUP=no
# Set MAKE_OWN_PRECOMPILED=yes if you want to make your own pre-compiled binaries.
# These will be placed in $PRECOMPILED. If $PRECOMPILED already exists, HARMONIE will be 
# built on top of PRECOMPILED's compiled binaries.
export MAKE_OWN_PRECOMPILED=no

# 3.  Path
# ODB scripts
if [ "$MAKEUP" == "yes" ] ; then
  export ODB_SCRPATH=$HM_LIB/src/odb/scripts
else
  export ODB_SCRPATH=$HM_LIB/rep_src/src/odb/scripts
fi

export PATH

# add HARMONIE to the path

PATH=:$HM_LIB/$HARMONIE_CONFIG/bin:$HM_LIB/scr:$HM_LIB/msms:$HM_LIB:$ODB_SCRPATH:$PATH

# 4. Utilities

# 4.1 for the main unix platform

export MAKE MKDIR
MAKE=make
MKDIR="mkdir -p"

export FULLSMS
FULLSMS=no

# 4.2 For (mini-)SMS

export SMSMETER CDP
SMSMETER=${SMSMETER-$HM_LIB/msms/smsmeter}
CDP=${CDP-$HM_LIB/msms/sms_cdp}

export PERL_TK		# Perl with Tk
PERL_TK=perl
export JOBOUTDIR                # directory of job stdout/stderr files
JOBOUTDIR=$HM_DATA

# 5.  Preparative actions

# 6.  Operating system dependants

# 6.1 To run scripts


# 6.2 System libraries

export ECLIB SCILIB
ECLIB=                                     # probably never used!
SCILIB= # /usr/lib/libveclib.a  # libs with BLAS/EISPACK, white space separated
				# only used if relevant cpp define options are set

# DMICRAYLIB

module ()
{
    eval `/opt/modules/3.1.6/bin/modulecmd bash $*`
}

module load fftw/3.1.1
module switch PrgEnv-pgi PrgEnv-pathscale
module load gcc/4.2.3

# 6.3 HDF

export HDFINCLUDE HDFLIBS
# better be done in the appropriate configuration file
#  hdf=
#  HDFINCLUDE=-I$hdf/include
#  HDFLIBS="-L $hdf/lib -lmfhdf -ldf -ljpeg -lz"
#  export HDFINCLUDE HDFLIBS
   : continue

# 6.4 MPI

# export LAMHOME LAMHOSTS
# LAMHOME=${LAMHOME-/usr/people/moene/lammpi}
# PATH=$PATH:$LAMHOME/bin
# LAMHOSTS=${LAMHOSTS-$LAMHOME/boot/bhost.def}

# export MPILIB MPIINC  # this line required for MPI

# 6.5 mini-SMS

export PERLTKDIR		# the directory of the Perl-Tk toolkit
PERLTKDIR=
export JOBOUTDIR		# directory of job stdout/stderr files
JOBOUTDIR=$HM_DATA

# 6.6 Asynchronous I/O (HIRLAM Gribfile Server)

export HGS_TYPE
HGS_TYPE=NONE		# NONE,IPC,MPI

unset LANG

# 6.8 GMKPACK

export GMKROOT=$HM_LIB/util/gmkpack
export ROOTPACK=/home/xiaohua/harmonie_rootpack
export GMKFILE=$HARMONIE_CONFIG
export GMKTMP=$HM_DATA/gmktmp
export PATH=.:$GMKROOT/util:$PATH
export LIBFRT=`echo PS$(pathf90 -dumpversion | grep 3 | sed 's/\.//g')`

# 8.  Derived environment variables

# 9.  Obsolescing

export HM_COMDAT
HM_COMDAT=$HM_DATA/..

# Directories to exclude when rsync the repository
# leave empty to keep svn functionallity
export RSYNC_EXCLUDE='--exclude=.svn'

# Definition tables for grib_api
export GRIB_DEFINITION_PATH=$HM_LIB/util/gl_grib_api/definitions:$HM_LIB/util/grib_api/definitions
