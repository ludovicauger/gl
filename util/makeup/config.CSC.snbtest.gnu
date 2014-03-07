# File: config.CSC.snbtest.gnu (CSC's Sandy Bridge test machine, 16-cores, 2.7GHz)
#
# GNU-compiler (4.7.0)
#
# Issue the following commands:
#
# % module purge
# % module load gcc/4.7.0 openmpi-gcc-x86_64
# % module -l list
# - Package -----------------------------+- Versions -+- Last mod. ------
# Currently Loaded Modulefiles:
# gcc/4.7.0                                            2012/03/23 15:41:28
# openmpi-gcc-x86_64                                   2012/05/04 14:15:27
#
# % nohup util/makeup/configure -cAd config.CSC.snbtest.gnu >config.logfile 2>&1 &
# % tail -f config.logfile
# % cd src
# % nohup make >logfile 2>&1 &
# % tail -f logfile
#

NETCDF_DIR=/home/sbs/CDF/GNU/netcdf-4.1.3/install
NETCDFINC=/home/sbs/CDF/GNU/netcdf-4.1.3/install/include

#NETCDFINC=$(NETCDF_DIR)/include
#NETCDFINC=$(NETCDF_DIR)/include:$(HDF5_DIR)/include

BYTESWAPIO=-fconvert=big-endian

MOD=mod

#FOPT=-O3 -ftree-vectorize -fbacktrace -fno-second-underscore
FOPT=-O2 -fbacktrace -fno-second-underscore
#FOPT=-O2 -mavx -ftree-vectorize -fbacktrace -fno-second-underscore

COPT=-O2 -rdynamic

DEFS=-DLINUX -DCNL -DLITTLE -DLITTLE_ENDIAN -DHIGHRES -DADDRESS64 -DPOINTER_64 -D_ABI64 -DBLAS -DSTATIC_LINKING -DNO_CURSES -DFA=fa -DLFI=lfi -DARO=aro -DOL=ol -DASC=asc -DTXT=txt     

DEFS += -DUSE_SAMIO

CC=mpicc -m64 -g -fopenmp
CCFLAGS=$(COPT) $(DEFS)
#CCFLAGS += -DBFDLIB

FC=mpif90 -m64 -g -fopenmp
FCFLAGS=$(FOPT) $(DEFS) $(BYTESWAPIO)

FCFREE=-ffree-form
FCFIXED=-ffixed-form
AUTODBL=-fdefault-real-8 -fdefault-double-8 -DREAL_8

#LIBDISK=/dev/shm/$(USER)

LD=$(FC)
LDFLAGS=-Wl,--as-needed -rdynamic -Wl,-M -Wl,-export-dynamic -fbacktrace -fconvert=big-endian -ffast-math

SYSLIBS=$(GRIB_API_LIB) 
SYSLIBS += -L$(NETCDF_DIR)/lib -lnetcdff -lnetcdf
#SYSLIBS += -L$(HDF5_DIR)/lib -lhdf5

# BLAS + LAPACK via MKL
MKLROOT=/opt/intel/composer_xe_2011_sp1.7.256/mkl
INTEL_MKL=$(MKLROOT)/lib/intel64
SYSLIBS += -L$(INTEL_MKL) -Wl,-rpath,$(INTEL_MKL) -lmkl_intel_lp64 -lmkl_sequential -lmkl_core

BUILD_BINUTILS=no
#BINUTILS_ROOT=$(INSTALL_DIR)/gnu
#SYSLIBS += -L$(BINUTILS_ROOT)/bfd -lbfd
#SYSLIBS += -L$(BINUTILS_ROOT)/libiberty -liberty
#SYSLIBS += -lz

RANLIB=ls -l

PRESEARCH=-Wl,--start-group
POSTSEARCH=-Wl,--end-group

INCLDIRS=$(GRIB_API_INCLUDE)

MPIDIR=/opt/openmpi-gcc/include

YACCLEX_LIBS=-lm

LDCC=gcc -O2 -DLINUX

# util/auxlibs/{rgb, gribex, bufr}

RGB_FCFLAGS=$(AUTODBL) $(BYTESWAPIO)
RGB_CCFLAGS=

GRIBEX_FCFLAGS=$(AUTODBL) $(BYTESWAPIO) -DUSE_NO_POINTERS -DPOINTER_64 -DINTEGER_IS_INT -Dlinux -DLITTLE_ENDIAN -DTABLE_PATH=\"emos\"
GRIBEX_CCFLAGS=-DPOINTER_64 -DINTEGER_IS_INT -DLITTLE_ENDIAN -DTABLE_PATH=\"emos\" -Dlinux -DFOPEN64

BUFR_FCFLAGS=$(AUTODBL) $(BYTESWAPIO) -DUSE_NO_POINTERS -DPOINTER_64 -DINTEGER_IS_INT -Dlinux -DLITTLE_ENDIAN -DTABLE_PATH=\"emos\"
BUFR_CCFLAGS=-DPOINTER_64 -DINTEGER_IS_INT -DLITTLE_ENDIAN -DTABLE_PATH=\"emos\" -Dlinux -DFOPEN64

AUXSOURCES=sources.linux

# comma-separated list of external module references
#EXTMODS=grib_api,netcdf,hdf5
EXTMODS=grib_api,netcdf

NPES=12

# Root cause for SIGFPE : compile sufpf.o w/o optimization -- also helps OpenMP -- needs 256MB STACKSIZE & OMP_STACKSIZE
sufpf.o:  FCFLAGS := $(subst -O2,-O0,$(FCFLAGS))

ifeq ($(PROJ),surfex)
init_isba_%.o: FCFLAGS := $(subst -O2,-O0,$(FCFLAGS))
init_isba_%.o:
	@touch $@
endif

