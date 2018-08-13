# File: config.FMI.cray_xc30.gnu
#
# GNU-compiler (4.8.1)
#
# Issue the following commands:
#
# source util/makeup/choose_PrgEnv.FMI.cray_xc30 gnu
# nohup util/makeup/configure -cAd config.FMI.cray_xc30.gnu >config.logfile 2>&1 &
# tail -f config.logfile
# cd src
# nohup make >logfile 2>&1 &
# tail -f logfile
#

NETCDFINC=$(NETCDF_DIR)/include:$(HDF5_DIR)/include

BYTESWAPIO=-fconvert=big-endian

MOD=mod

#FOPT=-O3 -ftree-vectorize -fbacktrace -fno-second-underscore
FOPT=-O2 -fbacktrace -fno-second-underscore
#FOPT=-O2 -mavx -ftree-vectorize -fbacktrace -fno-second-underscore

COPT=-O2 -rdynamic

CDEFS=-DLINUX -DCNL -DLITTLE -DLITTLE_ENDIAN -DHIGHRES -DADDRESS64 -DPOINTER_64 -D_ABI64 -DBLAS -DSTATIC_LINKING -DNO_CURSES
FDEFS=-DLINUX -DCNL -DLITTLE -DLITTLE_ENDIAN -DHIGHRES -DADDRESS64 -DPOINTER_64 -D_ABI64 -DBLAS -DSTATIC_LINKING -DNO_CURSES \
      -DFA=fa -DLFI=lfi -DARO=aro -DOL=ol -DASC=asc -DTXT=txt -DGRIB_API_1 -DODB_MONITOR -DUSE_HDF5 -DOLDBUFR

CC=cc -m64 -g -fopenmp
CCFLAGS=$(COPT) $(CDEFS) -dynamic
CCFLAGS += -DBFDLIB

FC=ftn -m64 -g -fopenmp
FCFLAGS=$(FOPT) $(FDEFS) $(BYTESWAPIO) -dynamic

FCFREE=-ffree-form
FCFIXED=-ffixed-form
AUTODBL=-fdefault-real-8 -fdefault-double-8 -DREAL_8
AUTODBLSFX=$(AUTODBL)

#LIBDISK=/dev/shm/$(USER)

LD=$(FC)
LDFLAGS=-dynamic -Wl,--as-needed -rdynamic -Wl,-M -Wl,-export-dynamic -fbacktrace -fconvert=big-endian -ffast-math

SYSLIBS=$(GRIB_API_LIB) 
SYSLIBS += -L$(NETCDF_DIR)/lib -lnetcdff -lnetcdf
SYSLIBS += -L$(HDF5_DIR)/lib -lhdf5
SYSLIBS += -lhugetlbfs

BUILD_BINUTILS=no
#BINUTILS_ROOT=/project/hirlam/harmonie/auxlibs/binutils/gnu
#SYSLIBS += -L$(BINUTILS_ROOT)/bfd -lbfd
#SYSLIBS += -L$(BINUTILS_ROOT)/libiberty -liberty
SYSLIBS += -lbfd -liberty
SYSLIBS += -lz -ldl

#sqlite3
ifneq (,$(findstring obstat,$(OBSMONITOR)))
FDEFS += -DODB_MONITOR
SQLITE_LIB := $(ROOT)/../util/sqlite3/flibs/libfsqlite.a $(ROOT)/../util/sqlite3/sqlite-autoconf-3080002/lib/libsqlite3.a 
SQLITE_INC := -I$(ROOT)/../util/sqlite3/flibs/
BUILD_SQLITE3=yes
SYSLIBS += $(SQLITE_LIB)
endif

RANLIB=ls -l

PRESEARCH=-Wl,--start-group
POSTSEARCH=-Wl,--end-group

INCLDIRS=$(GRIB_API_INCLUDE) $(SQLITE_INC)

MPIDIR=$(MPICH_DIR)

YACCLEX_LIBS=-ly -lm

LDCC=gcc -O2 -DLINUX

# util/auxlibs/{rgb, gribex, bufr}

RGB_FCFLAGS=$(AUTODBL) $(BYTESWAPIO)
RGB_CCFLAGS=

GRIBEX_FCFLAGS=$(AUTODBL) $(BYTESWAPIO) -DUSE_NO_POINTERS -DPOINTER_64 -DINTEGER_IS_INT -Dlinux -DLITTLE_ENDIAN -DTABLE_PATH=\"emos\"
GRIBEX_CCFLAGS=-DPOINTER_64 -DINTEGER_IS_INT -DLITTLE_ENDIAN -DTABLE_PATH=\"emos\" -Dlinux -DFOPEN64

BUFR_FCFLAGS=$(AUTODBL) $(BYTESWAPIO) -DUSE_NO_POINTERS -DPOINTER_64 -DINTEGER_IS_INT -Dlinux -DLITTLE_ENDIAN -DTABLE_PATH=\"emos\"
BUFR_CCFLAGS=-DPOINTER_64 -DINTEGER_IS_INT -DLITTLE_ENDIAN -DTABLE_PATH=\"emos\" -Dlinux -DFOPEN64

AUXSOURCES=sources.crayxt

# comma-separated list of external module references
EXTMODS=grib_api,netcdf,hdf5,sqlite

NPES=1

# Root cause for SIGFPE : compile sufpf.o w/o optimization -- also helps OpenMP -- needs 256MB STACKSIZE & OMP_STACKSIZE
sufpf.o:  FCFLAGS := $(subst -O2,-O0,$(FCFLAGS))
