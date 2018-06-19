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
#FOPT=-O2 -fbacktrace -fno-second-underscore -fbounds-check
#FOPT=-O2 -fbacktrace -fno-second-underscore -fcheck=all   

COPT=-O2 -rdynamic 
#COPT=-O2 -rdynamic -fbounds-check

CDEFS=-DLINUX -DCNL -DLITTLE -DLITTLE_ENDIAN -DHIGHRES -DADDRESS64 -DPOINTER_64 -D_ABI64 -DBLAS -DSTATIC_LINKING -DNO_CURSES
FDEFS=-DLINUX -DCNL -DLITTLE -DLITTLE_ENDIAN -DHIGHRES -DADDRESS64 -DPOINTER_64 -D_ABI64 -DBLAS -DSTATIC_LINKING -DNO_CURSES \
      -DFA=fa -DLFI=lfi -DARO=aro -DOL=ol -DASC=asc -DTXT=txt -DGRIB_API_1 -DODB_MONITOR -DUSE_HDF5 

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
BINUTILS_ROOT=/project/hirlam/harmonie/auxlibs/binutils/gnu
SYSLIBS += -L$(BINUTILS_ROOT)/bfd -lbfd
SYSLIBS += -L$(BINUTILS_ROOT)/libiberty -liberty
SYSLIBS += -lz

#sqlite3
SYSLIBS+= -L$(ROOT)/../util/sqlite3/flibs/ -lfsqlite \
          /project/hirlam/harmonie/auxlibs/sqlite-autoconf-3080002/lib/libsqlite3.a

#to have memory debugging with ddt compiling with gnu and -g. Path at ECMWF/CCA-CRAY
#SYSLIBS+= -L/opt/allinea/forge/6.0.3.1/lib/64 -ldmallocth -Wl,--allow-multiple-definition

SQLITE_INC := -I$(ROOT)/../util/sqlite3/flibs/
BINSQLITE3=/usr/bin/sqlite3
BUILD_SQLITE3 = no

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

NPES=12

# Root cause for SIGFPE : compile sufpf.o w/o optimization -- also helps OpenMP -- needs 256MB STACKSIZE & OMP_STACKSIZE
sufpf.o:  FCFLAGS := $(subst -O2,-O0,$(FCFLAGS))
