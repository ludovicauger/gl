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
-Din_surfex -DSFX_ARO -DSFX_ASC -DSFX_OL -DSFX_TXT -DSFX_FA=sfx_fa -DSFX_LFI -DGRIB_API_1 -DUSE_HDF5 -DOLDBUFR

CC=cc -m64 -g -fopenmp -fpic
CCFLAGS=$(COPT) $(CDEFS) -dynamic
CCFLAGS += -DBFDLIB

FC=ftn -m64 -g -fopenmp -fpic
FCFLAGS=$(FOPT) $(FDEFS) $(BYTESWAPIO) -dynamic

FCFREE=-ffree-form -ffree-line-length-512
FCFIXED=-ffixed-form
AUTODBL=-fdefault-real-8 -fdefault-double-8 -DREAL_8
AUTODBLSFX=$(AUTODBL)

#LIBDISK=/dev/shm/$(USER)

LD=$(FC)
LDFLAGS=-dynamic -Wl,--as-needed -rdynamic -Wl,-M -Wl,-export-dynamic -fbacktrace -fconvert=big-endian -ffast-math -fopenmp

SYSLIBS=$(ECCODES_LIB) 
SYSLIBS += -L$(NETCDF_DIR)/lib -lnetcdff -lnetcdf
SYSLIBS += -L$(HDF5_DIR)/lib -lhdf5
SYSLIBS += -lhugetlbfs

BUILD_BINUTILS=yes
BINUTILS_ROOT=$(INSTALL_DIR)/gnu
SYSLIBS += -L$(BINUTILS_ROOT)/bfd -lbfd
SYSLIBS += -L$(BINUTILS_ROOT)/libiberty -liberty
SYSLIBS += -lz -lgfortran /opt/cray/lib64/libmpich_gnu_51.so.3

#sqlite3
ifneq (,$(findstring obstat,$(OBSMONITOR)))
FDEFS += -DODB_MONITOR
SYSLIBS+= -L$(ROOT)/../util/sqlite3/flibs/ -lfsqlite \
          /project/hirlam/harmonie/auxlibs/sqlite-autoconf-3080002/lib/libsqlite3.a

SQLITE_INC := -I$(ROOT)/../util/sqlite3/flibs/
BINSQLITE3=/usr/bin/sqlite3
BUILD_SQLITE3 = yes
endif

RANLIB=ls -l

PRESEARCH=-Wl,--start-group
POSTSEARCH=-Wl,--end-group

INCLDIRS=$(ECCODES_INCLUDE) $(SQLITE_INC)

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

SFX_FCFLAGS=-DARO=aro -DOL=ol -DASC=asc -DTXT=txt -DFA=fa -DLFI=lfi

AUXSOURCES=sources.crayxt

# comma-separated list of external module references
EXTMODS=grib_api,netcdf,hdf5,sqlite,iso_c_binding,globvar1

NPES=12

# Root cause for SIGFPE : compile sufpf.o w/o optimization -- also helps OpenMP -- needs 256MB STACKSIZE & OMP_STACKSIZE
sufpf.o:  FCFLAGS := $(subst -O2,-O0,$(FCFLAGS))
#ngenada.o:  FCFLAGS := $(subst -O2,-O2 -fno-range-check,$(FCFLAGS))
#facgrm.o:  FCFLAGS := $(subst -O2,-O2 -fno-range-check,$(FCFLAGS))
