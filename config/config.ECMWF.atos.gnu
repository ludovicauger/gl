# Config file for gl using eccodes
ARCH=ECWMF.atos.gnu

# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

# C
CC      := cc -g -m64 -fopenmp 
CCFLAGS := -O0 -g  $(MACHINECPP) 

# Fortran
FC := gfortran -g -m64 -fopenmp
MYFCFLAGS := -O2 -fbacktrace -fconvert=big-endian -Wall -pedantic-errors -pedantic -finit-integer=-666  -finit-real=snan -fbounds-check

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
LD          := $(FC)
LDFLAGS     := -fbacktrace

# AR
AR      := ar
ARFLAGS := rv
MV      := mv
RM      := rm -f
MKDIR   := mkdir
RMDIR   := rmdir

#
# ALADIN libraries 
# To compile without aladin functionality set ALADINFLAG empty
#

ALADINFLAG := -DALADIN
NETCDFFLAG := -DUSE_NETCDF

ifeq ($(ALADINFLAG),-DALADIN)

 # IAL build
 IAL_BUILD=cmake
 NETCDFLIB ?= -L$(NETCDF4_DIR)/lib -lnetcdff -lnetcdf


 NETCDFINC ?= -I$(NETCDF4_DIR)/include

 # Some default settings for environment variables
 FAINC_PATH ?= $(FAPATH)/include
 FALIB_PATH ?= $(FAPATH)/lib

 FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbiper -lbiper-module -lifsaux -ltrans -ltrans-module -letrans -letrans-module -lalgor -lecfftw -lmse -lMPI-dummy -lgribex -lbufr -Xlinker -\) $(NETCDF4_LIB) -ldl -lrt -lbfd $(FFTW_LIB)

 BINUTILDIR=$(HM_LIB)/util/binutils/gnu/binutils-2.23.2/bfd

 include $(ROOTDIR)/config/mod_inc_list

endif


# GRIBLIB
GRIBLIB := $(ECCODES_LIB) -Wl,-rpath,$(ECCODES)/lib

# Flags
FCFLAGS := $(MYFCFLAGS) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod  $(FAMOD) $(FAINC) $(ECCODES_INCLUDE) $(NETCDF4_INCLUDE)
CPPFLAGS := $(NETCDFFLAG) $(NETCDF4_INCLUDE) $(ALADINFLAG) -I$(ROOTDIR)/inc $(FAINC) -DWITH_FFTW

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90
