# Config file for gl using eccodes
ARCH=cca.gnu

# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

# C
CC      := cc -g -m64 -fopenmp 
CCFLAGS := -O0 -g  $(MACHINECPP) 

# Fortran
FC := ftn -g -m64 -fopenmp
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

 NETCDFLIB ?= -L$(NETCDF_DIR)/lib -lnetcdff -lnetcdf

 NETCDFINC ?= -I$(NETCDF_DIR)/include

 # Some default settings for environment variables
 FAINC_PATH ?= $(FAPATH)/lib/src
 FALIB_PATH ?= $(FAPATH)/lib/src

 FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbiper -lifsaux -letrans -ltrans -lalgor -larpifs -lmse -lmpi_serial -lgribex -lbufr -lodb -Xlinker -\) $(NETCDFLIB)

 BINUTILDIR=$(HM_LIB)/util/binutils/gnu/binutils-2.23.2/bfd

 include $(ROOTDIR)/config/mod_inc_list

endif


# GRIBLIB
GRIBLIB := $(ECCODES_LIB) $(EMOSLIB) -L$(BINUTILDIR)/bfd -lbfd -L$(BINUTILDIR)/libiberty -liberty -lz -ldl

# Flags
FCFLAGS := $(MYFCFLAGS) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod  $(FAMOD) $(FAINC) $(ECCODES_INCLUDE) $(NETCDFINC)
CPPFLAGS := $(NETCDFFLAG) $(NETCDFINC) $(ALADINFLAG) -I$(ROOTDIR)/inc $(FAINC)

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90
