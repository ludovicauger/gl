ARCH=cca.gnu


# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

# C
CC      := gcc 
CCFLAGS := -O3 -g  $(MACHINECPP) 

# Fortran
FC := ftn
MYFCFLAGS := -O0 -g -fbacktrace -fconvert=big-endian -DLITTLE_ENDIAN -fopenmp -fbounds-check -Wall -pedantic-errors -pedantic -finit-integer=-666 -finit-real=nan -finit-logical=false -fcheck-array-temporaries


# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
LD          := $(FC)
LDFLAGS     := -g -fbacktrace -fopenmp # -dynamic -Wl,--as-needed -rdynamic -Wl,-M -Wl,-export-dynamic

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

FAPATH ?= $(ROOTPACK)/$(REVISION)_$(BRANCH).$(VERSION).$(LIBFRT).$(OPTION)
NETCDF ?= /usr/local/apps/netcdf4/4.3.0/GNU/48
FAINC_PATH ?= $(FAPATH)
FALIB_PATH ?= $(FAPATH)/lib

include $(ROOTDIR)/config/mod_inc_list

ifeq ($(MAKEUP),yes)
 FALIB   := -L$(FAPATH) -letrans -ltrans -lalgor -lsurfex -lmse -lmpa -lbiper -larpifs -lifsaux -lodb -lmpi_serial -L$(NETCDF)/lib -lnetcdff -lnetcdf
else
 FALIB   := -L$(FALIB_PATH) -letrans.local -ltrans.local -lalgor.local -lsurfex.local -lmse.local -lmpa.local -lbiper.local -larpifs.local -lifsaux.local -lodb.local -L$(AUXLIBS) -lmpi_serial -L$(NETCDF)/lib -lnetcdff -lnetcdf
endif


endif

# Flags
FCFLAGS := $(MYFCFLAGS) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod $(FAMOD) $(FAINC) -I$(NETCDF_DIR)/include
CPPFLAGS := $(NETCDFFLAG) $(ALADINFLAG) -I$(ROOTDIR)/inc $(FAINC) -DLITTLE_ENDIAN -I$(NETCDF_DIR)/include

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90

# EMOSLIB
ifeq ($(MAKEUP),yes)
 EMOSLIB := -L$(FAPATH) -lgribex -lbufr  -lbfd  -liberty 
else
 EMOSLIB := -L$(AUXLIBS) -lgribex -lbufr -lmpi_serial -lbfd -liberty
endif
