# Config file for gl using grib_api
ARCH=cca.gnu
MAKEUP ?= yes

# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

# C
CC      := cc -g -m64 -fopenmp 
CCFLAGS := -O0 -g  $(MACHINECPP) 

# Fortran
FC := ftn -g -m64 -fopenmp
MYFCFLAGS := -O2 -fbacktrace -fconvert=big-endian -Wall -pedantic-errors -pedantic -finit-integer=-666  -finit-real=nan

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

ifeq ($(ALADINFLAG),-DALADIN)

 # Some default settings for environment variables
 MAKEUP     ?= yes

 GRIB_API_LIB ?=-L/usr/local/lib/metaps/lib/grib_api/$(GRIB_API_VERSION)/lib -lgrib_api_f90 -lgrib_api -L/usr/local/apps/jasper/1.900.0/LP64/lib -ljasper -lm
 GRIB_API_INCLUDE ?=-I/usr/local/lib/metaps/lib/grib_api/$(GRIB_API_VERSION)/include -I/usr/local/apps/jasper/1.900.0/LP64/include	

 ifeq ($(MAKEUP),yes)
  FAINC_PATH ?= $(HM_LIB)/$(ARCH)/lib/src
  FALIB_PATH ?= $(FAINC_PATH)

  FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbiper -lifsaux -letrans -ltrans -lalgor -larpifs -lmse -lmpi_serial -lgribex -lbufr -lodb -Xlinker -\)

  BINUTILDIR=$(HM_LIB)/util/binutils/gnu/binutils-2.23.2/bfd

 else

  FAPATH     ?= $(ROOTPACK)/$(REVISION)_$(BRANCH).$(VERSION).$(LIBFRT).$(OPTION)
  FAINC_PATH ?= $(FAPATH)/src
  FALIB_PATH ?= $(FAPATH)/lib

  # EMOSLIB
  AUXLIBS ?=
  EMOSLIB := -L$(AUXLIBS) -lbufr -lmpi_serial $(NETCDF_LIB)

  FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbiper.local -larpifs.local -letrans.local -ltrans.local -lalgor.local -lifsaux.local -lmse.local -lmpa.local -Xlinker -\)  

  BINUTILDIR=$(AUXLIBS)

 endif

endif

include $(ROOTDIR)/config/mod_inc_list

# GRIBLIB
GRIBLIB := $(GRIB_API_LIB) $(EMOSLIB) -L$(BINUTILDIR)/bfd -lbfd -L$(BINUTILDIR)/libiberty -liberty -lz -ldl

# Flags
FCFLAGS := $(MYFCFLAGS) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod $(FAMOD) $(FAINC) $(GRIB_API_INCLUDE)
CPPFLAGS := $(ALADINFLAG) -I$(ROOTDIR)/inc $(FAINC) 

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90
