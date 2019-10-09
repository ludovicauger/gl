# Config file for gl using eccodes
ARCH=teho.gnu

# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional
# C
CC      := cc -g -m64 -fopenmp -march=native -mtune=native
CCFLAGS := -O0 -g  $(MACHINECPP) 

# Fortran
FC := ftn -g -m64 -fopenmp -march=native -mtune=native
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

 FAINC_PATH ?= $(HM_LIB)/$(ARCH)/lib/src
 FALIB_PATH ?= $(FAINC_PATH)

 FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbiper -lifsaux -letrans -ltrans -lalgor -larpifs -lmse -lmpi_serial -lgribex -lbufr -lodb -Xlinker -\)

 include $(ROOTDIR)/config/mod_inc_list

 BINUTILDIR=$(AUXLIBS)

endif

# GRIBLIB
GRIBLIB := $(ECCODES_LIB) $(EMOSLIB) -L$(BINUTILDIR)/bfd -lbfd -L$(BINUTILDIR)/libiberty -liberty -lz -ldl

# Flags
FCFLAGS := $(MYFCFLAGS) $(FAMOD) $(FAINC) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod $(ECCODES_INCLUDE)
CPPFLAGS := $(ALADINFLAG) -I$(ROOTDIR)/inc $(FAINC) 

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90
