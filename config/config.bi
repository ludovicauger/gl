# Config file for gl_grib_api using eccodes
ARCH = bi


# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

DEBUGFLAGS := -check all -O0 -ftrapuv  -align all -g

# C
CC      := gcc
CCFLAGS :=  -O0 -g $(MACHINECPP) 

# Fortran
FC := ifort
MYFCFLAGS := -noauto -qopenmp -qopenmp-threadprivate=compat -O3 -align all \
     -fp-model precise -fp-speculation=safe -convert big_endian -assume byterecl -ftz -fpe0 \
     -check bounds -check uninit -check pointers -check stack -init=snan -g -warn unused

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
LD          := $(FC)
LDFLAGS     := -O2 -traceback -g -qopenmp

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

 FAINC_PATH ?= /nobackup/smhid18/users/sm_uandr/hm_home/mcp43h2_hti/lib/src/
 FALIB_PATH ?= /nobackup/smhid18/users/sm_uandr/hm_home/mcp43h2_hti/lib/src/
 EMOSLIB := -L$(FALIB_PATH) -lgribex -lbufr -lmpi_serial $(NETCDF_LIB)

 FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbiper -lifsaux -letrans -ltrans -lalgor -larpifs -lmse -lmpi_serial -lgribex -lbufr -lodb -Xlinker -\)

 include $(ROOTDIR)/config/mod_inc_list

endif

# GRIBLIB
ECCODES_LIB := -L$(ECCODES_DIR)/lib -leccodes_f90 -leccodes
GRIBLIB := $(ECCODES_LIB) -Wl,-rpath=$(ECCODES_DIR)/lib

# Flags
FCFLAGS := $(MYFCFLAGS) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod $(FAMOD) $(FAINC) -I$(ECCODES_DIR)/include
CPPFLAGS := $(ALADINFLAG) -I$(ROOTDIR)/inc $(FAINC)

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90
