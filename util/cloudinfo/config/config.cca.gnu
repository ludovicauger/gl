# Config file for gl using grib_api
ARCH=cca.gnu

# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

# C
CC      := cc -g -m64 -fopenmp 
CCFLAGS := -O0 -g  $(MACHINECPP) 

# Fortran
FC := ftn -g -m64 -fopenmp
MYFCFLAGS := -O2 -fbacktrace -fconvert=big-endian -Wall -pedantic-errors -pedantic -finit-integer=-666  -finit-real=nan -I$(HDF5_DIR)/include

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
LD          := $(FC)
LDFLAGS     := -fbacktrace -L$(HDF5_DIR)/lib -lhdf5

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

FAMOD   :=                      -I$(FAINC_PATH)/etrans/module \
                                -I$(FAINC_PATH)/arpifs/module \
                                -I$(FAINC_PATH)/trans/module \
                                -I$(FAINC_PATH)/ifsaux/module \
                                -I$(FAINC_PATH)/ifsaux/fa

FAINC   :=                      -I$(FAINC_PATH)/etrans/interface \
                                -I$(FAINC_PATH)/trans/interface \
                                -I$(FAINC_PATH)/biper/interface \
                                -I$(FAINC_PATH)/arpifs/namelist \
                                -I$(FAINC_PATH)/odb/interface \
                                -I$(FAINC_PATH)/.intfb

FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbiper -lifsaux -letrans -ltrans -lalgor -larpifs -lmse -lmpi_serial -lgribex -lbufr -lodb -Xlinker -\)

BINUTILDIR=$(HM_LIB)/util/binutils/gnu/binutils-2.23.2/bfd
else

# EMOSLIB
AUXLIBS ?=
EMOSLIB := -L$(AUXLIBS) -lgribex -lbufr -lmpi_serial $(NETCDF_LIB)


FAPATH     ?= $(ROOTPACK)/$(REVISION)_$(BRANCH).$(VERSION).$(LIBFRT).$(OPTION)
FAINC_PATH ?= $(FAPATH)
FALIB_PATH ?= $(FAPATH)/lib

FAMOD   :=                      -I$(FAINC_PATH)/src/local/etrans/module \
                                -I$(FAINC_PATH)/src/local/arpifs/module \
                                -I$(FAINC_PATH)/src/local/trans/module \
                                -I$(FAINC_PATH)/src/local/ifsaux/module \
                                -I$(FAINC_PATH)/src/local/ifsaux/fa \
                                -I$(FAINC_PATH)/src/main/etrans/module \
                                -I$(FAINC_PATH)/src/main/arpifs/module \
                                -I$(FAINC_PATH)/src/main/trans/module \
                                -I$(FAINC_PATH)/src/main/ifsaux/fa \
                                -I$(FAINC_PATH)/src/main/ifsaux/module

FAINC   :=                      -I$(FAINC_PATH)/src/local/etrans/interface \
                                -I$(FAINC_PATH)/src/local/trans/interface \
                                -I$(FAINC_PATH)/src/local/biper/interface \
                                -I$(FAINC_PATH)/src/local/arpifs/namelist \
                                -I$(FAINC_PATH)/src/local/odb/interface \
                                -I$(FAINC_PATH)/src/local/.intfb/arpifs \
                                -I$(FAINC_PATH)/src/main/etrans/interface \
                                -I$(FAINC_PATH)/src/main/trans/interface \
                                -I$(FAINC_PATH)/src/main/biper/interface \
                                -I$(FAINC_PATH)/src/main/arpifs/namelist \
                                -I$(FAINC_PATH)/src/main/odb/interface \
                                -I$(FAINC_PATH)/src/main/.intfb/arp


FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbiper.local -larpifs.local -letrans.local -ltrans.local -lalgor.local -lifsaux.local -lmse.local -lmpa.local -Xlinker -\)  

endif

BINUTILDIR=$(AUXLIBS)

endif


# GRIBLIB
GRIBLIB := $(GRIB_API_LIB) $(EMOSLIB) -L$(BINUTILDIR)/bfd -lbfd -L$(BINUTILDIR)/libiberty -liberty -lz -ldl

# Flags
FCFLAGS := $(MYFCFLAGS) $(FAMOD) $(FAINC) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod $(GRIB_API_INCLUDE)
CPPFLAGS := $(ALADINFLAG) -I$(ROOTDIR)/inc $(FAINC) 

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90

