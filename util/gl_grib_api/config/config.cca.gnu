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

FAMOD   :=                      -I$(FAINC_PATH)/tal/module \
                                -I$(FAINC_PATH)/arp/module \
                                -I$(FAINC_PATH)/tfl/module \
                                -I$(FAINC_PATH)/xrd/module \
                                -I$(FAINC_PATH)/xrd/fa

FAINC   :=                      -I$(FAINC_PATH)/tal/interface \
                                -I$(FAINC_PATH)/tfl/interface \
                                -I$(FAINC_PATH)/bip/interface \
                                -I$(FAINC_PATH)/arp/namelist \
                                -I$(FAINC_PATH)/odb/interface \
                                -I$(FAINC_PATH)/.intfb

FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbip -lxrd -ltal -ltfl -lxla -larp -lmse -lmpi_serial -lgribex -lbufr -lodb -Xlinker -\)

else

# EMOSLIB
AUXLIBS ?=
EMOSLIB := -L$(AUXLIBS) -lgribex -lbufr -lmpidummy $(NETCDF_LIB)


FAPATH     ?= $(ROOTPACK)/$(REVISION)_$(BRANCH).$(VERSION).$(LIBFRT).$(OPTION)
FAINC_PATH ?= $(FAPATH)
FALIB_PATH ?= $(FAPATH)/lib

FAMOD   :=                      -I$(FAINC_PATH)/src/local/tal/module \
                                -I$(FAINC_PATH)/src/local/arp/module \
                                -I$(FAINC_PATH)/src/local/tfl/module \
                                -I$(FAINC_PATH)/src/local/xrd/module \
                                -I$(FAINC_PATH)/src/local/xrd/fa \
                                -I$(FAINC_PATH)/src/main/tal/module \
                                -I$(FAINC_PATH)/src/main/arp/module \
                                -I$(FAINC_PATH)/src/main/tfl/module \
                                -I$(FAINC_PATH)/src/main/xrd/fa \
                                -I$(FAINC_PATH)/src/main/xrd/module

FAINC   :=                      -I$(FAINC_PATH)/src/local/tal/interface \
                                -I$(FAINC_PATH)/src/local/tfl/interface \
                                -I$(FAINC_PATH)/src/local/bip/interface \
                                -I$(FAINC_PATH)/src/local/arp/namelist \
                                -I$(FAINC_PATH)/src/local/odb/interface \
                                -I$(FAINC_PATH)/src/local/.intfb/arp \
                                -I$(FAINC_PATH)/src/main/tal/interface \
                                -I$(FAINC_PATH)/src/main/tfl/interface \
                                -I$(FAINC_PATH)/src/main/bip/interface \
                                -I$(FAINC_PATH)/src/main/arp/namelist \
                                -I$(FAINC_PATH)/src/main/odb/interface \
                                -I$(FAINC_PATH)/src/main/.intfb/arp


FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbip.local -larp.local -ltal.local -ltfl.local -lxla.local -lxrd.local -lmse.local -lmpa.local -Xlinker -\)  

endif

endif

BINUTILDIR=$(HM_LIB)/util/binutils/gnu/binutils-2.23.2/bfd

# GRIBLIB
GRIBLIB := $(GRIB_API_LIB) $(EMOSLIB) -L$(BINUTILDIR)/bfd -lbfd -L$(BINUTILDIR)/libiberty -liberty -lz -ldl

# Flags
FCFLAGS := $(MYFCFLAGS) $(FAMOD) $(FAINC) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod $(GRIB_API_INCLUDE)
CPPFLAGS := $(ALADINFLAG) -I$(ROOTDIR)/inc $(FAINC) -DLITTLE_ENDIAN

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90

