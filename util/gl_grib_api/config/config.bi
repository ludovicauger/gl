# Config file for gl_grib_api using eccodes
ARCH = bi
MAKEUP ?= yes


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
     -check bounds -check uninit -check pointers -check stack -init=snan -g 

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
LD          := $(FC)
LDFLAGS     := -traceback -g -qopenmp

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
MAKEUP ?= no

ifeq ($(ALADINFLAG),-DALADIN)

ifeq ($(MAKEUP),yes)
FAINC_PATH ?= /nobackup/smhid13/sm_uandr/hm_home/mcp40h1_oper_ref/lib/src
FALIB_PATH ?= /nobackup/smhid13/sm_uandr/hm_home/mcp40h1_oper_ref/lib/src
EMOSLIB := -L$(FALIB_PATH) -lgribex -lbufr -lmpi_serial $(NETCDF_LIB)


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

else

# EMOSLIB
AUXLIBS ?= /home/harmonie/auxlibs/auxlibs_installer.1.5/INTEL/lib/
EMOSLIB := -L$(AUXLIBS) -lgribex -lbufr -lmpidummy $(NETCDF_LIB)

FAPATH ?= /nobackup/smhid9/sm_uandr/hm_home/krypton_testbed_trunk_mkp_11092/repository_copy/src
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

endif

# GRIBLIB
GRIBLIB := $(ECCODES_LIB) -Wl,-rpath=$(ECCODES)/lib

# Flags
FCFLAGS := $(MYFCFLAGS) $(FAMOD) $(FAINC) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod $(ECCODES_INCLUDE)
CPPFLAGS := $(ALADINFLAG) -I$(ROOTDIR)/inc $(FAINC) 

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90
