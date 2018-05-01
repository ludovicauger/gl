ARCH=bi
MAKEUP=yes


# CPP
MACHINECPP :=
CPP        := /lib/cpp -E -traditional

# C
CC      := icc 
CCFLAGS := -O2 -g $(MACHINECPP) 

# Fortran
FC := ifort
MYFCFLAGS := -noauto -convert big_endian -assume byterecl -O2 -fpe0 -fp-model strict -fp-speculation=off -ftz -openmp -openmp-threadprivate=compat

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
LD          := $(FC) -g -traceback -fp-model strict -fpe0 -ftz -openmp -openmp-threadprivate=compat
LDFLAGS     := -pc 64 -fp-stack-check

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

AUXLIBS ?= /home/harmonie/auxlibs/cy38h1

ifeq ($(ALADINFLAG),-DALADIN)
FAPATH ?= /nobackup/smhid13/sm_uandr/hm_home/bi_trunk/lib/src/
FAINC_PATH ?= $(FAPATH)
FALIB_PATH ?= $(FAPATH)

include $(ROOTDIR)/config/mod_inc_list

 ifeq ($(MAKEUP),yes)
  FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbiper -larpifs -ltrans -letrans -lalgor -lifsaux -lsurfex -lmse -Xlinker -\) -lmpi_serial

 else
  FALIB   := -L$(FALIB_PATH) -Xlinker -\( -lbip.local -larp.local -ltal.local -ltfl.local -lxla.local -lxrd.local -lsurfex.local -lmse.local -Xlinker -\)  -L$(AUXLIBS) -lmpi_serial

 endif
endif

ifeq ($(NETCDFFLAG),-DUSE_NETCDF)
NCLIB := -L$(NETCDF_DIR)/lib -lnetcdf -lnetcdff -Wl,-rpath=$(NETCDF_DIR)/lib
NCINC := -I$(NETCDF_DIR)/include/
NCMOD := -I$(NETCDF_DIR)/include/
endif

# Flags
FCFLAGS := $(MYFCFLAGS) $(FAMOD) $(FAINC) $(NCMOD) -I$(ROOTDIR)/inc -module $(ROOTDIR)/$(ARCH)/mod
CPPFLAGS := $(ALADINFLAG) $(NETCDFFLAG) -I$(ROOTDIR)/inc $(FAINC) $(NCINC) -DLITTLE_ENDIAN

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90

# EMOSLIB
EMOSLIB := -L$(AUXLIBS) -lgribex -lbufr 
