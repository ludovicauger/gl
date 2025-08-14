# Config file for gl using eccodes
ARCH=lumi.cy49t2.gnu

#FAPATH=/projappl/project_465000527/github-actions/install/CY49t2/latest
FAPATH=/scratch/project_465000527/pardalmi/IAL-cy49t2/install-gnu13
AUXLIBS_PATH=/projappl/project_465000527/github-actions/install/auxlibs/latest-gnu/
# CPP
MACHINECPP :=
CPP        := cpp -E -traditional

# C
CC      := cc -g -m64 -fopenmp 
CCFLAGS := -O0 -g  $(MACHINECPP) 

# Fortran
FC := ftn -g -m64 -fopenmp
MYFCFLAGS := -O2 -fpic  -fbacktrace -fno-second-underscore  -fconvert=big-endian  -fno-range-check  -std=gnu  -ffree-line-length-512 -fallow-argument-mismatch -O2  -mavx -mavx2 



# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
IOMP = 
LD          := $(FC) -add-rpath
LDFLAGS     := -fbacktrace -fopenmp  -L/opt/cray/pe/cce/17.0.1/binutils/x86_64/lib/ -Wl,-rpath=/opt/cray/pe/cce/17.0.1/binutils/x86_64/lib/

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
 NETCDFLIB ?= -L$(NETCDF_DIR)/lib -lnetcdff -lnetcdf


 NETCDFINC ?= -I$(NETCDF_DIR)/include

 # Some default settings for environment variables
 FAINC_PATH ?= $(FAPATH)/include
 FALIB_PATH ?= $(FAPATH)/lib

 FALIB   :=-L$(AUXLIBS_PATH)/lib -L$(FALIB_PATH)  -Wl,--start-group -larpifs-module -larpifs -lbiper -lbiper-module -lifsaux -letrans -letrans-module -lalgor -lmse -lMPI-dummy -lgribex -lbufr  -lfiat -lfield_api_dp -ltrans_dp  $(NETCDF4_LIB) -ldl -lrt  $(FFTW_LIB) -Wl,--end-group

 BINUTILDIR=$(HM_LIB)/util/binutils/gnu/binutils-2.23.2/bfd

 FAMOD := -I$(FAINC_PATH)/ifsaux-mod \
          -I$(FAINC_PATH)/surfex-boot-mod \
          -I$(FAINC_PATH)/surfex-core-mod \
          -I$(FAINC_PATH)/arpifs-module-mod \
          -I$(FAINC_PATH)/ecfftw-mod \
          -I$(FAPATH)/module/fiat \
          -I$(FAPATH)/module/parkind_dp \
          -I$(FAPATH)/module/trans_dp

 FAINC := -I$(FAINC_PATH)/etrans-interface \
          -I$(FAINC_PATH)/ectrans \
          -I$(FAINC_PATH)/fiat \
          -I$(FAINC_PATH)/trans-interface \
          -I$(FAINC_PATH)/biper-interface

endif



# GRIBLIB
GRIBLIB := $(ECCODES_LIB) -Wl,-rpath=$(ECCODES)/lib

# Flags
FCFLAGS := $(MYFCFLAGS) -I$(ROOTDIR)/inc -I$(ROOTDIR)/$(ARCH)/mod  $(FAMOD) $(FAINC) $(ECCODES_INCLUDE) $(NETCDF4_INCLUDE)
CPPFLAGS := $(NETCDFFLAG) $(NETCDF4_INCLUDE) $(ALADINFLAG) -I$(ROOTDIR)/inc $(FAINC) -DWITH_FFTW

# depf90mod.x search extensions ( -f is default )
MODEXTS=-E F90 -E F -E f90
