ARCH=cca.gnu

# CPP
MACHINECPP :=
CPP        := cpp

# C
CC      := gcc 
CCFLAGS := -O3 -g  $(MACHINECPP) 

# Fortran
FC=ftn -m64 -g -fopenmp -fpic
FCFLAGS := -O0 -fbacktrace -g -Wall

# Modules
MODNAME = $(shell echo $(*F) | tr "[:upper:]" "[:lower:]")
MODEXT := mod

# Link
ODBLIBS_EXTRA := -fopenmp -L$(MAKEUP_BUILD_DIR)/install/lib/ -lmpi_serial \
                 -L$(NETCDF_DIR)/lib -lnetcdf  -L$(MAKEUP_BUILD_DIR)/install/gnu/bfd -lbfd  \
                 -L$(MAKEUP_BUILD_DIR)/install/gnu/libiberty -liberty  -lz -lgfortran

LD          := $(FC)
LDFLAGS     := -O3 -fbacktrace -g -Wall -Werror -fopenmp

# AR
AR      := ar
ARFLAGS := rv
MV      := mv
RM      := rm -f
MKDIR   := mkdir
RMDIR   := rmdir

