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
ODBLIBS_EXTRA := -fopenmp $(AUXLIBS)/libmpi_serial.a -L$(NETCDF_DIR)/lib -lnetcdf  -L$(HM_LIB)/install/gnu/bfd -lbfd  -L$(HM_LIB)/install/gnu/libiberty -liberty  -lz -lgfortran
LD          := $(FC)
LDFLAGS     := -O3 -fbacktrace -g -Wall -Werror -fopenmp

# AR
AR      := ar
ARFLAGS := rv
MV      := mv
RM      := rm -f
MKDIR   := mkdir
RMDIR   := rmdir

